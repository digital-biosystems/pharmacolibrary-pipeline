#!/usr/bin/env python3
"""
pk/report_extraction.py — per-drug extraction report for a curated panel.

One row per drug: how long the extraction took, how much literature it had and how much of
that was usable, where the full text came from, what supplementary material exists, what the
three domains produced, and what it cost in tokens.

Everything is read from artifacts already on disk — no LLM call, no network:

  time / tokens     papers/_token_usage.yaml  (elapsed_s of the LAST run for that drug, and its
                    in/out token totals; absent when the drug has never been through the agent)
  papers            papers/{stem}_metadata.yaml, one per known paper
  relevant          papers/_{pk,pd,pgx}_relevance.yaml — a paper counts as relevant when ANY
                    domain scored it relevant (that is the set the screens then work on)
  full text         extracted/{stem}_extracted.tei.xml decides the class:
                      JATS    TEI converted from the publisher's OA JATS/NLM XML
                      GROBID  TEI produced by GROBID from the PDF (its header names GROBID)
                      pdftext no TEI but extracted text exists (pdfplumber fallback)
                      abstract-only  no full text at all
  OA                inferred from metadata pdf_source: the OA routes (europepmc, unpaywall,
                    openalex, semantic_scholar) count as open access; publisher-direct and the
                    configured fallback mirror do not; 'none' means no PDF was ever obtained.
                    This is the download ROUTE, not a licence lookup — treat it as a proxy.
  supplementary     papers/{stem}_supplement* (dir or file) or extracted/{stem}_supplement*.txt;
                    split by whether the supplement text carries NONMEM control-stream markers
                    ($PROBLEM/$THETA/$OMEGA/NONMEM), i.e. a runnable model rather than prose
  domain status     scholar_agent.pipeline_status_counts() — the validate caches'
                    extracted/rejected/other tallies for popPK, PD and PGx
  review secondary  papers/_review_params.yaml — the SECONDARY reference pool (review,
                    pk_descriptive and pd_descriptive papers), counted as papers-with-records
                    and total records. These are someone else's numbers restated, never a
                    fitted model.
  built             interpret records ASSEMBLED from the secondary pool
                    (provenance.source == 'review-secondary') — popPK only.
  gap-fill          per domain, parameters injected into a PRIMARY record that lacked them
                    (link_method == 'review_gapfill'). PGx shows '—': its records carry no
                    parameter list and the secondary pool has no PGx domain, so the count could
                    never be anything but zero.

Usage:
  python -m pharmacolib.pk.report_extraction --source dbs,dph,dse
  python -m pharmacolib.pk.report_extraction --source ddd --csv report.csv --markdown report.md
"""
from __future__ import annotations

import argparse
import csv as _csv
import re
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk.agent import slugify
from pharmacolib.pk.scholar_agent import pipeline_status_counts

# download routes that imply an openly accessible copy (aggregators / OA indexes)
OA_SOURCES = {"europepmc", "unpaywall", "openalex", "semantic_scholar", "core", "pmc"}
# routes that are not open access: the publisher's own PDF via institutional IP, and the
# configured last-resort mirror
NON_OA_SOURCES = {"publisher_direct", "fallback"}

_NONMEM_RE = re.compile(r"\$PROBLEM|\$THETA|\$OMEGA|\$SIGMA|\$ESTIMATION|NONMEM", re.I)

PANELS = {
    "dbs": lambda: paths.DRUGS_OF_INTEREST,
    "dph": lambda: paths.DRUGS_DPH,
    "ddd": lambda: paths.DRUGS_DDD,
    "dse": lambda: paths.DRUGS_DSE,
    "dn1": lambda: paths.drugs_dn1(),
    "do1": lambda: paths.drugs_do1(),
    "dku": lambda: paths.drugs_dku(),
    # The toxin ground-truth panel. Its members live in the toxin store, so its rows read as
    # zeros unless the report runs with PHARMACOLIB_TOXIN_MODE=1 — the per-drug lookups go
    # through find_drug_dir, which only reaches knowledgebase/toxins/ under that flag.
    "ttd": lambda: paths.toxins_ttd(),
    "tn1": lambda: paths.toxins_tn1(),           # toxin store too: PHARMACOLIB_TOXIN_MODE=1
}


def panel_names(panel: str) -> list[str]:
    """Drugs of a curated panel, or of a 'dg-*' ATC run group — the unit a corpus run is split
    into, so a finished group can be reported on exactly like a panel."""
    if panel in PANELS:
        return list(PANELS[panel]())
    if str(panel).startswith("dg-"):
        from pharmacolib.drug_groups import group_drugs
        return group_drugs(panel)
    if str(panel).startswith("tg-"):
        # A toxin run group. known_labels() self-extends from any scholar-<label>.log, so a
        # tg-* label reaches the ledger as soon as one is ATTEMPTED — tg-AIR-1 left a log
        # after exiting because both hosts were claimed, and the whole report then died with
        # `unknown panel`. Reporting a group that has not produced records is fine; refusing
        # to build the report because it exists is not.
        # NOTE: the per-drug lookups below resolve through paths.find_drug_dir, which reaches
        # the toxin store only under PHARMACOLIB_TOXIN_MODE. A tg-* section will therefore
        # read as zeros until toxin-aware reporting lands with phase 1.
        from pharmacolib.toxin_groups import group_toxins
        return group_toxins(panel)
    raise KeyError(panel)


def _load(p: Path) -> dict:
    if not p.is_file():
        return {}
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}


def _drug_dir(name: str) -> Path | None:
    """Resolve a panel entry to its KB directory. find_drug_dir_fuzzy, not find_drug_dir: the
    dbs panel lists Latin INN forms (doxazosinum, cilazaprilum, telmisartanum,
    hydrochlorothiazidum) whose slug is the English name.

    A name can exist in BOTH stores — the toxin groups cover thousands of chemicals, and
    toxin_ibuprofen, toxin_allopurinol, toxin_acenocoumarol all exist as identity-only
    directories with no papers/. In toxin mode the resolvers prefer the toxin store, so the
    docs' toxin pass regenerated the ledger with every drug panel resolved to its empty toxin
    namesake: 31 rows of zeros with no link to the page that does have the data.

    So when the name resolves in both, take the directory that actually holds pipeline
    results. Identity-only directories never win, whichever mode is active, and a toxin with
    real data still reports as a toxin.
    """
    try:
        primary = paths.find_drug_dir_fuzzy(name) or paths.find_drug_dir(slugify(name))
    except Exception:
        return None
    if primary is None or not primary.is_dir():
        return None
    if (primary / "papers").is_dir():
        return primary
    try:
        # slugify() already returns a 'drug_<name>' directory name — do not prefix it again.
        slug = slugify(name)
        dslug = slug if slug.startswith("drug_") else f"drug_{slug}"
        other = (paths.find_toxin_dir(dslug[len("drug_"):]) if not paths.toxin_mode()
                 else next((r / dslug for r in paths.drug_roots() if (r / dslug).is_dir()), None))
    except Exception:
        other = None
    if other is not None and other.is_dir() and (other / "papers").is_dir():
        return other
    return primary


def _tei_class(tei: Path) -> str:
    """'JATS' or 'GROBID' — GROBID stamps its own <application> into the TEI header."""
    try:
        head = tei.read_text(encoding="utf-8", errors="ignore")[:4000]
    except OSError:
        return "GROBID"
    return "GROBID" if "grobid" in head.lower() else "JATS"


def _relevant_stems(pdir: Path) -> set:
    """Stems any domain's relevance pass judged worth reading."""
    out = set()
    for fname in ("_pk_relevance.yaml", "_pd_relevance.yaml", "_pgx_relevance.yaml"):
        for stem, v in _load(pdir / fname).items():
            v = v or {}
            if v.get("relevant") is True or str(v.get("verdict", "")).lower() == "relevant":
                out.add(stem)
    return out


def _supplement_text(stem: str, pdir: Path, edir: Path) -> str:
    """Whatever supplement text exists for a stem (converted text preferred; the raw
    supplement dir is mostly binaries)."""
    chunks = []
    for f in sorted(edir.glob(f"{stem}_supplement*")):
        if f.is_file() and f.suffix in (".txt", ".md"):
            try:
                chunks.append(f.read_text(encoding="utf-8", errors="ignore")[:400_000])
            except OSError:
                pass
    return "\n".join(chunks)


def _has_supplement(stem: str, pdir: Path, edir: Path) -> bool:
    return bool(list(pdir.glob(f"{stem}_supplement*")) or list(edir.glob(f"{stem}_supplement*")))


# The VALIDATE caches, not the interpret ones: these are what the report's extracted/rejected
# columns already count (scholar_agent._DOMAIN_VALIDATE), so an attribution built from them
# sums to those columns instead of quietly disagreeing with the row it sits next to.
_ATTR_FILES = (("pk", "_validatev2.yaml", "scholar_validation"),
               ("pd", "_validatepd.yaml", "pd_validation"),
               ("pgx", "_validatepgx.yaml", "pgx_validation"))


def _attribution(pdir: Path, stem_class: dict) -> dict:
    """{f"src_{domain}_{class}": n} — EXTRACTED records by the kind of source they came from.

    Answers a question the per-drug columns cannot: the ledger says how many papers arrived as
    full text and how many records were extracted, but never which produced which. An
    abstract-only paper that yielded parameters is counted as such rather than vanishing into
    a total.

    The record key carries its stem ('Lanke_2019', 'Wen_2023::final', 'Smith_2020::CYP2C9::Q27'),
    so the paper is the part before the first '::'. A key whose stem is not a paper of this drug
    — a PGx record derived from a ClinPGx guideline rather than extracted from a document — is
    counted as 'nopaper' instead of being attributed to a source it never had.
    """
    out: dict[str, int] = {}
    for dom, fname, wrapper in _ATTR_FILES:
        for key, rec in (_load(pdir / fname) or {}).items():
            v = (rec or {}).get(wrapper) or {}
            if str(v.get("provisional_status")) != "extracted":
                continue
            stem = str(key).split("::", 1)[0]
            tclass, sclass = stem_class.get(stem, (None, None))
            if tclass is None:
                out[f"src_{dom}_nopaper"] = out.get(f"src_{dom}_nopaper", 0) + 1
                continue
            out[f"src_{dom}_{tclass}"] = out.get(f"src_{dom}_{tclass}", 0) + 1
            out[f"supp_{dom}_{sclass}"] = out.get(f"supp_{dom}_{sclass}", 0) + 1
    return out


# Relevance bands for the wanted-PDF yield estimate: a paper scored 9–10 by its relevance pass
# yields more than one scored 5–6, and the wanted queue is mostly high-scored, so the yield is
# measured — and applied — per band, not as one corpus average.
YIELD_DOMAINS = (("poppk", "pk", "_pk_relevance.yaml"), ("pd", "pd", "_pd_relevance.yaml"),
                 ("pgx", "pgx", "_pgx_relevance.yaml"))
BANDS = ("lo", "mid", "hi")
FULLTEXT_CLASSES = ("jats", "grobid", "pdftext")


def _band(score) -> str:
    try:
        s = float(score)
    except (TypeError, ValueError):
        s = 0.0
    return "hi" if s >= 9 else ("mid" if s >= 7 else "lo")


def _yield_fields(pdir: Path, stem_class: dict) -> dict:
    """What the 'if all wanted PDFs were read' tile needs, per drug.

    Measured on the papers that WERE read in full text (JATS / GROBID / PDF text): per domain and
    relevance band, how many domain-relevant full-text papers there are (ft_{dom}_{band}_papers),
    how many gave at least one EXTRACTED record in that domain (_hit) and how many records they
    gave (_rec); and, across domains, relevant full-text papers and those giving any record
    (ft_any_papers / ft_any_hit). Then the drug's wanted queue (_wanted_pdfs.yaml): papers per
    domain and band (want_{dom}_{band}), and the records those papers ALREADY gave — mostly from
    their abstract — so the estimate counts only what the full text would add (want_{dom}_have).
    """
    ext: dict = {}
    for dom, (_, fname, wrapper) in zip(("poppk", "pd", "pgx"), _ATTR_FILES):
        c: dict = {}
        for key, rec in (_load(pdir / fname) or {}).items():
            v = (rec or {}).get(wrapper) or {}
            if str(v.get("provisional_status")) == "extracted":
                stem = str(key).split("::", 1)[0]
                c[stem] = c.get(stem, 0) + 1
        ext[dom] = c
    out = {f"ft_{d}_{b}_{k}": 0 for d, _, _ in YIELD_DOMAINS for b in BANDS
           for k in ("papers", "hit", "rec")}
    out.update({f"want_{d}_{b}": 0 for d, _, _ in YIELD_DOMAINS for b in BANDS})
    out.update({f"want_{d}_have": 0 for d, _, _ in YIELD_DOMAINS})
    any_rel: set = set()
    for dom, _, fname in YIELD_DOMAINS:
        for stem, v in (_load(pdir / fname) or {}).items():
            v = v or {}
            if not (v.get("relevant") is True or str(v.get("verdict", "")).lower() == "relevant"):
                continue
            if (stem_class.get(stem) or (None,))[0] not in FULLTEXT_CLASSES:
                continue
            any_rel.add(stem)
            b = _band(v.get("relevance", v.get("score")))
            n = ext[dom].get(stem, 0)
            out[f"ft_{dom}_{b}_papers"] += 1
            out[f"ft_{dom}_{b}_hit"] += 1 if n else 0
            out[f"ft_{dom}_{b}_rec"] += n
    out["ft_any_papers"] = len(any_rel)
    out["ft_any_hit"] = sum(1 for s in any_rel if any(ext[d].get(s) for d in ext))
    # Papers of this drug with >=1 EXTRACTED record in any domain, full text or abstract alone.
    # Only this drug's own stems: a PGx record derived from a guideline has no paper.
    out["papers_extracted"] = len(set(stem_class) & {s for d in ext for s in ext[d]})
    for w in (_load(pdir / "_wanted_pdfs.yaml") or {}).get("papers") or []:
        dom = str((w or {}).get("domain") or "poppk")
        if dom not in ext:
            continue
        out[f"want_{dom}_{_band(w.get('relevance_score'))}"] += 1
        out[f"want_{dom}_have"] += ext[dom].get(str(w.get("stem")), 0)
    return out


YIELD_FIELDS = (*(f"ft_{d}_{b}_{k}" for d, _, _ in YIELD_DOMAINS for b in BANDS
                  for k in ("papers", "hit", "rec")),
                *(f"want_{d}_{b}" for d, _, _ in YIELD_DOMAINS for b in BANDS),
                *(f"want_{d}_have" for d, _, _ in YIELD_DOMAINS),
                "ft_any_papers", "ft_any_hit", "papers_extracted")


def wanted_estimate(rows: list[dict]) -> dict:
    """The tile's three numbers from drug rows (each drug counted once, whatever panels list it):
    wanted PDFs; new records expected if all were read — per domain and band, the wanted papers
    times the records per relevant full-text paper measured there, minus what those papers
    already gave; and the share of relevant full texts that gave at least one record."""
    seen, uniq = set(), []
    for r in rows:
        if r.get("is_total") or r.get("drug") == "TOTAL" or r.get("drug") in seen:
            continue
        seen.add(r.get("drug"))
        uniq.append(r)
    S = lambda k: sum(int(r.get(k) or 0) for r in uniq)                      # noqa: E731
    by_dom, wanted = {}, 0
    for d, _, _ in YIELD_DOMAINS:
        exp = 0.0
        for b in BANDS:
            n_want = S(f"want_{d}_{b}")
            wanted += n_want
            papers = S(f"ft_{d}_{b}_papers")
            if n_want and papers:
                exp += n_want * S(f"ft_{d}_{b}_rec") / papers
        by_dom[d] = max(0, round(exp - S(f"want_{d}_have")))
    ftp = S("ft_any_papers")
    return {"wanted": wanted, "new_records": sum(by_dom.values()), "by_domain": by_dom,
            "fulltext_papers": ftp, "fulltext_hit": S("ft_any_hit"),
            "pct_hit": 100 * S("ft_any_hit") / ftp if ftp else None}


def _review_counts(pdir: Path) -> tuple[int, int]:
    """(papers with secondary records, total secondary records) from _review_params.yaml."""
    y = _load(pdir / "_review_params.yaml")
    recs = [len((e or {}).get("records") or []) for e in y.values()]
    return sum(1 for n in recs if n), sum(recs)


DOMAIN_INTERPRET = {"pk": "_interpretv2.yaml", "pd": "_interpretpd.yaml",
                    "pgx": "_interpretpgx.yaml"}


def _review_usage(pdir: Path) -> dict:
    """Per domain: models BUILT from the secondary pool, and parameters GAP-FILLED into a
    primary record. Counted from the markers the review tier writes, not from a source-string
    match: a built model carries provenance.source == 'review-secondary' and a gap-filled
    parameter carries link_method == 'review_gapfill'. (A source-string match conflates the two
    and misses derived parameters inside a built model.)

    PGx is reported as None rather than 0: its records have no parameter list at all, and
    _review_params.yaml has no PGx domain, so no count could ever be non-zero."""
    out = {}
    for dom, fname in DOMAIN_INTERPRET.items():
        built = gapfill = 0
        for rec in _load(pdir / fname).values():
            rec = rec or {}
            if ((rec.get("provenance") or {}).get("source")) == "review-secondary":
                built += 1
            gapfill += sum(1 for p in (rec.get("parameters") or [])
                           if p.get("link_method") == "review_gapfill")
        out[f"{dom}_review_models"] = built
        out[f"{dom}_gapfill"] = None if dom == "pgx" else gapfill
    return out


def drug_row(name: str) -> dict | None:
    d = _drug_dir(name)
    if d is None:
        return None
    # Report under the CANONICAL name (the KB directory), not the panel's spelling. The dbs
    # panel lists Latin INN forms, and using them here cost the row both its record counts
    # and its link to the generated drug page, which are keyed by the real slug.
    # entity_name, not a fixed slice: "drug_" is 5 characters and "toxin_" is 6, so slicing
    # len("drug_") off a toxin directory leaves the leading underscore that put "_ibuprofen"
    # on the index page.
    name = paths.entity_name(d)
    pdir, edir = d / "papers", d / "extracted"
    tok = _load(pdir / "_token_usage.yaml")
    stems = sorted(f.name[: -len("_metadata.yaml")] for f in pdir.glob("*_metadata.yaml"))
    relevant = _relevant_stems(pdir)

    grobid = jats = pdftext = abstract_only = 0
    oa = non_oa = no_pdf = 0
    supp_nonmem = supp_other = 0
    # stem -> (text class, supplement class), kept so an EXTRACTED record can be attributed to
    # the kind of source it was read from. Built here because this loop already classifies
    # every paper; doing it again in a second pass would re-read every supplement.
    stem_class: dict[str, tuple[str, str]] = {}
    for stem in stems:
        tei = edir / f"{stem}_extracted.tei.xml"
        txt = edir / f"{stem}_extracted.txt"
        if tei.is_file():
            if _tei_class(tei) == "JATS":
                jats += 1
                tclass = "jats"
            else:
                grobid += 1
                tclass = "grobid"
        elif txt.is_file() and txt.stat().st_size > 0:
            pdftext += 1
            tclass = "pdftext"
        else:
            abstract_only += 1
            tclass = "abstract_only"

        src = str((_load(pdir / f"{stem}_metadata.yaml") or {}).get("pdf_source") or "none").lower()
        if src in OA_SOURCES:
            oa += 1
        elif src in NON_OA_SOURCES:
            non_oa += 1
        else:
            no_pdf += 1

        sclass = "none"
        if _has_supplement(stem, pdir, edir):
            if _NONMEM_RE.search(_supplement_text(stem, pdir, edir)):
                supp_nonmem += 1
                sclass = "nonmem"
            else:
                supp_other += 1
                sclass = "other"
        stem_class[stem] = (tclass, sclass)

    # A combination product is a different kind of row and must not read as a failed drug: it
    # is skipped by default (its PK is its components'), so its zeros mean "not attempted".
    try:
        from pharmacolib.views.combinations import combination_status
        cs = combination_status(d)
    except Exception:
        cs = {"is_combination": False, "resolution": None}
    interactions = len(_load(pdir / "_interactions.yaml"))

    review_papers, review_records = _review_counts(pdir)
    usage = _review_usage(pdir)

    try:
        status = pipeline_status_counts(name, drug_dir=d)
    except Exception:
        status = {}

    total = tok.get("total") or {}
    # No _token_usage.yaml but records on disk means the run REUSED cached results and made no
    # LLM call (scholar_agent skips extraction when a drug already has accepted records, and
    # _persist_token_usage only writes when calls were made). That is not the same as "never
    # run", so the report says so rather than showing a bare dash.
    extracted = sum((status.get(lbl, {}) or {}).get("extracted", 0)
                    for lbl in ("popPK", "PD", "PGx"))
    return {
        "drug": name,
        "elapsed_s": tok.get("elapsed_s"),
        "papers": len(stems),
        "relevant": len(relevant & set(stems)),
        "grobid": grobid, "jats": jats, "pdftext": pdftext, "abstract_only": abstract_only,
        "oa": oa, "non_oa": non_oa, "no_pdf": no_pdf,
        "supp_nonmem": supp_nonmem, "supp_other": supp_other,
        "review_papers": review_papers, "review_records": review_records, **usage,
        **_attribution(pdir, stem_class),
        **_yield_fields(pdir, stem_class),
        "combination": (cs.get("resolution") if cs.get("is_combination") else None),
        "interactions": interactions,
        # Hand-authored material for this drug: curated ground truth, and any exemplar model
        # built from it. Both are file-existence checks, so they cost a stat each.
        "has_truth": (paths.TRUTH_ROOT / "drugs"
                      / d.name / "papers" / "_truth_pk.yaml").is_file(),
        "curated_models": len(_load(pdir / "_curatedv2.yaml") or {}),
        **_eu_fields(d),
        **{f"{dom}_{k}": (status.get(label, {}) or {}).get(k, 0)
           for dom, label in (("poppk", "popPK"), ("pd", "PD"), ("pgx", "PGx"))
           for k in ("extracted", "rejected", "other")},
        "tokens_in": total.get("in"), "tokens_out": total.get("out"),
        "calls": total.get("calls"),
        "backend": tok.get("backend"), "model": tok.get("model"),
        "reused_cache": bool(extracted and not total.get("calls")),
    }


# Beyond this, elapsed_s is not a run duration: _token_usage.yaml times from started_at to the
# LAST write, so a run that was interrupted and resumed days later records the whole gap.
SUSPECT_ELAPSED_S = 24 * 3600


def _hms(sec, *, flag_suspect: bool = True) -> str:
    if not isinstance(sec, (int, float)) or sec <= 0:
        return "—"
    h, rem = divmod(int(sec), 3600)
    m, s = divmod(rem, 60)
    out = f"{h}:{m:02d}:{s:02d}" if h else f"{m}:{s:02d}"
    # A panel TOTAL legitimately spans days, so the suspect marker is per-drug only.
    return f"{out} ?" if (flag_suspect and sec > SUSPECT_ELAPSED_S) else out


def _n(v) -> str:
    return f"{v:,}" if isinstance(v, (int, float)) and v else ("0" if v == 0 else "—")


COLUMNS = [
    ("drug", "drug"), ("time", "time"), ("papers", "papers"),
    ("fulltext", "GROBID/JATS/pdftext/abs"), ("access", "OA/non-OA/no-PDF"),
    ("supp", "NONMEM/other"), ("combo", "combination"), ("eu", "EU market"),
    ("review", "review sec."),
    ("built", "built"),
    ("gapfill", "gap-fill pk/pd/pgx"),
    ("poppk", "popPK e/r/o"), ("pd", "PD e/r/o"),
    ("pgx", "PGx e/r/o"), ("tokens", "tokens in/out"),
]


# Row fields that add up across a panel. Everything else (backend, model) is per drug.
SUM_FIELDS = ("interactions",
              "elapsed_s", "papers", "relevant", "grobid", "jats", "pdftext", "abstract_only",
              "oa", "non_oa", "no_pdf", "supp_nonmem", "supp_other",
              "review_papers", "review_records", "tokens_in", "tokens_out", "calls",
              "pk_review_models", "pd_review_models", "pgx_review_models",
              "pk_gapfill", "pd_gapfill",
              *(f"{d}_{k}" for d in ("poppk", "pd", "pgx")
                for k in ("extracted", "rejected", "other")),
              *YIELD_FIELDS)


DOMAINS = ("poppk", "pd", "pgx")


def coverage_stats(rows: list[dict]) -> dict:
    """How much of the drug set the pipeline actually turned into records.

    Two denominators are NOT the same and the difference is the point of this block:
      total     — every drug in the reported sets.
      processed — drugs the pipeline actually went through. A drug counts as processed
                  when it has a recorded run duration OR papers on disk: a combination
                  product is read for interactions only and books no elapsed time of its
                  own, so papers alone must qualify it, and a drug that was never reached
                  (an interrupted run) must not.
      extracted — of those, the ones carrying at least one modelled record in ANY domain.

    `pct` is extracted/processed, deliberately not extracted/total: it answers "when the
    pipeline reads a drug, how often does it come back with something", which is a
    statement about the pipeline. Mixing in never-run drugs would make it a statement
    about how far a run got instead.
    """
    def num(r, k):
        v = r.get(k)
        try:
            return float(v) if v not in (None, "", "None") else 0.0
        except (TypeError, ValueError):
            return 0.0

    drugs = [r for r in rows if r.get("drug") != "TOTAL"]
    processed = [r for r in drugs if num(r, "elapsed_s") or num(r, "papers")]
    by_domain = {d: sum(1 for r in processed if num(r, f"{d}_extracted")) for d in DOMAINS}
    extracted = [r for r in processed
                 if any(num(r, f"{d}_extracted") for d in DOMAINS)]
    return {"total": len(drugs), "processed": len(processed),
            "extracted": len(extracted), "by_domain": by_domain,
            "pct": 100 * len(extracted) / max(len(processed), 1)}


def total_row(rows: list[dict], label: str = "TOTAL") -> dict:
    """Panel total: every additive field summed, so the row renders through _cells() unchanged.
    pgx_gapfill stays None (structurally uncountable), and `drugs` records how many rows fed it."""
    tot = {"drug": label, "panel": rows[0].get("panel") if rows else None,
           "drugs": len(rows), "is_total": True, "pgx_gapfill": None}
    for f in SUM_FIELDS:
        vals = [r.get(f) for r in rows]
        nums = [v for v in vals if isinstance(v, (int, float))]
        tot[f] = sum(nums) if nums else None
    return tot


def _eu_fields(drug_dir) -> dict:
    """EMA/DrugBank marketing verdict for the drug, or empty when it cannot be read."""
    try:
        from pharmacolib.eu_status import classify
        from pharmacolib import publish_profile as pp
        v = classify(drug_dir)
        # DrugBank's groups (withdrawn, investigational, illicit) only in the local build
        groups = v["drugbank_groups"] if pp.drugbank_allowed() else []
        return {"eu_status": v["eu_status"], "drugbank_groups": groups}
    except Exception:
        return {"eu_status": None, "drugbank_groups": []}


_EU_LABEL = {
    "authorised_eu_central": "authorised",
    "withdrawn_eu_central": "withdrawn",
    "never_authorised_eu_central": "never auth.",
    "not_centrally_authorised": "not central",
}


def _eu_cell(r: dict) -> str:
    """EMA's verdict, plus DrugBank's when it adds something.

    'not central' means EMA'S CENTRALISED register has no entry — most EU drugs are
    authorised nationally and are absent from it — so it is not a claim of obsolescence.
    The 'db:withdrawn' suffix is: that is DrugBank saying the drug was withdrawn, which is
    the only obsolescence signal covering nationally authorised products (rofecoxib and
    cerivastatin both read 'not central db:withdrawn')."""
    if r.get("is_total"):
        return "—"
    base = _EU_LABEL.get(r.get("eu_status") or "", "—")
    if "withdrawn" in (r.get("drugbank_groups") or []):
        base += " db:withdrawn"
    return base


def _combo_cell(r: dict) -> str:
    """'resolved', 'partial', 'unresolved' for a combination product (with '+N ix' when
    interaction effects were harvested), '—' for a single drug. A combination's zeros mean
    'not attempted', not 'nothing found'."""
    n = int(r.get("interactions") or 0)
    base = r.get("combination") or ("—" if not n else "")
    if r.get("is_total"):
        base = "—"
    return f"{base}+{n}ix" if n else str(base)


def _cells(r: dict) -> dict:
    return {
        "drug": r["drug"],
        "time": ("cached" if r.get("reused_cache")
                 else _hms(r["elapsed_s"], flag_suspect=not r.get("is_total"))),
        "papers": f"{r['papers']}/{r['relevant']}",
        "fulltext": f"{r['grobid']}/{r['jats']}/{r['pdftext']}/{r['abstract_only']}",
        "access": f"{r['oa']}/{r['non_oa']}/{r['no_pdf']}",
        "supp": f"{r['supp_nonmem']}/{r['supp_other']}",
        "combo": _combo_cell(r),
        "eu": _eu_cell(r),
        "review": f"{r['review_papers']}/{r['review_records']}",
        "built": str(r["pk_review_models"]),
        "gapfill": f"{r['pk_gapfill']}/{r['pd_gapfill']}/"
                   f"{'—' if r['pgx_gapfill'] is None else r['pgx_gapfill']}",
        "poppk": f"{r['poppk_extracted']}/{r['poppk_rejected']}/{r['poppk_other']}",
        "pd": f"{r['pd_extracted']}/{r['pd_rejected']}/{r['pd_other']}",
        "pgx": f"{r['pgx_extracted']}/{r['pgx_rejected']}/{r['pgx_other']}",
        "tokens": ("cached" if r.get("reused_cache")
                   else f"{_n(r['tokens_in'])}/{_n(r['tokens_out'])}"),
    }


def print_table(rows: list[dict], title: str) -> None:
    cells = [_cells(r) for r in rows]
    total = _cells(total_row(rows)) if rows else None
    all_cells = cells + ([total] if total else [])
    # Fall back to the header widths when a panel has NO rows, rather than an empty dict:
    # every lookup below is widths[k], so an empty panel used to raise KeyError('drug') and
    # kill the whole report. It first bit on tg-AIR-1, whose toxins resolve to no drug_* dir,
    # but any panel that resolves to nothing would have done it.
    widths = ({k: max(len(h), *(len(c[k]) for c in all_cells)) for k, h in COLUMNS}
              if all_cells else {k: len(h) for k, h in COLUMNS})
    line = "  ".join(h.ljust(widths[k]) for k, h in COLUMNS)
    print(f"\n=== {title} ===")
    print(line)
    print("-" * len(line))
    for c in cells:
        print("  ".join(c[k].ljust(widths[k]) for k, _ in COLUMNS))
    if total:
        print("-" * len(line))
        print("  ".join(total[k].ljust(widths[k]) for k, _ in COLUMNS))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="ddd,dbs,dph,dse",
                    help="comma-separated panels to report: ddd, dbs, dph, dse, or any "
                         "'dg-*' ATC run group (e.g. dg-N02A-1)")
    ap.add_argument("--csv", help="write the full per-drug rows (every raw column) to CSV")
    ap.add_argument("--markdown", help="write the rendered table to a markdown file")
    ap.add_argument("--html", help="write a standalone HTML page (publishable as an Artifact)")
    ap.add_argument("--benchmark-root", default=str(paths.benchmark_root()),
                    help="benchmark output root whose per-tag regression.json feeds the page's "
                         "benchmark tables (default: benchmark/)")
    args = ap.parse_args()

    panels = [p.strip() for p in args.source.split(",") if p.strip()]
    for p in panels:
        try:
            panel_names(p)
        except Exception as e:
            ap.error(f"unknown panel {p!r} ({e}) — choose from {sorted(PANELS)}, a 'dg-*' or a 'tg-*' "
                     f"group (python -m pharmacolib.drug_groups --list)")

    all_rows, md = [], []
    for panel in panels:
        rows = [r for r in (drug_row(n) for n in panel_names(panel)) if r]
        for r in rows:
            r["panel"] = panel
        all_rows += rows + ([total_row(rows)] if rows else [])
        print_table(rows, f"{panel} ({len(rows)} drug(s))")
        md.append(f"## {panel} ({len(rows)} drugs)\n")
        md.append("| " + " | ".join(h for _, h in COLUMNS) + " |")
        md.append("|" + "|".join("---" for _ in COLUMNS) + "|")
        for r in rows:
            c = _cells(r)
            md.append("| " + " | ".join(c[k] for k, _ in COLUMNS) + " |")
        if rows:
            t = _cells(total_row(rows))
            md.append("| " + " | ".join(f"**{t[k]}**" for k, _ in COLUMNS) + " |")
        md.append("")

    if args.csv and all_rows:
        # Field set is the UNION across rows: a panel TOTAL row carries `drugs` that a drug row
        # does not, and DictWriter raises on any key missing from fieldnames (it wrote the first
        # panel and died on its total). `is_total` is an internal render flag — not a column.
        fields, seen = [], set()
        for r in all_rows:
            for k in r:
                if k != "is_total" and k not in seen:
                    seen.add(k)
                    fields.append(k)
        with open(args.csv, "w", newline="", encoding="utf-8") as f:
            w = _csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(all_rows)
        print(f"\n[report] per-drug rows → {args.csv}")
    if args.markdown:
        Path(args.markdown).write_text("\n".join(md), encoding="utf-8")
        print(f"[report] table → {args.markdown}")
    if args.html and all_rows:
        from pharmacolib.pk.report_html import write_html
        write_html(all_rows, args.html, benchmark_root=args.benchmark_root)
        print(f"[report] page → {args.html}")




# ── notes ────────────────────────────────────────────────────────────────────

_EU_NOTE = {
    "authorised_eu_central": ("EU authorised", "ok"),
    "withdrawn_eu_central": ("EU withdrawn", "bad"),
    "never_authorised_eu_central": ("never EU central", "mut"),
}


def note_chips(r: dict) -> list:
    """[(text, kind)] for the notes column — the things about a drug that explain its row.

    Ordered by what a reader needs first: what the drug IS, then whether it is still on the
    market, then why a zero in one of the domain columns is not a failure. Kinds map to the
    renderers' existing classes (ok / bad / mut / warn), so no new styling is needed.
    """
    out = []
    combo = (r.get("combination") or "").strip()
    if combo:
        ix = _int(r.get("interactions"))
        out.append((f"combination · {combo}" + (f" · {ix} ix" if ix else ""), "mut"))

    eu = _EU_NOTE.get(str(r.get("eu_status") or ""))
    groups = [str(g).lower() for g in (r.get("drugbank_groups") or [])]
    if "withdrawn" in groups:
        out.append(("withdrawn (DrugBank)", "bad"))
    elif eu:
        out.append(eu)
    if "approved" not in groups and "investigational" in groups:
        out.append(("investigational", "mut"))
    if "illicit" in groups:
        out.append(("illicit", "mut"))

    # Why a domain shows 0 extracted. Both of these are ordinary outcomes, not failures, and
    # without the note a reader cannot tell them apart from "nothing was tried".
    if not _int(r.get("pgx_extracted")) and _int(r.get("pgx_other")):
        out.append((f"PGx guideline-only ({_int(r.get('pgx_other'))})", "mut"))
    if not _int(r.get("poppk_extracted")) and _int(r.get("poppk_rejected")):
        out.append((f"popPK all rejected ({_int(r.get('poppk_rejected'))})", "warn"))

    if r.get("has_truth"):
        out.append(("curated truth", "ok"))
    if _int(r.get("curated_models")):
        n = _int(r.get("curated_models"))
        out.append((f"{n} exemplar model{'s' if n > 1 else ''}", "ok"))
    return out


def _int(v) -> int:
    try:
        return int(v or 0)
    except (TypeError, ValueError):
        return 0



# ── corpus inventory ─────────────────────────────────────────────────────────
#
# The per-drug rows answer "what happened to this drug". This answers the other question a
# reader has: what is in the corpus, and how much of it can actually be USED.
#
# The two are not the same, and the gap is the point. A record is "extracted" when the
# pipeline believed it; it is SIMULATABLE only when it carries the parameters a model needs
# to run. For popPK those differ by half, for PD by twenty-fold — so both numbers are
# reported side by side rather than the flattering one alone.
#
# Everything here is read from artifacts already on disk: no LLM, no network, a few seconds.

_PK_CL = {"Q22", "Q23", "Q24", "Q351", "Q375"}  # clearance, incl. metabolite CL
_PK_V = {"Q61", "Q63", "Q64", "Q367", "Q376"}   # a volume of distribution
_PD_POTENCY = {"Q321", "Q322"}                  # EC50 / IC50
_PD_EMAX = {"Q320", "Q38"}                      # Emax / E
_PD_E0, _PD_HILL, _PD_KE0 = {"Q324"}, {"Q325"}, {"Q326"}
_PD_TURNOVER = {"Q327", "Q328"}                 # kin / kout
_EQVAR = "Q900"                                 # covariate equation rows


def _ids(rec: dict) -> set:
    return {str(p.get("parameter_id")) for p in (rec.get("parameters") or [])}


def _iter_records(fname: str, dirs=None):
    """Yield every EXTRACTED record of one domain across the store."""
    for d in (dirs if dirs is not None else
              list(paths.resolve_source_dirs("all")) + list(paths.iter_toxin_dirs())):
        f = d / "papers" / fname
        if not f.is_file():
            continue
        recs = _load(f) or {}
        for r in recs.values():
            if isinstance(r, dict) and r.get("status") == "extracted":
                yield r


def corpus_stats(dirs=None) -> dict:
    """{'pk': {...}, 'pd': {...}, 'pgx': {...}} — structure and usability per domain."""
    from collections import Counter

    pk = {"total": 0, "topology": Counter(), "parameterization": Counter(),
          "simulatable": 0, "covariates": 0}
    for r in _iter_records("_interpretv2.yaml", dirs):
        pk["total"] += 1
        pk["topology"][str(r.get("topology_template") or "unclassified")] += 1
        pk["parameterization"][str(r.get("parameterization") or "unknown")] += 1
        ids = _ids(r)
        if ids & _PK_CL and ids & _PK_V:
            pk["simulatable"] += 1          # a clearance AND a volume: enough to run
        if _EQVAR in ids:
            pk["covariates"] += 1

    pd = {"total": 0, "family": Counter(), "driver": Counter(), "tier": Counter(),
          "emax_runnable": 0, "turnover_runnable": 0, "effect_cmt": 0}
    for r in _iter_records("_interpretpd.yaml", dirs):
        pd["total"] += 1
        pd["family"][str(r.get("model_family") or "unclassified")] += 1
        pd["driver"][str((r.get("driver") or {}).get("kind") or "none")] += 1
        pd["tier"][str(r.get("pd_tier") or "none")] += 1
        ids = _ids(r)
        if ids & _PD_POTENCY and ids & _PD_EMAX:
            pd["emax_runnable"] += 1        # potency + Emax: a curve can be drawn
        if ids & _PD_TURNOVER:
            pd["turnover_runnable"] += 1
        if ids & _PD_KE0:
            pd["effect_cmt"] += 1
    pd["simulatable"] = pd["emax_runnable"] + pd["turnover_runnable"]

    pgx = {"total": 0, "mechanism": Counter(), "targets_pk": 0, "genes": Counter()}
    for r in _iter_records("_interpretpgx.yaml", dirs):
        pgx["total"] += 1
        pgx["mechanism"][str(r.get("mechanism") or "unclassified")] += 1
        if r.get("target_parameter_id"):
            pgx["targets_pk"] += 1          # shifts a named PK parameter, so it can be applied
        if r.get("gene"):
            pgx["genes"][str(r.get("gene"))] += 1
    pgx["gene_count"] = len(pgx["genes"])
    return {"pk": pk, "pd": pd, "pgx": pgx}

if __name__ == "__main__":
    main()
