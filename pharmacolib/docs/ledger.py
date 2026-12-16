#!/usr/bin/env python3
"""
docs/ledger.py — the extraction ledger, rendered into the docsify index page.

Same content as pk.report_html's standalone page (pk.report_extraction + pk.report_html): summary
tiles, one table per curated panel with a TOTAL row, and the benchmark scores per model tag.
The difference is that every drug here LINKS to its generated page when one exists.

Three properties the docs site needs and the standalone page does not:

  deterministic   docs/build.py hashes before writing, so a wall-clock stamp would make every
                  run dirty. The stamp is derived from the newest KB artifact instead: it moves
                  when the data moves, not when the clock does.
  cheap to redo   computing the rows walks every paper of every panel drug (~1-2 min). The
                  result is cached in docs/.ledger.json, keyed by that same newest-artifact
                  mtime, so a rebuild with unchanged inputs costs one stat per drug.
  self-contained  the styles are scoped under `.pklg` and take their colours from docsify's own
                  CSS variables where it defines them, so the ledger cannot restyle drug pages.
"""
from __future__ import annotations

import functools
import html
import json
import re
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import report_extraction as rx
from pharmacolib.pk.report_html import read_benchmarks
from pharmacolib.pk import run_state
from pharmacolib.docs.build import short_citation


def _ts() -> str:
    """Log timestamp. The skip messages below called it without a definition, so a failing
    corpus or species count raised NameError instead of being skipped."""
    import datetime
    return datetime.datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")

PANELS = ("ddd", "dbs", "dph", "dse", "dn1", "do1", "dku")
PANEL_NOTE = {
    "ddd": "Curated reference panel; overlaps other panels",
    "dbs": "Selected drug panel",
    "dph": "Diverse PGx/ATC panel",
    "dse": "Incretin/GLP-1 panel",
    "dn1": "Non-ATC modelling panel",
    "do1": "Oncology panel of the ADR records",
    "dku": "Precision-dosing (TDM) panel",
}
CACHE_NAME = ".ledger.json"


# ── data ──────────────────────────────────────────────────────────────────────

def kb_mtime(names: list[str]) -> float:
    """Newest mtime across the panel drugs' papers/ dirs — one stat per drug. Both the cache
    key and the page's 'as of' stamp: it moves only when an extraction actually wrote."""
    newest = 0.0
    for name in names:
        d = rx._drug_dir(name)
        if d is None:
            continue
        p = d / "papers"
        if p.is_dir():
            newest = max(newest, p.stat().st_mtime)
    return newest


# ── per-drug row cache ───────────────────────────────────────────────────────
#
# The ledger and the ATC class pages both used ONE key for all their rows: the newest papers/
# mtime over every drug involved. A single drug moving — one docs or scholar run — therefore
# threw every row away, and an aggregate refresh after rendering 51 combination pages spent
# >20 min rebuilding all 3,922 ATC rows (KB on a synced folder) to change a handful of them.
# Rows are now cached per drug, each keyed by that drug's OWN folder mtimes, so a refresh
# rebuilds only the drugs that moved and costs a few stats for the rest.
ROW_CACHE_NAME = ".drug_rows.json"
# The folders drug_row reads (papers/, extracted/, the models it counts, the drug folder for
# its root files). A directory mtime moves when an entry is created, removed or replaced —
# what the pipeline's writers do — so this key is strictly finer than the old global one.
_ROW_STAMP_DIRS = ("", "papers", "extracted", "models")


def drug_stamp(name: str) -> list[float] | None:
    """The per-drug cache key: mtimes of the folders drug_row reads (0 for a missing one),
    or None when the drug does not resolve."""
    d = rx._drug_dir(name)
    if d is None:
        return None
    out = []
    for sub in _ROW_STAMP_DIRS:
        p = d / sub if sub else d
        try:
            out.append(p.stat().st_mtime)
        except OSError:
            out.append(0.0)
    return out


def _seed_from_global(cache: dict, legacy: Path, names: list[str]) -> int:
    """Adopt rows from an old single-key cache ({"kb_mtime", "rows": {name: row}}, the former
    .atc_rows.json). Its stamp was the newest papers/ mtime when it was written, so a row is
    still valid for every drug whose papers/ has not moved past it. Returns rows adopted."""
    try:
        blob = json.loads(legacy.read_text(encoding="utf-8"))
        old_stamp, old_rows = float(blob["kb_mtime"]), blob["rows"]
    except Exception:
        return 0
    if not isinstance(old_rows, dict):
        return 0
    n = 0
    for name in names:
        if name in cache.get("rows", {}) or name not in old_rows:
            continue
        st = drug_stamp(name)
        if st is None or st[1] > old_stamp:          # papers/ moved since the old cache
            continue
        cache.setdefault("rows", {})[name] = {"stamp": st, "row": old_rows[name]}
        n += 1
    return n


def cached_drug_rows(names, docs_dir: Path, *, force: bool = False,
                     rebuild: set | None = None, legacy: Path | None = None) -> tuple[dict, int]:
    """({name: drug_row(name) or None}, number rebuilt) through the per-drug cache in
    docs/.drug_rows.json. A row is rebuilt when its drug's stamp moved, when *force*, when the
    name is in *rebuild* (a drug of a run still in flight), or when the cache predates
    CACHE_SCHEMA. *legacy* names an old single-key cache to adopt rows from on first use."""
    names = sorted(set(names))
    path = Path(docs_dir) / ROW_CACHE_NAME
    cache: dict = {"schema": CACHE_SCHEMA, "rows": {}}
    if not force and path.is_file():
        try:
            blob = json.loads(path.read_text(encoding="utf-8"))
            if blob.get("schema") == CACHE_SCHEMA and isinstance(blob.get("rows"), dict):
                cache = blob
        except Exception:
            pass
    if not force and legacy is not None and legacy.is_file():
        _seed_from_global(cache, legacy, names)
    rows, built, rebuild = {}, 0, rebuild or set()
    for name in names:
        st = drug_stamp(name)
        hit = cache["rows"].get(name)
        if hit is not None and hit.get("stamp") == st and name not in rebuild:
            rows[name] = hit.get("row")
            continue
        try:
            row = rx.drug_row(name)
        except Exception:
            row = None
        cache["rows"][name] = {"stamp": st, "row": row}
        rows[name] = row
        built += 1
    if built or not path.is_file():
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(cache, sort_keys=True, default=str), encoding="utf-8")
        tmp.replace(path)
    return rows, built


def group_labels(*, log_dir: str = "logs") -> list[str]:
    """Run groups to show: every label that has ever been STARTED and is not a curated panel.

    This is what makes the index self-extending — a new ATC group appears the first time it
    runs, with no code change and no registry edit. The registry holds ~400 groups; rendering
    all of them would be thousands of rows for runs that never happened, so run state, not the
    registry, decides membership. A label that no longer resolves to drugs (a renamed or
    deleted group) is dropped rather than raising.
    """
    out = []
    for lb in run_state.known_labels(log_dir=log_dir):
        if lb in PANELS:
            continue
        try:
            if rx.panel_names(lb):
                out.append(lb)
        except (KeyError, OSError):
            continue
    return sorted(out)


def _wanted_files() -> list[Path]:
    """Every drug's manual-fetch queue. A direct glob over the drug roots, not an rglob of the
    whole KB: ~0.4s across both roots, cheap enough to run on each build."""
    out: list[Path] = []
    for root in paths.drug_roots():
        out += sorted(root.glob("drug_*/papers/_wanted_pdfs.yaml"))
    return out


def wanted_stamp() -> tuple:
    """(count, newest mtime) over the queue files — a cache key component.

    Needed separately from kb_mtime, which only stats PANEL drugs: a queue written for a drug
    outside every panel would otherwise never invalidate the cache.
    """
    files = _wanted_files()
    return (len(files), max((f.stat().st_mtime for f in files), default=0.0))


def wanted_rows() -> list[dict]:
    """Flatten every drug's queue into one corpus-wide list of papers to fetch by hand."""
    rows: list[dict] = []
    for f in _wanted_files():
        try:
            y = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
        except (OSError, yaml.YAMLError):
            continue
        slug = f.parent.parent.name[len("drug_"):]
        for r in y.get("papers") or []:
            rows.append({**r, "drug": y.get("drug") or slug, "slug": slug})
    rank = {"poppk": 0, "pd": 1, "pgx": 2}
    return sorted(rows, key=lambda r: (rank.get(str(r.get("domain") or "poppk"), 9),
                                       -(r.get("relevance_score") or 0),
                                       str(r.get("drug")), str(r.get("stem"))))


def _panel_names(*, log_dir: str = "logs") -> dict:
    names = {p: list(rx.PANELS[p]()) for p in PANELS if p in rx.PANELS}
    for lb in group_labels(log_dir=log_dir):
        names[lb] = list(rx.panel_names(lb))
    return names


# Bumped when drug_row gains fields the renderers read: a cache written before them would
# otherwise be served — it is keyed by KB / run / wanted mtimes, none of which a code change
# moves — and the new tile would read zeros. 2: the wanted-PDF yield fields (2026-10-09).
# 3: papers_extracted, for the papers tile (2026-11-15).
CACHE_SCHEMA = 3


_TALLY_DOMAINS = (("poppk", "pk"), ("pd", "pd"), ("pgx", "pgx"))


def apply_tally(rows: list[dict], docs_dir: Path) -> list[dict]:
    """Replace each row's popPK/PD/PGx extracted/rejected/other with the tally its drug page
    was rendered from (the `tally` field of docs/.index.json), and re-total the panels.

    drug_row counts the scholar's validate caches, which keep keys a later run no longer
    emits (tolvaptan's _validatepd.yaml held 35 responses after the rerun interpreted one)
    and never see the reviewer's verdict, so the ledger and the sidebar disagreed. A drug
    without a page, or one rendered before entries carried a tally, keeps drug_row's counts.
    Applied after the cache is read as well: the index moves with every render, the KB
    mtime the cache is keyed by does not."""
    from pharmacolib.docs.nav import read_index_store
    tallies = {k: e["tally"] for k, e in read_index_store(docs_dir).items()
               if isinstance(e.get("tally"), dict)}
    if not tallies:
        return rows
    out, panel_rows = [], []

    def flush():
        if panel_rows:
            t = rx.total_row(panel_rows)
            t["panel"] = panel_rows[0].get("panel")
            out.append(t)

    for r in rows:
        if r.get("is_total"):
            flush()
            panel_rows = []
            continue
        # drug_row's own resolution, so a row and its tally name the same folder (in toxin
        # mode a plain lookup prefers the identity-only toxin of the same name).
        d = rx._drug_dir(r.get("drug") or "")
        t = tallies.get(d.name) if d else None
        if t:
            r = dict(r)
            for dom, key in _TALLY_DOMAINS:
                e, rej, o = (list(t.get(key) or []) + [0, 0, 0])[:3]
                r[f"{dom}_extracted"], r[f"{dom}_rejected"], r[f"{dom}_other"] = e, rej, o
        out.append(r)
        panel_rows.append(r)
    flush()
    return out


def collect(docs_dir: Path, *, refresh: bool = False) -> dict:
    """{stamp, rows} for every panel drug, cached in docs/.ledger.json.

    The cache is keyed by the newest KB artifact mtime, so it is reused only while the KB has
    not moved — no staleness window, no manual invalidation."""
    panel_names = _panel_names()
    names = [n for ns in panel_names.values() for n in ns]
    stamp = kb_mtime(names)
    # Second key component: a group that just finished may not have moved any KB file this
    # build (its last write can predate the run's end), and would otherwise be served stale
    # from cache. A label still RUNNING is in flight by definition, so the cache is bypassed
    # entirely while one is live.
    runs = run_state.all_states()
    rstamp = run_state.stamp()
    wstamp = wanted_stamp()
    live = any(v.get("status") == run_state.RUNNING for v in runs.values())
    cache = docs_dir / CACHE_NAME
    old_runs: dict = {}
    if not refresh and cache.is_file():
        try:
            blob = json.loads(cache.read_text(encoding="utf-8"))
            old_runs = blob.get("runs") or {}
            if not live and blob.get("schema") == CACHE_SCHEMA and blob.get("kb_mtime") == stamp \
                    and blob.get("run_mtime") == rstamp \
                    and tuple(blob.get("wanted_stamp") or ()) == wstamp and blob.get("rows"):
                blob["rows"] = apply_tally(blob["rows"], docs_dir)
                return blob
        except Exception:
            pass

    # A miss no longer rebuilds every row: each drug's row comes from the per-drug cache and is
    # rebuilt only when its own folders moved — or when its run group is in flight, or changed
    # state since the cached ledger (the reasons the whole cache used to be bypassed).
    rebuild = {n for lb, ns in panel_names.items()
               if (runs.get(lb) or {}).get("status") == run_state.RUNNING
               or (runs.get(lb) != old_runs.get(lb)) for n in ns}
    by_name, _ = cached_drug_rows(names, docs_dir, force=refresh, rebuild=rebuild)
    rows = []
    for panel, ns in panel_names.items():
        prs = [dict(r) for r in (by_name.get(n) for n in ns) if r]
        for r in prs:
            r["panel"] = panel
        if prs:
            t = rx.total_row(prs)
            t["panel"] = panel
            rows += prs + [t]
    blob = {"schema": CACHE_SCHEMA, "kb_mtime": stamp, "run_mtime": rstamp, "runs": runs, "rows": rows,
            "wanted_stamp": wstamp, "wanted": wanted_rows()}
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(blob, indent=1, sort_keys=True, default=str), encoding="utf-8")
    blob["rows"] = apply_tally(rows, docs_dir)
    return blob


# ── rendering ─────────────────────────────────────────────────────────────────

# Presentation lives in pharmacolibrary-docs/assets/css/ledger.css.



def _i(r, k):
    v = r.get(k)
    return 0 if v in (None, "", "None") else int(float(v))



def _bar(parts) -> str:
    total = sum(v for _, v, _ in parts)
    if not total:
        return '<div class="bar"></div>'
    seg = "".join(f'<span class="{c}" style="width:{100 * v / total:.4f}%" title="{l}: {v}"></span>'
                  for l, v, c in parts if v)
    return f'<div class="bar">{seg}</div>'


def _triad(e, r, o) -> str:
    return (f'<span class="n"><b class="ok">{e}</b><span class="sl">/</span>'
            f'<b class="bad">{r}</b><span class="sl">/</span><span class="mut">{o}</span></span>')


def _hms(sec, *, flag: bool = True) -> str:
    if not sec:
        return '<span class="nil">—</span>'
    sec = float(sec)
    h, rem = divmod(int(sec), 3600)
    m, s = divmod(rem, 60)
    out = f"{h}:{m:02d}:{s:02d}" if h else f"{m}:{s:02d}"
    if flag and sec > rx.SUSPECT_ELAPSED_S:
        return (f'<span class="warn" title="longer than a day — the run was interrupted and '
                f'resumed, so this spans the gap">{out}</span>')
    return out


def _num(v) -> str:
    return f"{v:,}" if v else ('0' if v == 0 else '<span class="nil">—</span>')


def _toxin_name(slug: str) -> str | None:
    """A toxin's display name (its manifest's common_name), read from the first lines of the
    manifest only: toxin run groups list thousands of toxins."""
    m = Path(paths.TOXINS) / f"toxin_{slug}" / "manifest.yaml"
    try:
        with m.open(encoding="utf-8") as fh:
            for _, line in zip(range(80), fh):
                if line.startswith("common_name:"):
                    v = yaml.safe_load(line).get("common_name")
                    return str(v).strip() or None if v is not None else None
    except (OSError, yaml.YAMLError, AttributeError):
        return None
    return None


def _drug_cell(name: str, docs_dir: Path, link_prefix: str) -> str:
    """Link a drug to its generated page — only when that page exists. A panel drug with no
    pipeline result is never rendered, and a link to it would 404. A toxin run row names the
    toxin by its slug ('112_trichloroethane'): it shows the toxin's common name and links its
    page, which the site keeps under drugs/toxin_{slug}/."""
    slug = name.replace("-", "_").lower()
    page = docs_dir / "drugs" / f"drug_{slug}" / "README.md"
    if page.is_file():
        return f'<a href="#/{link_prefix}/drug_{slug}/">{html.escape(name)}</a>'
    toxin = _toxin_name(slug)
    label = html.escape(toxin or name)
    if (docs_dir / "drugs" / f"toxin_{slug}" / "README.md").is_file():
        return f'<a href="#/{link_prefix}/toxin_{slug}/">{label}</a>'
    return label


def _notes(r: dict) -> str:
    """The notes cell: what the drug is, whether it is still marketed, and why a zero in a
    domain column is an outcome rather than a gap. Built from rx.note_chips so the site and
    the standalone HTML page say the same thing."""
    chips = rx.note_chips(r)
    if not chips:
        return '<span class="nil">—</span>'
    return " ".join(f'<span class="chip {kind}">{html.escape(text)}</span>' for text, kind in chips)


def _row_html(r: dict, docs_dir: Path, link_prefix: str, *, total: bool = False) -> str:
    ft = [("GROBID", _i(r, "grobid"), "s1"), ("JATS", _i(r, "jats"), "s2"),
          ("PDF text", _i(r, "pdftext"), "s3"), ("abstract only", _i(r, "abstract_only"), "s4")]
    ac = [("open access", _i(r, "oa"), "s2"), ("not open", _i(r, "non_oa"), "s5"),
          ("no PDF", _i(r, "no_pdf"), "s4")]
    name = "total" if total else _drug_cell(r["drug"], docs_dir, link_prefix)
    pgx_gap = r.get("pgx_gapfill")
    return (
        f'<tr><th scope="row">{name}</th>'
        f'<td class="n">{_hms(r.get("elapsed_s"), flag=not total)}</td>'
        f'<td class="n">{_i(r, "papers")}<span class="sl">/</span><b>{_i(r, "relevant")}</b></td>'
        f'<td>{_bar(ft)}<span class="mixnum">{_i(r,"grobid")}/{_i(r,"jats")}/'
        f'{_i(r,"pdftext")}/{_i(r,"abstract_only")}</span></td>'
        f'<td>{_bar(ac)}<span class="mixnum">{_i(r,"oa")}/{_i(r,"non_oa")}/{_i(r,"no_pdf")}</span></td>'
        f'<td>{_triad(_i(r,"poppk_extracted"), _i(r,"poppk_rejected"), _i(r,"poppk_other"))}</td>'
        f'<td>{_triad(_i(r,"pd_extracted"), _i(r,"pd_rejected"), _i(r,"pd_other"))}</td>'
        f'<td>{_triad(_i(r,"pgx_extracted"), _i(r,"pgx_rejected"), _i(r,"pgx_other"))}</td>'
        f'<td class="n">{_i(r,"supp_nonmem")}<span class="sl">/</span>{_i(r,"supp_other")}</td>'
        f'<td class="n">{_i(r,"review_papers")}<span class="sl">/</span>{_i(r,"review_records")}</td>'
        f'<td class="n">{_i(r,"pk_review_models")}</td>'
        f'<td class="n">{_i(r,"pk_gapfill")}<span class="sl">/</span>{_i(r,"pd_gapfill")}'
        f'<span class="sl">/</span>'
        f'{"<span class=\'nil\'>—</span>" if pgx_gap in (None, "", "None") else _i(r, "pgx_gapfill")}</td>'
        f'<td class="n">{_num(_i(r,"tokens_in"))}<span class="sl">/</span>{_num(_i(r,"tokens_out"))}</td>'
        f'<td class="notes">{_notes(r)}</td>'
        f'</tr>')


_HEAD = ('<thead><tr><th>drug</th><th>time</th><th>papers/rel</th><th>full text</th>'
         '<th>access</th>'
         '<th>popPK<br>e/r/o</th><th>PD<br>e/r/o</th><th>PGx<br>e/r/o</th>'
         '<th>suppl.<br>NONMEM/other</th><th>review sec.<br>papers/records</th>'
         '<th>built</th><th>gap-fill<br>pk/pd/pgx</th>'
         '<th>tokens<br>in/out</th><th>notes</th></tr></thead>')

_BADGE_TEXT = {run_state.RUNNING: "running", run_state.FINISHED: "finished",
               run_state.INTERRUPTED: "interrupted", run_state.NEVER_RUN: "no run"}
# (any other status prints its raw name; a fresh status only misses the nicer wording)


def _panel_drugs(key: str, rows: list[dict]) -> tuple[list[dict], dict | None]:
    """(drugs, TOTAL row) for one unit — a panel code or a run-group label; both key `panel`."""
    drugs = [r for r in rows if r.get("panel") == key and r.get("drug") != "TOTAL"]
    total = next((r for r in rows if r.get("panel") == key and r.get("drug") == "TOTAL"), None)
    return drugs, total


def _table(drugs: list[dict], total: dict | None, docs_dir: Path, link_prefix: str) -> str:
    """The scrolled per-drug table (presentation in pharmacolibrary-docs/assets/css/ledger.css)."""
    body = "".join(_row_html(r, docs_dir, link_prefix) for r in drugs)
    foot = (f'<tfoot>{_row_html(total, docs_dir, link_prefix, total=True)}</tfoot>'
            if total else "")
    return f'<div class="scroll"><table>{_HEAD}<tbody>{body}</tbody>{foot}</table></div>'


def _group_summary(label: str, drugs: list[dict], total: dict | None, st: dict) -> str:
    """The always-visible line for one run group: what it is, how the run went, what it
    yielded. Everything a reader needs to decide whether to open the drug table."""
    status = st.get("status", run_state.NEVER_RUN)
    meta, _atc = _group_meta(label, drugs, total, st)
    bits = [f'<span class="lbl">{html.escape(label)}</span>',
            f'<span class="badge b-{status}">{_BADGE_TEXT.get(status, status)}</span>',
            f'<span class="meta">{html.escape("  ·  ".join(meta))}</span>']
    return f'<summary>{"".join(bits)}</summary>'


@functools.lru_cache(maxsize=1)
def _registry() -> dict:
    """The drug-group registry, loaded once per build: _group_meta runs per group three
    times over (shard page, its summary, the overview index) and load_registry() re-parses
    the YAML file on every call — ~1,200 reads at 400 groups. Paths are stable while a build
    runs, as collect()'s one-shot blob already assumes."""
    from pharmacolib.drug_groups import load_registry
    try:
        return load_registry() or {}
    except Exception:
        return {}


def _group_meta(label: str, drugs: list[dict], total: dict | None,
                st: dict) -> tuple[list[str], str]:
    """The summary line's data bits, shared by the collapsed <summary> and the shard page's
    sub-heading: (meta strings, ATC codes). ATC comes from the drug-group registry; a
    non-drug-group label (toxins, oncology) yields an empty code list."""
    status = st.get("status", run_state.NEVER_RUN)
    atc = ", ".join((_registry().get(label) or {}).get("atc") or [])
    meta = [f"{len(drugs)} drugs"]
    if atc:
        meta.append(f"ATC {atc}")
    if (st.get("attempts") or 0) > 1:
        # a restarted label: 'finished' means the LAST attempt reached the end, not that one
        # pass covered every drug — see run_state's module docstring
        meta.append(f"{st['attempts']} attempts")
    if st.get("elapsed_h"):
        meta.append(f"{float(st['elapsed_h']):.2f} h")
    if st.get("finished_at"):
        meta.append(str(st["finished_at"])[:16].replace("T", " "))
    if total:
        yielded = " · ".join(
            f"{_i(total, f'{d}_extracted')} {lbl}"
            for d, lbl in (("poppk", "popPK"), ("pd", "PD"), ("pgx", "PGx")))
        meta.append(yielded)
    return meta, atc


def _wanted_counts(wanted: list[dict]) -> tuple[int, str]:
    """(n drugs, 'a popPK · b PD · c PGx') for the heading; shared by the shard pages."""
    from collections import Counter
    dom = Counter(str(r.get("domain") or "poppk") for r in wanted)
    drugs = len({r.get("slug") for r in wanted})
    counts = " · ".join(f"{dom[k]} {label}"
                        for k, label in _WANTED_DOMAIN.items() if dom.get(k))
    return drugs, counts


def _wanted_table(wanted: list[dict], docs_dir: Path, link_prefix: str) -> str:
    """The pooled retrieval-queue table: one row per wanted paper (one chunk of it)."""
    def esc(x):
        return (str(x).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))

    body = []
    for r in wanted:
        slug, doi, pmid = r.get("slug"), r.get("doi"), r.get("pmid")
        page = docs_dir / "drugs" / f"drug_{slug}"
        drug = (f'<a href="#/{link_prefix}/drug_{esc(slug)}/">{esc(r.get("drug") or slug)}</a>'
                if page.is_dir() else esc(r.get("drug") or slug))
        doi_c = (f'<a href="{esc(r.get("doi_url") or f"https://doi.org/{doi}")}">{esc(doi)}</a>'
                 if doi else '<span class="nil">—</span>')
        pm_c = (f'<a href="{esc(r.get("pubmed_url"))}">{esc(pmid)}</a>'
                if pmid and r.get("pubmed_url") else (esc(pmid) if pmid else "—"))
        cite = short_citation(r.get("authors"), r.get("title"), r.get("journal"),
                              r.get("year"))
        body.append(
            f'<tr><td>{drug}</td><td><code>{esc(r.get("stem"))}.pdf</code></td>'
            f'<td>{esc(cite)}</td>'
            f'<td>{esc(_WANTED_DOMAIN.get(str(r.get("domain") or "poppk"), r.get("domain")))}</td>'
            f'<td class="n">{esc(r.get("relevance_score"))}</td>'
            f'<td>{doi_c}</td><td>{pm_c}</td><td>{esc(r.get("reason"))}</td></tr>')
    return ('<div class="scroll"><table><thead><tr><th>drug</th><th>save as</th>'
            '<th>citation</th><th>domain</th><th>score</th>'
            '<th>DOI</th><th>PubMed</th><th>why wanted</th></tr></thead>'
            f'<tbody>{"".join(body)}</tbody></table></div>')


_WANTED_DOMAIN = {"poppk": "popPK", "pd": "PD", "pgx": "PGx"}
# Rows per _table page: the wanted queue's rows are tiny but it held ~25k of them
# (6.3 MB on one page), so it chunks like the curator queue.
_WANTED_MAX_ROWS = 1200


def _corpus(rows: list[dict], docs_dir: Path | None = None) -> str:
    """Three compact cards: what each domain contains, and how much of it can be run.

    The big number is the front page's: the records after validation and review (drugs and
    toxins, docs.build_set.live_numbers) when the entry store is there; the scholar-extracted rows
    — what the structure lines and the simulation criterion below are measured on — come second.

    Extracted and SIMULATABLE are shown as a pair. Extracted counts what the pipeline
    accepted; simulatable counts what carries the parameters a model needs — a clearance and
    a volume for popPK, a potency with an Emax (or a turnover rate) for PD, a named target
    parameter for PGx. For PD the two differ twenty-fold, so showing only the first would
    tell a reader they can use far more than they can.
    """
    try:
        from pharmacolib.pk.report_extraction import corpus_stats
        c = corpus_stats()
    except Exception as e:
        print(f"{_ts()} ledger: corpus inventory skipped ({type(e).__name__}: {e})")
        return ""

    def pct(n, d):
        return f"{100.0 * n / d:.1f}%" if d else "—"

    def mix(counter, n=3):
        top = sorted(counter.items(), key=lambda kv: -kv[1])[:n]
        return " · ".join(f"{html.escape(str(k))} {v}" for k, v in top) or "—"

    pk, pd, pgx = c["pk"], c["pd"], c["pgx"]
    cards = [
         ("popPK", pk["total"], pk["simulatable"], "Clearance and volume available",
         [("topology", mix(pk["topology"])),
          ("parameterisation", mix(pk["parameterization"], 2)),
          ("covariate equations", f'{pk["covariates"]} ({pct(pk["covariates"], pk["total"])})')]),
        ("PD", pd["total"], pd["simulatable"], "potency + Emax, or a turnover rate",
         [("family", mix(pd["family"])),
          ("driver", mix(pd["driver"], 2)),
           ("supported structures",
           f'Emax {pd["emax_runnable"]} · turnover {pd["turnover_runnable"]}'
           f' · effect-cmt {pd["effect_cmt"]}')]),
         ("PGx", pgx["total"], pgx["targets_pk"], "Named PK parameter modified",
         [("mechanism", mix(pgx["mechanism"], 2)),
          ("genes covered", str(pgx["gene_count"]))]),
    ]
    live = {}
    if docs_dir is not None:
        try:
            from pharmacolib.docs.build_set import live_numbers
            live = (live_numbers(docs_dir) or {}).get("total") or {}
        except Exception as e:
            print(f"{_ts()} ledger: card counts skipped ({type(e).__name__}: {e})")
    out = ['<h3 class="csechead">Corpus</h3>',
           '<div class="cstats">']
    for (name, total, usable, means, rows_), dom in zip(cards, ("pk", "pd", "pgx")):
        body = "".join(f"<tr><td>{html.escape(k)}</td><td>{v}</td></tr>" for k, v in rows_)
        counted = (live.get(dom) or {}).get("counted")
        head = (f'<div class="cnum"><b>{counted:,}</b><span>records after review · front-page count</span></div>'
                f'<div class="cnum"><b>{total:,}</b><span>extracted by the scholar, before review</span></div>'
                if counted is not None else
                f'<div class="cnum"><b>{total:,}</b><span>extracted records · before review</span></div>')
        out.append(
            f'<div class="cbox"><h4>{name}</h4>{head}'
            f'<div class="cnum"><b class="ok">{usable:,}</b>'
            f'<span>simulatable of the scholar-extracted · {pct(usable, total)}</span></div>'
            f'<table>{body}<tr><td>simulation criterion</td><td>{html.escape(means)}</td></tr></table>'
            f'</div>')
    out.append(_species_card())
    out.append("</div>")
    return "".join(out)


def atc_coverage(rows: list[dict], atc_dirs: set[str] | None = None) -> dict:
    """{total, processed, extracted} over the drugs WITH an ATC code — the whole ATC root
    (knowledgebase/drugs/), not just the panels and run groups the ledger lists.

    total     — every drug directory in the ATC root.
    processed — those the pipeline read, by coverage_stats' definition (a recorded run
                duration or papers on disk), counted ONCE however many panels or run groups
                list the drug.
    extracted — of those, the ones with at least one popPK, PD or PGx record."""
    from pharmacolib import paths
    from pharmacolib.pk.agent import slugify
    from pharmacolib.pk.report_extraction import DOMAINS

    if atc_dirs is None:
        root = Path(paths.DRUGS_ATC)
        atc_dirs = ({p.name for p in root.iterdir()
                      if p.is_dir() and p.name.startswith("drug_")} if root.is_dir() else set())

    def num(r, k):
        try:
            return float(r.get(k) or 0)
        except (TypeError, ValueError):
            return 0.0

    processed, extracted = set(), set()
    for r in rows:
        name = r.get("drug")
        if not name or name == "TOTAL" or r.get("is_total"):
            continue
        slug = slugify(str(name))                 # 'drug_<slug>', the directory name
        if slug not in atc_dirs:
            continue
        if num(r, "elapsed_s") or num(r, "papers"):
            processed.add(slug)
            if any(num(r, f"{d}_extracted") for d in DOMAINS):
                extracted.add(slug)
    return {"total": len(atc_dirs), "processed": len(processed), "extracted": len(extracted)}


_VALIDATE_FILES = ("_validatev2.yaml", "_validatepd.yaml", "_validatepgx.yaml")
_store_memo: dict = {}


def store_coverage(root) -> dict:
    """{read, extracted} over one whole store (drugs_non_atc/ or toxins/) — the ledger rows
    only list panels and run groups, which hold few non-ATC drugs and no toxin at all.

    read      — the pipeline went through it: a token-usage record, any validate cache, or the
                interactions file a combination product is read for (it books no tokens).
    extracted — at least one popPK / PD / PGx record with provisional status 'extracted'.
    One sequential walk (the share refuses parallel ones), a few stats per directory; memoised
    per process, since the intro and the ledger page both draw the tile."""
    root = Path(root)
    if str(root) in _store_memo:
        return _store_memo[str(root)]
    read = extracted = 0
    try:
        dirs = [p for p in root.iterdir() if p.is_dir()]
    except OSError:
        dirs = []
    for d in dirs:
        pdir = d / "papers"
        try:
            vals = [pdir / f for f in _VALIDATE_FILES if (pdir / f).is_file()]
            if not vals and not (pdir / "_token_usage.yaml").is_file() \
                    and not (pdir / "_interactions.yaml").is_file():
                continue
        except OSError:
            continue
        read += 1
        for f in vals:
            try:
                if "provisional_status: extracted" in f.read_text(encoding="utf-8", errors="ignore"):
                    extracted += 1
                    break
            except OSError:
                pass
    _store_memo[str(root)] = out = {"read": read, "extracted": extracted}
    return out


def toxin_records() -> dict:
    """Extracted records of the toxin store per domain, under the toxin names of the domains:
    TK (toxicokinetics = popPK records), TD (toxicodynamics = PD records) and TGx
    (toxicogenomics = PGx records), with the number of toxins that carry at least one.
    Memoised per process like `store_coverage`; one sequential walk over the toxin folders."""
    if "toxin_records" in _store_memo:
        return _store_memo["toxin_records"]
    from pharmacolib.pk.report_extraction import _iter_records
    dirs = list(paths.iter_toxin_dirs())
    out: dict = {}
    for key, fname in (("tk", "_interpretv2.yaml"), ("td", "_interpretpd.yaml"),
                       ("tgx", "_interpretpgx.yaml")):
        n = tox = 0
        for d in dirs:
            k = sum(1 for _ in _iter_records(fname, [d]))
            n += k
            tox += 1 if k else 0
        out[key] = {"records": n, "toxins": tox}
    _store_memo["toxin_records"] = out
    return out


def _species() -> dict:
    try:
        from pharmacolib.pk.species import species_stats
        return species_stats()
    except Exception as e:
        print(f"{_ts()} ledger: species counts skipped ({type(e).__name__}: {e})")
        return {}


def _species_card(top: int = 8) -> str:
    """A compact card beside the corpus cards: accepted records per species and domain —
    whose data the corpus is. No totals: they would repeat the corpus cards' counts under a
    different definition. Species is read per paper by an LLM (pk.species)."""
    sp = _species()
    if not sp:
        return ""
    doms = ("popPK", "PD", "PGx")
    ranked = sorted(sp.items(), key=lambda kv: (-sum(kv[1].values()), kv[0]))
    shown, rest = ranked[:top], ranked[top:]
    rows = [(k, v) for k, v in shown]
    if rest:
        rows.append((f"{len(rest)} others", {d: sum(v[d] for _, v in rest) for d in doms}))
    body = "".join(f"<tr><td>{html.escape(k)}</td>"
                   + "".join(f'<td class="n">{v[d]:,}</td>' for d in doms) + "</tr>"
                   for k, v in rows)
    # The unit differs from the corpus cards' on purpose, and says so: these are records that
    # PASSED their checks (popPK: the scholar's closed-form validate; PGx: also the
    # guideline-derived estimates), the corpus cards count every extracted record. Unlabelled,
    # the two totals (PGx 291 vs 137, popPK ~2,255 vs 4,012) read as a contradiction.
    return ('<div class="cbox"><h4>accepted records by species</h4>'
            '<table class="csp"><tr><td></td>'
            + "".join(f'<td class="n"><i>{d}</i></td>' for d in doms) + "</tr>"
            + body + '</table>'
            '<p class="cnote"><small>Records that passed their checks (popPK: closed-form '
            'checks; PGx: including guideline-derived estimates), so they differ from the '
            'extracted-record counts beside it.</small></p></div>')


# ── models and verdicts (from the per-drug index entries) ───────────────────

# public status term → bar colour (ledger.css s1..s5): green for the verdicts that reproduce
# the paper, gold for needs review, brown for rejected, grey for not yet judged
_VERDICT_BAR = {"curated": "s1", "reproduces": "s1", "caveats": "s2", "simulated": "s2",
                "not_simulated": "s4", "needs_review": "s3", "rejected": "s5"}


def model_stats(docs_dir: Path) -> dict:
    """Totals over docs/.index.json — the entries every drug page writes (build.model_stats_entry),
    so the tiles count the records the pages show, as the sidebar does.

    verdicts   {domain: {public term: n}} and the internal statuses behind them ('internal')
    by_scope   the same public-term counts per store: {'drug'|'toxin': {domain: {term: n}}},
               told apart by the entry's page directory (drug_* / toxin_*)
    models     generated Modelica files: pk, pd, quarantined
    replication {pass, fail, no_reference, no_check, stale} over popPK records
    agents     per store, the agent funnel (docs.agent_funnel) summed over the entries that
               carry it: {'drug'|'toxin': {domain: {scholar, engineer, reviewer, *_rules}}};
               agents_pages counts those entries
    counted / pages — entries carrying these fields / all entries (older entries lack them
    until the page is rebuilt or build_set --index-only refreshes them)."""
    from pharmacolib import status_vocab
    from pharmacolib.docs.nav import read_index_store
    entries = list(read_index_store(Path(docs_dir)).values())
    from pharmacolib.docs import agent_funnel
    out = {"pages": len(entries), "counted": 0, "models": {}, "replication": {},
           "verdicts": {}, "internal": {}, "by_scope": {"drug": {}, "toxin": {}},
           "agents": {"drug": {}, "toxin": {}}, "agents_pages": 0}

    def add(d, k, n):
        d[k] = d.get(k, 0) + int(n or 0)

    for e in entries:
        if "models" not in e:
            continue
        out["counted"] += 1
        for k, n in (e.get("models") or {}).items():
            add(out["models"], k, n)
        for k, n in (e.get("replication") or {}).items():
            add(out["replication"], k, n)
        scope = "toxin" if str(e.get("dir") or "").startswith("toxin_") else "drug"
        if "agents" in e:
            out["agents_pages"] += 1
            agent_funnel.merge(out["agents"][scope], e.get("agents") or {})
        for dom, hist in (e.get("verdicts") or {}).items():
            dv = out["verdicts"].setdefault(dom, {})
            di = out["internal"].setdefault(dom, {})
            ds = out["by_scope"][scope].setdefault(dom, {})
            for s, n in (hist or {}).items():
                t = status_vocab.term(s) or "other"
                add(di, s, n)
                add(dv, t, n)
                add(ds, t, n)
    return out


def library_counts() -> dict | None:
    """The released Modelica library's own index of exported models
    (Resources/Models/index.csv, written by export.pharmacolibrary_models): {version, pk, pd,
    pgx, models (all exported), drug_models, drugs, nondrugs (models), substances}. None
    without a library checkout. Rows of kind 'default' are not models of a paper."""
    import csv
    try:
        from pharmacolib.export.diagram import default_lib
        pkg = Path(default_lib())
        ver = re.search(r'\bversion\s*=\s*"([^"]+)"', pkg.read_text(encoding="utf-8"))
        with (pkg.parent / "Resources" / "Models" / "index.csv").open(encoding="utf-8",
                                                                      newline="") as fh:
            rows = [r for r in csv.DictReader(fh) if r.get("kind") != "default"]
    except Exception:
        return None
    dr = [r for r in rows if ".Drugs." in (r.get("model") or "")]
    nd = [r for r in rows if ".NonDrugs." in (r.get("model") or "")]
    n = lambda k: sum(1 for r in dr if r.get("kind") == k)            # noqa: E731
    return {"version": ver.group(1) if ver else None, "pk": n("pk"), "pd": n("pd"),
            "pgx": n("pgx"), "models": len(rows), "drug_models": len(dr),
            "drugs": len({r.get("entity") for r in dr}), "nondrugs": len(nd),
            "substances": len({r.get("entity") for r in nd}),
            # the reviewer's public verdict per model (index.csv 'verdict', since 2026-11-16)
            "verdicts": {v: sum(1 for r in rows if (r.get("verdict") or "") == v)
                         for v in dict.fromkeys(r.get("verdict") or "" for r in rows) if v}}


def _model_tiles(docs_dir: Path | None) -> list[tuple]:
    """Tile 1: generated models · how many replicate their paper, the library release below.
    Tile 2: the distribution of record verdicts, as a bar. Nothing without index entries."""
    if docs_dir is None:
        return []
    from pharmacolib import status_vocab
    try:
        ms = model_stats(docs_dir)
    except Exception as e:
        print(f"{_ts()} ledger: model tiles skipped ({type(e).__name__}: {e})")
        return []
    if not ms["counted"]:
        return []
    part = ("" if ms["counted"] == ms["pages"]
            else f" · counted over {ms['counted']:,} of {ms['pages']:,} drug pages")
    m, rp = ms["models"], ms["replication"]
    gen = sum(m.values())
    lib = library_counts()
    shipped = (f"{lib['models']:,} shipped in the {lib['version'] or ''} library".replace("  ", " ")
               if lib else "library release not found")
    tiles = [("Generated models · replicate paper",
              f"{gen:,} · {rp.get('pass', 0):,}",
              f"{shipped} · replication fails {rp.get('fail', 0):,}, "
              f"no reference values {rp.get('no_reference', 0):,}{part}")]
    tot: dict = {}
    for dom in ("pk", "pd", "pgx"):
        for k, n in (ms["verdicts"].get(dom) or {}).items():
            tot[k] = tot.get(k, 0) + n
    keys = [k for k in status_vocab.ORDER if tot.get(k)] + (["other"] if tot.get("other") else [])
    parts = [(status_vocab.TERMS[k][0] if k in status_vocab.TERMS else "other", tot[k],
              _VERDICT_BAR.get(k, "s4")) for k in keys]
    tiles.append(("Record verdicts (popPK · PD · PGx)",
                  f"{sum(tot.values()):,}",
                  " · ".join(f"{label.lower()} {n:,}" for label, n, _ in parts) + part,
                  _bar(parts)))
    return tiles


def _tiles(rows: list[dict], docs_dir: Path | None = None) -> str:
    d = [r for r in rows if r.get("drug") != "TOTAL"]
    T = lambda k: sum(_i(r, k) for r in d)                                   # noqa: E731
    full = T("grobid") + T("jats") + T("pdftext")
    rel = T("relevant")
    from pharmacolib.pk.report_extraction import coverage_stats
    from pharmacolib.pk.report_extraction import wanted_estimate as rx_wanted_estimate
    cov = coverage_stats(d)
    # Labels say what the number IS, sub-lines explain that same number — not a neighbouring
    # one. "drugs through the pipeline / 885 of 949" used to sit above "220 h of extraction",
    # which described neither figure above it.
    ext = T("papers_extracted")                    # papers with >=1 extracted record
    tiles = [
        ("Ledger drugs' papers: all · relevant · extracted", f"{T('papers'):,} · {rel:,} · {ext:,}",
         f"Extracted: {100 * ext / max(T('papers'), 1):.0f}% of all · "
         f"{100 * ext / max(rel, 1):.0f}% of relevant · before review · a paper once per drug"),
        ("Ledger drugs' full text (papers)", f"{full:,}",
         f"{T('abstract_only'):,} abstract-only papers"),
        ("Full-text sources (papers)", f"{T('grobid'):,} · {T('jats'):,}",
         "GROBID-parsed PDFs · publisher JATS XML"),
        ("LLM tokens", f"{T('tokens_in') / 1e6:.1f}M input",
         f"{T('tokens_out') / 1e6:.2f}M output · cross-checks included"),
        ("Domain coverage (drugs)", " · ".join(str(cov["by_domain"][x]) for x in ("poppk", "pd", "pgx")),
         "Drugs with popPK · PD · PGx records"),
    ]
    sp = _species()
    if sp:
        top = sorted(sp.items(), key=lambda kv: -sum(kv[1].values()))[:4]
        tiles.append(("Accepted records by species (top 4)",
                      " · ".join(f"{sum(v.values()):,}" for _, v in top),
                      " · ".join(k for k, _ in top)))
    # The wanted queue: PDFs requested · how many of them are expected to give a record, at the
    # extracted share of relevant papers (the tile above) — the queue is filled with papers a
    # relevance pass already kept. It used to show "wanted · expected new records · share of
    # relevant full texts giving a record" (13,839 · ~10,104 · 37%), and the 37% read as a
    # ratio of the two numbers beside it, which it was not.
    # Each drug counted once (pk.report_extraction.wanted_estimate).
    we = rx_wanted_estimate(d)
    if we["wanted"]:
        hit = ext / max(rel, 1)
        tiles.append(("Wanted PDFs · expected extracted",
                      f"{we['wanted']:,} · ~{round(we['wanted'] * hit):,}",
                      f"At the extracted share of relevant papers ({100 * hit:.0f}%)"))
    # first, always (also when one store is empty or absent): how much of each store the
    # pipeline has read, and how much of that gave records (one definition for all three — run
    # evidence in the store — so the counts compare; the ledger rows reach only the panels and
    # run groups)
    from pharmacolib import paths as _paths
    a, non, tox = (store_coverage(r) for r in
                   (_paths.DRUGS_ATC, _paths.DRUGS_NON_ATC, _paths.TOXINS))
    tiles.insert(0,
        ("Drugs processed: ATC / non-ATC / toxins",
         f"{a['read']:,} / {non['read']:,} / {tox['read']:,}",
         f"{a['extracted']:,} / {non['extracted']:,} / {tox['extracted']:,} "
         f"with ≥1 popPK/PD/PGx record before review"))
    tr = toxin_records()
    tiles.insert(1,
        ("Toxins: TK · TD · TGx records",
         " · ".join(f"{tr[k]['records']:,}" for k in ("tk", "td", "tgx")),
         "Extracted records in the toxin store: toxicokinetics · toxicodynamics · toxicogenomics, "
         "in "
         + " · ".join(f"{tr[k]['toxins']:,}" for k in ("tk", "td", "tgx")) + " toxins"))
    # the whole knowledge base's literature, unique papers (the rows above reach only the panels
    # and run groups); only with a docs dir, as it walks every folder
    if docs_dir is not None:
        try:
            from pharmacolib.docs import literature
            from pharmacolib.docs.build_set import live_numbers
            rec = ((live_numbers(docs_dir) or {}).get("total") or {}).get("papers")
            for i, t in enumerate(literature.tiles(literature.census(), rec)):
                tiles.insert(2 + i, t)
        except Exception as e:                   # noqa: BLE001 — a tile, not the page
            print(f"{_ts()} ledger: literature tiles skipped ({type(e).__name__}: {e})")
    tiles += _model_tiles(docs_dir)
    # a tile is (label, value, sub-line) or, with a bar under the value, (…, bar html)
    return ('<div class="tiles">'
            + "".join(f'<div class="tile"><i>{html.escape(t[0])}</i><b>{t[1]}</b>'
                      f'{t[3] if len(t) > 3 else ""}<em>{html.escape(t[2])}</em></div>'
                      for t in tiles)
            + '</div>')


def _spark(vals: list, *, w: int = 84, h: int = 18) -> str:
    """An inline SVG sparkline of F1 values; the last point is a dot. The axis follows the data
    but spans at least 0.1, so a change inside the noise band reads as flat."""
    pts = [(i, v) for i, v in enumerate(vals) if isinstance(v, (int, float))]
    if not pts:
        return ""
    lo, hi = min(v for _, v in pts), max(v for _, v in pts)
    mid, span = (lo + hi) / 2, max(hi - lo, 0.1)
    n = max(len(vals) - 1, 1)
    xy = [(2 + (w - 4) * i / n, 2 + (h - 4) * (0.5 - (v - mid) / span)) for i, v in pts]
    line = (f'<polyline fill="none" stroke="currentColor" stroke-width="1.5" points="'
            + " ".join(f"{x:.1f},{y:.1f}" for x, y in xy) + '"/>') if len(xy) > 1 else ""
    x, y = xy[-1]
    return (f'<svg width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img" '
            f'aria-label="F1 over the last {len(vals)} runs">{line}'
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2" fill="currentColor"/></svg>')


def trend_cell(vals: list, noise: float) -> str:
    """The table's trend cell: a sparkline of the F1 over the runs and a marker — up, down or
    the same as the previous run (a change within `noise` is the same). A model with one run has
    no trend yet."""
    pts = [v for v in vals if isinstance(v, (int, float))]
    if len(pts) < 2:
        return '<span class="nil" title="only one run recorded so far">first run</span>'
    d = pts[-1] - pts[-2]
    if abs(d) <= noise:
        mark, cls, word = "▬", "mut", "same"
    elif d > 0:
        mark, cls, word = "▲", "ok", "up"
    else:
        mark, cls, word = "▼", "bad", "down"
    return (f'<span class="{cls}" title="{word}: {d:+.3f} F1 against the previous run">'
            f'{_spark(vals[-8:])} {mark}</span>')


def _hh(sec) -> str:
    """Time in one unit for the whole table: hours and minutes, '0:14 h', '4:23 h'."""
    if not isinstance(sec, (int, float)) or sec <= 0:
        return '<span class="nil">—</span>'
    m = int(round(sec / 60))
    return f"{m // 60}:{m % 60:02d} h"


def _tok(n) -> str:
    if not isinstance(n, (int, float)):
        return '<span class="nil">—</span>'
    return f"{n / 1e6:.2f}M" if n >= 1e6 else (f"{n / 1e3:.0f}k" if n >= 1e3 else str(int(n)))


def _f3(x) -> str:
    return f"{x:.3f}" if isinstance(x, (int, float)) else '<span class="nil">—</span>'


def _bench_latest(history_path=None):
    """(history, {(model, variant): newest pooled row}, model order) of the periodic benchmark;
    pooled = popPK + PD + PGx with the counts summed (bench_periodic.with_pooled)."""
    from pharmacolib.evaluation import periodic as bp
    hist = bp.load_history(Path(history_path) if history_path else bp.HISTORY)
    if not hist:
        return [], {}, []
    lat = {(r["model"], r["variant"]): r for r in bp.latest(hist) if r["domain"] == "all"}
    try:
        order = [e["model"] for e in bp.load_models()]
    except Exception:                                              # noqa: BLE001
        order = []
    models = order + sorted({m for m, _ in lat} - set(order))
    return hist, lat, [m for m in models if any((m, v) in lat for v in bp.VARIANTS)]


def benchmark_table(history_path=None) -> str:
    """The model benchmark table: one row per e-INFRA CZ model, the staged scholar's pooled
    TP/FP/FN/TN, accuracy, precision, F1, the naive one-call scholar's F1, time, tokens in and
    out — best F1 first. '' when no run is recorded."""
    hist, lat, models = _bench_latest(history_path)
    if not models:
        return ""
    from pharmacolib.evaluation import periodic as bp
    run_ids = [r["run_id"] for r in bp.runs(hist)]
    pooled = {(r["model"], r["variant"], r["run_id"]): r for r in bp.with_pooled(hist) if r["domain"] == "all"}

    def f1_series(m):
        return [(pooled.get((m, "staged", i)) or {}).get("f1") if (pooled.get((m, "staged", i)) or {}).get("scored") else None
                for i in run_ids]

    def key(m):
        r = lat.get((m, "staged")) or {}
        return -(r.get("f1") if isinstance(r.get("f1"), (int, float)) else -1)
    rows = []
    for m in sorted(models, key=key):
        st, nv = lat.get((m, "staged")), lat.get((m, "naive"))
        if st and st.get("scored"):
            cells = (f'<td class="n ok">{st["TP"]}</td><td class="n bad">{st["FP"]}</td>'
                     f'<td class="n bad">{st["FN"]}</td><td class="n">{st["TN"]}</td>'
                     f'<td class="n">{_f3(st["accuracy"])}</td><td class="n">{_f3(st["precision"])}</td>'
                     f'<td class="n"><b>{_f3(st["f1"])}</b></td>')
        else:
            cells = '<td class="n nil" colspan="7">not scored</td>'
        rows.append(
            f'<tr><th scope="row">{html.escape(m)}</th>{cells}'
            f'<td class="n">{_f3(nv["f1"] if nv and nv.get("scored") else None)}</td>'
            f'<td class="n">{trend_cell(f1_series(m), bp.NOISE_F1)}</td>'
            f'<td class="n">{_hh((st or {}).get("elapsed_s"))}</td>'
            f'<td class="n">{_tok((st or {}).get("tok_in"))}</td>'
            f'<td class="n">{_tok((st or {}).get("tok_out"))}</td></tr>')
    return ('<div class="scroll"><table><thead><tr><th>model</th><th>TP</th><th>FP</th><th>FN</th>'
            '<th>TN</th><th title="accuracy">acc.</th><th title="precision">prec.</th><th>F1</th><th>naive F1</th>'
            '<th>trend</th><th>time</th><th title="input tokens">i.tok.</th><th title="output tokens">o.tok.</th></tr></thead>'
            f'<tbody>{"".join(rows)}</tbody></table></div>\n')


_BENCH_NOTE = (
    "Each model reads the 17 curated ddd papers twice: with the staged scholar (screen → locate → "
    "transcribe → interpret → validate) and with the naive scholar (one LLM call per paper). "
    "Counts, accuracy, precision and F1 are for the staged scholar, **pooled over popPK, PD and "
    "PGx** (the three domains' TP/FP/FN/TN summed); naive F1 is pooled the same way. Trend: the "
    "staged F1 over the runs, with ▲ up, ▼ down or ▬ the same as the previous run (within "
    "±0.03 it counts as the same). Time and tokens are the staged run's. Table rows differ in load (4 models ran at once, e-INFRA "
    "rate limits included in the time).")


def _bench_mark(html_: str) -> str:
    return f"<!-- bench:start -->\n{html_}<!-- bench:end -->\n"


def _benchmark_trend(history_path=None) -> str:
    """The overview's benchmark section: the table above and a link to the full page."""
    table = benchmark_table(history_path)
    if not table:
        return ""
    from pharmacolib.evaluation import periodic as bp
    hist = bp.load_history(Path(history_path) if history_path else bp.HISTORY)
    runs = bp.runs(hist)
    body = (f'\n### Model benchmark <sub>ddd panel, curated truth · {len(runs)} run'
            f'{"s" if len(runs) != 1 else ""} · latest {html.escape(str(runs[-1]["date"])[:10])}</sub>\n\n'
            f'<p class="pnote">{html.escape(_BENCH_NOTE).replace("**", "")}</p>\n\n{table}\n'
            f'<p class="pnote"><a href="#/ledger/benchmarks">Trends, naive scholar and every run →</a></p>\n')
    return _bench_mark(body)


def benchmark_page(history_path=None) -> str:
    """Body of ledger/benchmarks.md: the table, the naive scholar's own table, the F1 trend of
    every model over the runs with its verdict against the first run (the baseline), and the
    run list. '' when no run is recorded."""
    from pharmacolib.evaluation import periodic as bp
    hist, lat, models = _bench_latest(history_path)
    if not models:
        return ""
    ann = [r for r in bp.annotate(hist) if r["domain"] == "all"]
    runs = bp.runs(hist)
    run_ids = [r["run_id"] for r in runs]

    def counts_row(m, v):
        r = lat.get((m, v))
        if not r or not r.get("scored"):
            return f'<tr><th scope="row">{html.escape(m)}</th><td class="n nil" colspan="10">not scored</td></tr>'
        return (f'<tr><th scope="row">{html.escape(m)}</th><td class="n ok">{r["TP"]}</td>'
                f'<td class="n bad">{r["FP"]}</td><td class="n bad">{r["FN"]}</td><td class="n">{r["TN"]}</td>'
                f'<td class="n">{_f3(r["accuracy"])}</td><td class="n">{_f3(r["precision"])}</td>'
                f'<td class="n"><b>{_f3(r["f1"])}</b></td>'
                f'<td class="n">{_hh(r.get("elapsed_s"))}</td>'
                f'<td class="n">{_tok(r.get("tok_in"))}</td><td class="n">{_tok(r.get("tok_out"))}</td></tr>')
    head = ('<div class="scroll"><table><thead><tr><th>model</th><th>TP</th><th>FP</th><th>FN</th>'
            '<th>TN</th><th title="accuracy">acc.</th><th title="precision">prec.</th><th>F1</th><th>time</th>'
            '<th title="input tokens">i.tok.</th><th title="output tokens">o.tok.</th></tr></thead><tbody>')
    naive = "".join(counts_row(m, "naive") for m in sorted(
        models, key=lambda m: -((lat.get((m, "naive")) or {}).get("f1") or -1)))

    cls = {"regressed": "bad", "failed": "bad", "improved": "ok", "stable": "", "baseline": "mut",
           "truth changed": "mut"}
    trend_rows = []
    for v in bp.VARIANTS[::-1]:                      # staged first
        for m in models:
            ser = [r for r in ann if r["model"] == m and r["variant"] == v]
            if not ser:
                continue
            last = ser[-1]
            by_run = {r["run_id"]: r for r in ser}
            vals = [by_run[i]["f1"] if i in by_run and by_run[i].get("scored") else None for i in run_ids]
            delta = ""
            if last.get("scored") and isinstance(last.get("baseline_f1"), (int, float)) \
                    and last["verdict"] != "baseline":
                delta = f' <span class="nil">({last["f1"] - last["baseline_f1"]:+.3f})</span>'
            cells = "".join(f'<td class="n">{_f3(x)}</td>' for x in vals[-6:])
            trend_rows.append(
                f'<tr><th scope="row">{html.escape(m)}</th><td>{v}</td><td class="n">{_spark(vals[-8:])}</td>'
                f'{cells}<td class="n {cls.get(last["verdict"], "")}">{html.escape(last["verdict"])}{delta}</td></tr>')
    shown = run_ids[-6:]
    trend = ('<div class="scroll"><table><thead><tr><th>model</th><th>scholar</th><th>trend</th>'
             + "".join(f"<th>{html.escape(i[:8])}</th>" for i in shown)
             + '<th>vs baseline</th></tr></thead><tbody>' + "".join(trend_rows) + '</tbody></table></div>')
    run_rows = "".join(
        f'<tr><td>{html.escape(r["run_id"])}</td><td>{html.escape(str(r["date"])[:16].replace("T", " "))}</td>'
        f'<td>{html.escape(", ".join(r["models"]))}</td>'
        f'<td>{html.escape(", ".join(r["failed"])) or "—"}</td>'
        f'<td><code>{html.escape(", ".join(r["git_rev"]))}</code></td>'
        f'<td><code>{html.escape(", ".join(r["truth_hash"]))}</code></td></tr>'
        for r in reversed(runs))
    return (
        f'<p class="pnote">{html.escape(_BENCH_NOTE).replace("**", "")}</p>\n\n'
        f'#### Staged scholar and naive F1, latest run\n\n{benchmark_table(history_path)}\n'
        f'#### Naive one-call scholar, latest run\n\n{head}{naive}</tbody></table></div>\n\n'
        f'#### F1 over the runs <sub>pooled; the first run of a model is its baseline, a change within '
        f'±{bp.NOISE_F1} is noise, a changed curated truth is flagged</sub>\n\n{trend}\n\n'
        f'#### Runs\n\n<div class="scroll"><table><thead><tr><th>run</th><th>started</th><th>models</th>'
        f'<th>failed</th><th>git</th><th>truth</th></tr></thead><tbody>{run_rows}</tbody></table></div>\n'
        f'<p class="pnote">The same results, per domain and with charts, are on the local dashboard\'s '
        f'Benchmarks page; the history is <code>data/benchmarks/history.jsonl</code> in the '
        f'<a href="https://github.com/digital-biosystems/pharmacolibrary-pipeline">code repository</a>.</p>\n')


def write_benchmarks(docs_dir: Path, *, history_path=None) -> list[str]:
    """Write ONLY the benchmark parts of the ledger — ledger/benchmarks.md and the benchmark
    section of ledger/README.md (between its bench markers) — so a finished benchmark reaches the
    site without recollecting the 25-minute KB statistics. Returns the files written."""
    docs_dir = Path(docs_dir)
    body = benchmark_page(history_path)
    written: list[str] = []
    if not body:
        return written
    sub = "ddd panel · every e-INFRA CZ model · staged and naive scholar"
    page = docs_dir / "ledger" / "benchmarks.md"
    page.parent.mkdir(parents=True, exist_ok=True)
    new = _page("Model benchmark", sub, body)
    if not page.is_file() or page.read_text(encoding="utf-8") != new:
        page.write_text(new, encoding="utf-8")
        written.append("ledger/benchmarks.md")
    ov = docs_dir / "ledger" / "README.md"
    if ov.is_file():
        text = ov.read_text(encoding="utf-8")
        sec = _benchmark_trend(history_path)
        legacy = re.compile(r"\n### (?:Model benchmark|Benchmark) <sub>.*?(?=\n<details>\n<summary>Ledger definitions)", re.S)
        if "<!-- bench:start -->" in text:
            upd = re.sub(r"<!-- bench:start -->.*?<!-- bench:end -->\n", lambda _: sec, text, count=1, flags=re.S)
        elif legacy.search(text):                      # a README built before the markers existed
            upd = legacy.sub(lambda _: "\n" + sec, text, count=1)
        else:                                          # none yet: before the notes block
            upd = text.replace("\n<details>\n<summary>Ledger definitions</summary>", sec + "\n<details>\n<summary>Ledger definitions</summary>", 1)
        if upd != text:
            ov.write_text(upd, encoding="utf-8")
            written.append("ledger/README.md")
    return written


def _benchmark(benchmark_root) -> str:
    trend = _benchmark_trend()
    if trend:
        return trend
    reps = read_benchmarks(benchmark_root)
    if not reps:
        return ""
    def pct(x):
        return f"{x:.3f}" if isinstance(x, (int, float)) else '<span class="nil">—</span>'
    rows = []
    for r in reps:
        t, cls = r["total"], {"ok": "ok", "regressed": "bad", "no baseline": "mut"}[r["_verdict"]]
        base = "" if r["_baseline"] is None else f' <span class="nil">({r["_baseline"]:.3f})</span>'
        rows.append(
            f'<tr><th scope="row">{html.escape(r["tag"])}</th><td class="n">{t.get("drugs",0)}</td>'
            f'<td class="n ok">{t.get("TP",0)}</td><td class="n bad">{t.get("FP",0)}</td>'
            f'<td class="n bad">{t.get("FN",0)}</td><td class="n">{t.get("TN",0)}</td>'
            f'<td class="n">{pct(t.get("precision"))}</td><td class="n">{pct(t.get("recall"))}</td>'
            f'<td class="n"><b>{pct(t.get("accuracy"))}</b></td><td class="n">{pct(t.get("f1"))}</td>'
            f'<td class="n">{_hh(r.get("elapsed_s"))}</td>'
            f'<td class="n {cls}">{r["_verdict"]}{base}</td></tr>')
    best = reps[0]
    brows = "".join(
        f'<tr><th scope="row">{html.escape(d.get("drug",""))}</th><td class="n">{d.get("papers",0)}</td>'
        f'<td class="n ok">{d.get("TP",0)}</td><td class="n bad">{d.get("FP",0)}</td>'
        f'<td class="n bad">{d.get("FN",0)}</td><td class="n">{d.get("TN",0)}</td>'
        f'<td class="n">{pct(d.get("precision"))}</td><td class="n">{pct(d.get("recall"))}</td>'
        f'<td class="n"><b>{pct(d.get("accuracy"))}</b></td><td class="n">{pct(d.get("f1"))}</td></tr>'
        for d in best.get("drugs", []))
    return (
        f'\n### Benchmark <sub>every model tag against the same curated truth · {len(reps)} tags</sub>\n\n'
        f'<div class="scroll"><table><thead><tr><th>tag</th><th>drugs</th><th>TP</th><th>FP</th>'
        f'<th>FN</th><th>TN</th><th>prec</th><th>recall</th><th>acc</th><th>F1</th><th>time</th>'
        f'<th>vs baseline</th></tr></thead><tbody>{"".join(rows)}</tbody></table></div>\n'
        f'\n#### {html.escape(best["tag"])} <sub>the leading tag, per drug</sub>\n\n'
        f'<div class="scroll"><table><thead><tr><th>drug</th><th>papers</th><th>TP</th><th>FP</th>'
        f'<th>FN</th><th>TN</th><th>prec</th><th>recall</th><th>acc</th><th>F1</th></tr></thead>'
        f'<tbody>{brows}</tbody></table></div>\n')


_NOTES = """
<details>
<summary>Ledger definitions</summary>

- **Time:** recorded elapsed time for the latest agent run. Amber marks durations >24 h,
  which may include interruption intervals rather than active processing time.
- **Papers / rel:** indexed papers / papers retained by at least one domain's relevance assessment.
- **Full text:** GROBID-derived TEI · publisher JATS XML · PDF-extracted text · abstract only.
- **Access:** retrieval-route classification, not licence status. Open-source routes are
  Europe PMC, Unpaywall, OpenAlex, CORE, and Semantic Scholar; other routes are classified separately.
- **Supplement:** supplementary material with or without NONMEM control-stream markers.
- **Review / models / gap-fill:** secondary-reference papers, derived models, and substituted
  parameter values. PGx gap-fill is not applicable to records without parameter lists.
- **popPK / PD / PGx:** extracted / rejected / other validation outcomes.
- **Tokens in/out:** recorded input/output tokens across all models and stages, including
  cross-check readers and adjudication calls in the reported run. These are run totals, not lifetime usage.
- **Baseline comparison:** change relative to the model's first periodic benchmark run
  (`scripts/eval/benchmark-periodic.sh`); within ±0.03 F1 it is run-to-run noise.
- **Literature: papers · relevant · in a record (unique):** every paper fetched for a drug or
  a toxin, irrelevant ones included, counted once by DOI (else PMID) · papers relevant to at
  least one domain · papers behind a record counted after review. Counted over the whole
  knowledge base (`docs/literature.py`, also in `data/literature.json`).
- **Literature: abstracts · PDFs · full texts (unique):** of those papers, the ones with an
  abstract · a downloaded PDF · text extracted from it; below, the unique PMIDs the PubMed
  searches returned.
- **Ledger drugs' papers: all · relevant · extracted:** over the drugs listed in this ledger
  (panels and run groups), a paper once per drug: indexed papers · papers retained by at least
  one domain's relevance assessment · papers that gave at least one extracted popPK, PD or PGx
  record; below, the extracted papers as a share of all and of relevant papers.
- **Wanted PDFs · expected extracted:** papers whose full text is requested · how many of
  them are expected to give at least one extracted record, assuming the extracted share of
  relevant papers (extracted / relevant).

</details>
"""


# ── sharded ledger pages ─────────────────────────────────────────────────────
# One small page per unit — panel, run group, retrieval queue — under ledger/, with an
# overview page carrying the tiles, the corpus cards and an index of the shards. The old
# single ledger.md was 14 MB of HTML that docsify fetched and parsed whole (it grew from
# 3.46 MB as the run groups accumulated); no route should load more than the shard budget.
# Link forms, which differ for a reason: docsify runs every MARKDOWN-compiled link through
# its router, and a markdown href starting with '#' is treated as a same-page anchor —
# '#/ledger/x' becomes '#/ledger/?id=/ledger/x' (docsify encodes in-page anchors as
# '?id='). So markdown links use root-absolute PATH form ('/ledger/p-dds'), while links
# inside RAW HTML blocks (which bypass the markdown renderer — every ledger table anchor)
# keep the '#/drugs/…' hash form the site always used.

_SHARD_MAX_BYTES = 2_500_000
_PKLG_OPEN = '<div class="pklg">\n\n'
_PKLG_CLOSE = '</div>\n'
_BACK = '<p class="pnote"><a href="#/ledger/">← back to the ledger overview</a></p>'


def _shard_name(label: str) -> str:
    """A URL-safe shard filename (without .md) for a run-group label."""
    return re.sub(r"[^A-Za-z0-9._-]", "_", str(label)).strip("._") or "unnamed"


def _page(title: str, sub: str, body: str) -> str:
    """One shard page: the scoped ledger wrapper, the unit's own heading, and a way back."""
    return (f'{_PKLG_OPEN}### {title} <sub>{html.escape(sub)}</sub>\n\n{_BACK}\n\n'
            f'{body}\n{_PKLG_CLOSE}\n')


def _cell(s: str) -> str:
    """Escape for a markdown-table cell that may itself hold HTML (existing captions)."""
    return html.escape(str(s)).replace("|", "\\|")


def _overview(blob: dict, docs_dir: Path, benchmark_root) -> str:
    """ledger/README.md: the shared headline (tiles, corpus) plus an index of every shard —
    a linked one-line summary per panel and per run group, instead of a 411-collapsed dump."""
    import datetime

    rows = blob["rows"]
    runs = blob.get("runs") or {}
    stamp = datetime.datetime.fromtimestamp(blob["kb_mtime"]).strftime("%Y-%m-%d %H:%M") \
        if blob.get("kb_mtime") else "—"

    pcount = {}
    for r in rows:
        code, val = r.get("panel"), r.get("drug")
        if code and val != "TOTAL":
            pcount.setdefault(code, 0)
            pcount[code] += 1
    panel_rows = []
    for p in [c for c in sorted(pcount) if c in PANELS]:
        _, total = _panel_drugs(p, rows)
        pk = _triad(_i(total, "poppk_extracted"), _i(total, "poppk_rejected"),
                    _i(total, "poppk_other")) if total else '<span class="nil">—</span>'
        pd = _triad(_i(total, "pd_extracted"), _i(total, "pd_rejected"),
                    _i(total, "pd_other")) if total else '<span class="nil">—</span>'
        pgx = _triad(_i(total, "pgx_extracted"), _i(total, "pgx_rejected"),
                     _i(total, "pgx_other")) if total else '<span class="nil">—</span>'
        panel_rows.append(
            f"| [**{p}**](/ledger/p-{p}) | {_cell(PANEL_NOTE.get(p, ''))} | {pcount[p]} "
            f"| {pk} | {pd} | {pgx} |")

    labels = [lb for lb in sorted(pcount) if lb not in PANELS]
    done = sum(1 for lb in labels
               if (runs.get(lb) or {}).get("status") == run_state.FINISHED)
    group_lines = []
    for lb in labels:
        drugs, total = _panel_drugs(lb, rows)
        st = runs.get(lb) or {"status": run_state.NEVER_RUN}
        meta, atc = _group_meta(lb, drugs, total, st)
        status = st.get("status", run_state.NEVER_RUN)
        h = next((m for m in meta if m.endswith("h")), "")
        yielded = next((m for m in meta if "popPK" in m), "") or '<span class="nil">—</span>'
        group_lines.append(
            f'| [{_cell(lb)}](/ledger/{_shard_name(lb)}) '
            f'| <span class="badge b-{status}">{_BADGE_TEXT.get(status, status)}</span> '
            f'| {_cell(atc)} | {_cell(meta[0])} | {_cell(h)} | {yielded} |')

    wanted = blob.get("wanted") or []
    wanted_note = (f"\n<sub>The pooled [full-text requests](/ledger/wanted) list "
                   f"{len(wanted)} paper(s) a reader could still retrieve by hand.</sub>\n"
                   if wanted else "")

    return (f'{_PKLG_OPEN}'
            f'### Extraction ledger <sub>KB artifacts as of {stamp} · one page per panel and run group</sub>\n\n'
            f'{_tiles(rows, docs_dir)}\n{_corpus(rows, docs_dir)}\n'
            f'\n#### curated panels <sub>{len(panel_rows)} panels · a page each; e/r/o = extracted / rejected / other outcomes</sub>\n\n'
            f'| panel | scope | drugs | popPK e/r/o | PD e/r/o | PGx e/r/o |\n|---|---|---|---|---|---|\n'
            + "".join(r + "\n" for r in panel_rows)
            + (f'\n#### run groups <sub>{len(labels)} started · {done} finished · one page each</sub>\n\n'
               f'| run group | run | ATC | drugs | time | popPK · PD · PGx extracted |\n'
               f'|---|---|---|---|---|---|\n' + "".join(r + "\n" for r in group_lines)
               if group_lines else "")
            + wanted_note
            + f'{_benchmark(benchmark_root)}\n{_NOTES}\n{_PKLG_CLOSE}\n')


def ledger_pages(docs_dir: Path, *, link_prefix: str = "drugs", benchmark_root=None,
                 refresh: bool = False) -> dict[str, str]:
    """{site-relative markdown path: page} for the sharded ledger.

    Reads collect() once, then keeps the OLD page shape exactly per unit:

      ledger/README.md    overview: tiles, corpus cards, benchmark, notes, shard index
      ledger/p-<panel>.md one curated panel's drug table
      ledger/<label>.md   one run group, its <details> opened
      ledger/wanted-*.md  the pooled full-text requests, chunked at _WANTED_MAX_ROWS rows

    Called by build_set._write_ledger, which writes the pages and prunes stale shards;
    every page here is checked against _SHARD_MAX_BYTES before it leaves this module.
    A unit larger than the budget is a design problem, not a paging problem to hide:
    raise, so the builder (and the author's next split point) sees it.
    """
    docs_dir = Path(docs_dir)
    blob = collect(docs_dir, refresh=refresh)
    rows = blob["rows"]
    runs = blob.get("runs") or {}
    pages: dict[str, str] = {}
    # each panel / run group: what its drugs' records went through, agent by agent — the
    # index entries' funnels (docs.agent_funnel), keyed like apply_tally's tallies
    from pharmacolib.docs import agent_funnel
    from pharmacolib.docs.nav import read_index_store
    _agents = {k: e["agents"] for k, e in read_index_store(docs_dir).items()
               if isinstance(e.get("agents"), dict)}

    def agents_line(drugs: list[dict]) -> str:
        tot: dict = {}
        for r in drugs:
            d = rx._drug_dir(r.get("drug") or "")
            if d is not None and d.name in _agents:
                agent_funnel.merge(tot, _agents[d.name])
        return agent_funnel.group_line(tot)

    # overview first — it asserts the index of everything that follows
    pages["ledger/README.md"] = _overview(blob, docs_dir, benchmark_root)
    _bench = benchmark_page()
    if _bench:
        pages["ledger/benchmarks.md"] = _page(
            "Model benchmark", "ddd panel · every e-INFRA CZ model · staged and naive scholar", _bench)

    for p in PANELS:
        drugs, total = _panel_drugs(p, rows)
        if not drugs:
            continue
        body = (f'<p class="pnote">{html.escape(PANEL_NOTE.get(p, ""))} · {len(drugs)} drugs'
                f' · e/r/o = extracted / rejected / other outcomes</p>\n\n'
                f'{agents_line(drugs)}\n'
                f'{_table(drugs, total, docs_dir, link_prefix)}\n')
        pages[f"ledger/p-{p}.md"] = _page(f"{p} panel", f"{len(drugs)} drugs", body)

    labels = [lb for lb in sorted({r.get("panel") for r in rows} - set(PANELS) - {None})]
    for lb in labels:
        drugs, total = _panel_drugs(lb, rows)
        if not drugs:
            continue
        st = runs.get(lb) or {"status": run_state.NEVER_RUN}
        sub = "  ·  ".join(_group_meta(lb, drugs, total, st)[0])
        body = (f'{agents_line(drugs)}\n'
                f'<details open>{_group_summary(lb, drugs, total, st)}'
                f'{_table(drugs, total, docs_dir, link_prefix)}</details>\n')
        pages[f"ledger/{_shard_name(lb)}.md"] = _page(lb, sub, body)

    if blob.get("wanted"):
        wanted_ = blob["wanted"]
        _, counts = _wanted_counts(wanted_)
        # the queue held ~25k papers (6.3 MB) — chunk like the curator queue; wanted.md
        # carries the first slice and links the rest, so the route a reader follows from
        # the overview stays the same whether the queue is 50 rows or 50 pages
        chunks = [wanted_[i:i + _WANTED_MAX_ROWS]
                  for i in range(0, len(wanted_), _WANTED_MAX_ROWS)]
        names = (["wanted"] if len(chunks) == 1
                 else ["wanted"] + [f"wanted-{i + 2}" for i in range(len(chunks) - 1)])
        for i, (nm, ch) in enumerate(zip(names, chunks)):
            span = (f" · rows {i * _WANTED_MAX_ROWS + 1}–"
                    f"{i * _WANTED_MAX_ROWS + len(ch)} of {len(wanted_):,}")
            heading = (f'#### Full-text requests <sub>{len(wanted_):,} papers · {counts}'
                       f'{span}</sub>\n\n'
                       f'<details open><summary>Retrieval queue: save PDFs to the drug\'s '
                       f'<code>papers/</code> using the listed filename; rerun '
                       f'extraction</summary>'
                       f'{_wanted_table(ch, docs_dir, link_prefix)}</details>\n')
            if i + 1 < len(names):
                heading += (f'<p class="pnote">Continued on '
                            f'<a href="#/ledger/{names[i + 1]}">{names[i + 1]}</a></p>\n')
            pages[f"ledger/{nm}.md"] = _page("Full-text requests", counts, heading)

    for name, page in pages.items():
        if len(page.encode("utf-8")) > _SHARD_MAX_BYTES:
            raise RuntimeError(
                f"ledger shard {name} is {len(page.encode('utf-8')):,} bytes, over the "
                f"{_SHARD_MAX_BYTES:,} budget — split the unit further or tighten the shard "
                f"key (ledger.py)")
    return pages


LEDGER_STUB = (
    "<!-- AUTOGEN:ledger — the ledger is sharded under ledger/; this stub keeps old links -->\n\n"
    "# Extraction ledger\n\n"
    "The ledger was one 14 MB page; it is now one page per curated panel and run group.\n\n"
    "<p class=\"pnote\"><a href=\"#/ledger/\">Extraction ledger overview →</a></p>\n")


def render_tiles(docs_dir: Path, *, refresh: bool = False,
                 ledger_href: str = "ledger/") -> str:
    """The index's headline, under its title paragraph: the tiles, the corpus cards, and the
    link to the full ledger. (It used to be split — tiles here, a second 'Extraction ledger'
    heading with the tiles again and the corpus cards at the bottom of the page.)"""
    blob = collect(Path(docs_dir), refresh=refresh)
    rows = blob["rows"]
    return (f'<div class="pklg">\n\n{_tiles(rows, docs_dir)}\n{_corpus(rows, docs_dir)}\n\n'
            f'<p class="pnote"><a href="#/{ledger_href.replace(".md", "")}">'
            f'Extraction ledger by panel and run group →</a></p>'
            f'\n\n</div>')


def render_summary(docs_dir: Path, *, link_prefix: str = "drugs", refresh: bool = False,
                   ledger_href: str = "ledger/") -> str:
    """Nothing any more: the index's ledger headline is render_tiles, in the intro. The
    AUTOGEN:ledger markers stay in the index (empty), so an index written by an older build is
    cleared in place rather than keeping a second copy."""
    return ""


# ── per-ATC-class pages ──────────────────────────────────────────────────────

def _reader_cells(e: dict | None) -> str:
    """The class page's leading columns, from the drug's index entry: records
    (popPK/PD/PGx), simulatable records and the best status any record reached."""
    from pharmacolib import status_vocab
    if not e:
        return '<td class="n"><span class="nil">—</span></td>' * 2 + "<td></td>"
    c = e.get("counts") or {}
    best = e.get("best_status")
    badge = (f'<span class="pk-badge {status_vocab.TERMS[best][1]}">'
             f'{html.escape(status_vocab.TERMS[best][0])}</span>' if best in status_vocab.TERMS else "")
    return (f'<td class="n">{c.get("pk", 0)}<span class="sl">/</span>{c.get("pd", 0)}'
            f'<span class="sl">/</span>{c.get("pgx", 0)}</td>'
            f'<td class="n">{int(e.get("simulatable") or 0)}</td><td>{badge}</td>')


# The WHO Collaborating Centre's terms (https://atcddd.fhi.no/copyright_disclaimer/) require a
# reference to the Centre wherever its ATC/DDD material is used, forbid commercial copying and
# changing the material, so the site licence (CC BY 4.0) must not cover it. Every ATC page says so.
WHOCC_ATC_NOTE_HTML = (
    '<p class="pnote">ATC codes and class names: <a href="https://atcddd.fhi.no/" target="_blank" '
    'rel="noopener">WHO Collaborating Centre for Drug Statistics Methodology</a>, Oslo, Norway, '
    'ATC/DDD Index, used under the Centre\'s <a href="https://atcddd.fhi.no/copyright_disclaimer/" '
    'target="_blank" rel="noopener">terms</a>: no copying or distribution for commercial purposes. '
    'Not covered by this site\'s licence.</p>')
WHOCC_ATC_NOTE_MD = (
    "ATC codes and class names: [WHO Collaborating Centre for Drug Statistics Methodology]"
    "(https://atcddd.fhi.no/), Oslo, Norway, ATC/DDD Index, used under the Centre's "
    "[terms](https://atcddd.fhi.no/copyright_disclaimer/): no copying or distribution for "
    "commercial purposes. Not covered by this site's licence.")


def atc_group_page(code: str, label: str, rows: list[dict], docs_dir: Path,
                   link_prefix: str = "drugs", entries: dict | None = None) -> str:
    """A standalone page for one ATC level-3 class: the index's table, this class only.

    Every member of the class is listed, not only the drugs that have a page — a class is
    only useful as a worklist if it shows what is still missing, and a drug with no page
    appears as plain text rather than a broken link (_drug_cell already does that).

    link_prefix is 'drugs', not '../drugs': _drug_cell writes docsify HASH routes
    (href="#/drugs/…"), which are resolved from the site root wherever the page lives —
    '#/../drugs/…' is not walked up by the router and every drug link on the class
    pages 404'd. The '../' form is right only for MARKDOWN links (nav._drug_line),
    which docsify resolves relative to the current route.
    """
    table = _group_table(rows, docs_dir, link_prefix, entries)
    done = _n_done(rows)
    # Breadcrumb for the class page: back to the index. ATC level 3 is the top of the tree
    # the sidebar renders, so there is no meaningful level above it but the index itself.
    crumbs = html.escape(json.dumps(
        [{"label": "Drugs", "href": "README.md"}, {"label": label}],
        separators=(",", ":")), quote=True)
    return (f'<div class="pk-crumbs" data-crumbs="{crumbs}"></div>\n'
            f'<div class="pklg">\n\n'
            f'# {html.escape(label)}\n\n'
            f'<p class="pnote">{len(rows)} drug(s) in this ATC class · {done} with extracted '
            f'records · <a href="#/">back to the index</a></p>\n\n'
            f'{table}'
            f'\n{WHOCC_ATC_NOTE_HTML}\n'
            f'</div>\n')


def _n_done(rows: list[dict]) -> int:
    return sum(1 for r in rows if _i(r, "poppk_extracted") or _i(r, "pd_extracted")
               or _i(r, "pgx_extracted"))


def _group_table(rows: list[dict], docs_dir: Path, link_prefix: str = "drugs",
                 entries: dict | None = None, *, first_col: str = "drug") -> str:
    """The index's table for a set of rows: a reader's columns first — records, simulatable,
    best status — then the pipeline's, with a total row. Shared by the ATC class pages and
    the toxin category pages."""
    by_name = {}
    for e in (entries or {}).values():
        by_name[str(e.get("slug"))] = e
        by_name[str(e.get("name"))] = e

    def row(r, **kw):
        h = _row_html(r, docs_dir, link_prefix, **kw)
        cut = h.index("</th>") + len("</th>")
        e = None if kw.get("total") else (by_name.get(str(r.get("drug")))
                                          or by_name.get(re.sub(r"[^a-z0-9]+", "_", str(r.get("drug")).lower()).strip("_")))
        return h[:cut] + _reader_cells(e) + h[cut:]

    body = "".join(row(r) for r in rows)
    total = _total_row(rows)
    foot = (f'<tfoot>{row(total, total=True)}</tfoot>' if total else "")
    head = _HEAD.replace("<th>drug</th>",
                         f"<th>{first_col}</th><th>records<br>popPK/PD/PGx</th><th>simulatable</th>"
                         "<th>best status</th>", 1)
    return f'<div class="scroll"><table>{head}<tbody>{body}</tbody>{foot}</table></div>\n'


def toxin_category_page(label: str, blurb: str, classes: list[tuple[str, list[dict]]],
                        docs_dir: Path, link_prefix: str = "drugs",
                        entries: dict | None = None) -> str:
    """A standalone page for one toxin category (T3DB's category, by toxin_groups' specificity
    order): one table per chemical class (ClassyFire, from T3DB's taxonomy), the toxins the
    site has a page for. Toxin pages live under drugs/toxin_*, so links use the same
    '#/drugs/…' hash routes as the ATC class pages."""
    rows = [r for _, rs in classes for r in rs]
    crumbs = html.escape(json.dumps(
        [{"label": "Toxins", "href": "README.md"}, {"label": label}],
        separators=(",", ":")), quote=True)
    parts = [f'<div class="pk-crumbs" data-crumbs="{crumbs}"></div>\n'
             f'<div class="pklg">\n\n'
             f'# {html.escape(label)}\n\n'
             + (f'<p>{html.escape(blurb)}</p>\n\n' if blurb else "")
             + f'<p class="pnote">{len(rows)} toxin(s) in this category · {_n_done(rows)} with '
             f'extracted records · grouped by chemical class · '
             f'<a href="#/toxins/README">all toxin categories</a></p>\n\n']
    for cls, rs in classes:
        parts.append(f'## {html.escape(cls)}\n\n'
                     f'<p class="pnote">{len(rs)} toxin(s) · {_n_done(rs)} with extracted '
                     f'records</p>\n\n'
                     + _group_table(rs, docs_dir, link_prefix, entries, first_col="toxin") + "\n")
    parts.append("\n</div>\n")
    return "".join(parts)


def _as_float(v):
    """v as a float, or None when it is not a number. Row values can be an int, a float, a
    numeric string, '', 'None', or a word like 'ollama'. NOT to be confused with _num above,
    which FORMATS a number for display — an earlier version of this shadowed it and every
    formatted count on the page turned into a bare float."""
    if v in (None, "", "None"):
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _total_row(rows: list[dict]) -> dict | None:
    """Sum the numeric columns so a class page carries the same TOTAL line as a panel does."""
    if not rows:
        return None
    total = {"drug": "TOTAL"}
    keys = {k for r in rows for k in r}
    for k in keys:
        vals = [_as_float(r.get(k)) for r in rows]
        vals = [v for v in vals if v is not None]
        if vals:
            total[k] = sum(vals)
    return total


def main(argv: list[str] | None = None) -> int:
    import argparse
    ap = argparse.ArgumentParser(description="Write the benchmark parts of the docs ledger only.")
    ap.add_argument("--benchmarks", metavar="DOCS_DIR", required=True,
                    help="the docs site; writes ledger/benchmarks.md and the benchmark section of ledger/README.md")
    a = ap.parse_args(argv)
    w = write_benchmarks(Path(a.benchmarks))
    print(f"[ledger] benchmarks: {', '.join(w) if w else 'nothing to write (no history, or unchanged)'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
