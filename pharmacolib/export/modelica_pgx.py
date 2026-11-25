#!/usr/bin/env python3
"""
export/modelica_pgx.py — generate the Pharmacolibrary Pharmacogenomics gene records from CPIC.

Writes four Modelica files, all marked generated:

    Pharmacogenomics/Genes.mo        PGx.Gene      — allele -> phenotype, per gene
    Pharmacogenomics/Diplotypes.mo   PGx.Diplotype — a subject's alleles, bound to a gene
    Pharmacogenomics/RiskGenes.mo    PGx.RiskGene  — carriage genes (HLA-B*57:01 and friends)
    Pharmacogenomics/Carriages.mo    PGx.Carriage  — a subject's alleles for a risk gene
    Pharmacogenomics/GradedGenes.mo  PGx.GradedGene — graded deficiency (G6PD's WHO classes)
    Pharmacogenomics/Deficiencies.mo PGx.Deficiency — a subject's alleles for a graded gene

WHICH GENES, AND WHY TWO RECORD TYPES
CPIC's own `lookupmethod` makes the split, so it is not a judgement call here:
    ALLELE_STATUS   -> RiskGene   (HLA-A, HLA-B, IFNL3): carriage, no metaboliser axis
    ACTIVITY_SCORE  -> Gene       (CYP2C9, CYP2D6, DPYD): per-allele activity values published
    PHENOTYPE       -> Gene       (the rest, including CYP2C19) when its phenotype vocabulary
                                  maps onto MetabolizerStatus; otherwise reported as unmapped.
The scope of "published pharmacogene" comes from the ClinPGx guideline snapshot in
knowledgebase/inputs/clinpgx (--clinpgx), which names the genes that actually carry a prescribing
guideline; CPIC supplies the content ClinPGx does not carry (its guidelineGenePhenotypes are
empty and its relatedAlleles are variants, not scored star alleles).

WHY A COMPACTED TABLE, AND HOW IT IS CHECKED
CPIC's authoritative mapping is a diplotype table, but it is far too large to embed: CYP2D6
alone has 16836 diplotypes. So each gene is compacted to per-allele scores plus four
activity-score bands, and then VERIFIED by replaying every diplotype CPIC lists through the
same rule this library's PGx.statusOf uses. The bands are fitted to maximise that agreement,
never hand-picked, and the per-gene agreement is written into the generated file. A gene below
--min-agreement is omitted rather than shipped wrong.

    python -m pharmacolib.export.modelica_pgx --out ~/Pharmacolibrary/Pharmacolibrary
    python -m pharmacolib.export.modelica_pgx --dry-run --report
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import urllib.parse
import urllib.request
from datetime import date
from pathlib import Path

from pharmacolib import paths

CPIC = "https://api.cpicpgx.org/v1"

# CPIC clinical function -> activity score. The four graded levels are the ones that carry a
# defensible numeric reading; anything else (uncertain, unknown, and the disease-specific
# vocabularies such as G6PD's class I-IV) is deliberately NOT given a number.
FUNCTION_SCORE = {
    "no function": 0.0,
    "decreased function": 0.5,
    "normal function": 1.0,
    "increased function": 1.5,
}
UNSCORED = {"uncertain function", "unknown function", None, ""}

# CPIC phenotype vocabulary -> the library's MetabolizerStatus index (1-based, matching the
# enumeration order {Unknown, Poor, Intermediate, Normal, Rapid, Ultra}).
PHENOTYPE_INDEX = {
    "poor metabolizer": 2, "intermediate metabolizer": 3, "normal metabolizer": 4,
    "rapid metabolizer": 5, "ultrarapid metabolizer": 6,
    # transporter/enzyme function vocabularies land on the same ordered scale
    "poor function": 2, "decreased function": 3, "normal function": 4,
    "increased function": 5, "possible decreased function": 3,
    "possible intermediate metabolizer": 3,
}
BAND_GRID = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0]

# A GRADED gene's phenotypes are an ordered severity, not an activity axis and not a carrier
# flag. CPIC allele function -> PGx.DeficiencyLevel index; classes II and III are both simply
# "deficient", class I additionally carries chronic haemolysis.
DEFICIENCY_CLASS = {
    "iv/normal": 2, "iii/deficient": 4, "ii/deficient": 4, "i/deficient with cnsha": 5,
}
DEFICIENCY_RESULT = {
    "indeterminate": 1, "normal": 2, "variable": 3,
    "deficient": 4, "deficient with cnsha": 5,
}


def _deficiency_rule(c1: int, c2: int | None) -> int:
    """The CPIC G6PD rule, mirrored from PGx.deficiencyOf so the two cannot drift apart."""
    if c2 is None:
        return c1                       # hemizygous male: the single allele decides
    if c1 == 1 or c2 == 1:
        return 1
    if c1 == 2 and c2 == 2:
        return 2
    if c1 == 2 or c2 == 2:
        return 3                        # heterozygous: X-inactivation makes activity variable
    if c1 == 5 and c2 == 5:
        return 5                        # CNSHA needs BOTH class I alleles
    return 4


def _get(path: str, **params) -> list:
    url = f"{CPIC}/{path}?" + urllib.parse.urlencode(params)
    with urllib.request.urlopen(url, timeout=120) as r:
        return json.loads(r.read().decode("utf-8"))


def clinpgx_drugs(root: Path) -> dict:
    """{gene symbol: sorted drug names} from the guideline annotations.

    Turns the risk description from "see the CPIC guideline" into the drugs the guideline is
    actually about, which is what a reader of a risk label needs. Per GENE, not per allele: the
    real risk is allele-and-drug specific (HLA-B*57:01 is abacavir, *15:02 carbamazepine,
    *58:01 allopurinol) and the snapshot does not resolve guidelines to individual alleles.
    """
    out: dict[str, set] = {}
    for f in glob.glob(str(root / "guidelineAnnotations" / "*.json")):
        try:
            g = (json.load(open(f, encoding="utf-8")).get("guideline") or {})
        except (OSError, ValueError):
            continue
        drugs = {x.get("name") for x in (g.get("relatedChemicals") or []) if x.get("name")}
        for x in (g.get("relatedGenes") or []):
            if x.get("symbol"):
                out.setdefault(x["symbol"], set()).update(drugs)
    return {k: sorted(v) for k, v in out.items()}


def clinpgx_genes(root: Path) -> set[str]:
    """Gene symbols that carry a published prescribing guideline, from the ClinPGx snapshot."""
    out: set[str] = set()
    for f in glob.glob(str(root / "guidelineAnnotations" / "*.json")):
        try:
            g = (json.load(open(f, encoding="utf-8")).get("guideline") or {})
        except (OSError, ValueError):
            continue
        for x in (g.get("relatedGenes") or []):
            if x.get("symbol"):
                out.add(x["symbol"])
    return out


def _score_alleles(symbol: str, lookup: str) -> tuple[dict, list[str]]:
    """{allele: activity score} for one gene, plus the alleles CPIC leaves unscored."""
    rows = _get("allele", genesymbol=f"eq.{symbol}",
                select="name,clinicalfunctionalstatus,activityvalue")
    scores, skipped = {}, []
    for r in rows:
        name = r.get("name")
        av = r.get("activityvalue")
        if lookup == "ACTIVITY_SCORE" and av not in (None, ""):
            try:
                scores[name] = float(av)      # published value wins over the function bucket
                continue
            except (TypeError, ValueError):
                pass
        fs = (r.get("clinicalfunctionalstatus") or "").strip().lower()
        if fs in FUNCTION_SCORE:
            scores[name] = FUNCTION_SCORE[fs]
        else:
            skipped.append(name)
    return scores, skipped


def _fit_bands(scores: dict, diplotypes: list) -> tuple[tuple, float, int]:
    """Fit the four thresholds to CPIC's own diplotype table. Returns (bands, agreement, n).

    Replays every diplotype through the summed-score rule PGx.statusOf applies and picks the
    thresholds that reproduce the most of CPIC's phenotype calls. Fitting rather than guessing
    is the point: a hand-picked banding put CYP2D6 *1/*41 in the wrong phenotype.
    """
    cases = []
    for d in diplotypes:
        dip, res = d.get("diplotype") or "", (d.get("generesult") or "").strip().lower()
        idx = PHENOTYPE_INDEX.get(res)
        if idx is None or "/" not in dip:
            continue
        a1, a2 = dip.split("/", 1)
        if a1 not in scores or a2 not in scores:
            continue
        cases.append((scores[a1] + scores[a2], idx))
    if not cases:
        return (0.0, 1.0, 2.0, 2.5), 0.0, 0
    best, best_hit = (0.0, 1.0, 2.0, 2.5), -1
    for p in BAND_GRID:
        for i in (b for b in BAND_GRID if b >= p):
            for n in (b for b in BAND_GRID if b >= i):
                for r in (b for b in BAND_GRID if b >= n):
                    hit = 0
                    for total, idx in cases:
                        got = 2 if total <= p else 3 if total <= i else 4 if total <= n \
                            else 5 if total <= r else 6
                        hit += (got == idx)
                    if hit > best_hit:
                        best_hit, best = hit, (p, i, n, r)
    return best, best_hit / len(cases), len(cases)


# An EMPTY array literal must be fill(...), not {}: "{}" is not valid Modelica and the file
# fails to parse. Same guard as engineer_agent._vec — a gene with no cases would otherwise
# emit an unloadable package.
def _mo_str_array(xs) -> str:
    if not xs:
        return 'fill("", 0)'
    return "{" + ", ".join(f'"{x}"' for x in xs) + "}"


def _mo_real_array(xs) -> str:
    if not xs:
        return "fill(0.0, 0)"
    return "{" + ", ".join(f"{x:g}" for x in xs) + "}"


HEADER = ("// GENERATED by pharmacolib.export.modelica_pgx — DO NOT EDIT BY HAND.\n"
          "// Source: CPIC API (api.cpicpgx.org){scope}, generated {when}.\n"
          "// Regenerate with: python -m pharmacolib.export.modelica_pgx\n")


def build(out_root: Path, clinpgx: Path | None, min_agreement: float,
          limit: int | None, dry_run: bool, report: bool) -> int:
    scope = ""
    wanted = None
    drugs_of: dict = {}
    if clinpgx and clinpgx.is_dir():
        wanted = clinpgx_genes(clinpgx)
        drugs_of = clinpgx_drugs(clinpgx)
        scope = f", scoped to the {len(wanted)} gene(s) with a ClinPGx prescribing guideline"

    genes = _get("gene", select="symbol,lookupmethod")
    if wanted:
        genes = [g for g in genes if g["symbol"] in wanted]
    genes.sort(key=lambda g: g["symbol"])
    if limit:
        genes = genes[:limit]

    metab, risk, graded, unmapped = [], [], [], []
    for g in genes:
        sym, lookup = g["symbol"], g.get("lookupmethod")
        if lookup == "ALLELE_STATUS":
            dips = _get("diplotype", genesymbol=f"eq.{sym}", select="diplotype,generesult")
            alleles = sorted({a for d in dips for a in (d.get("diplotype") or "").split("/")
                              if a and a not in ("Other", "")} -
                             {x for x in ("*X:X",)})
            # CPIC keys an allele-status gene as '*57:01 positive' / '*57:01 negative'
            # rather than as a diplotype; the allele is the part before that suffix.
            positive = sorted({a.replace(" positive", "").strip()
                               for d in dips
                               if "positive" in (d.get("generesult") or "").lower()
                               for a in (d.get("diplotype") or "").split("/")
                               if a and "negative" not in a})
            ds = drugs_of.get(sym) or []
            risk.append({"symbol": sym, "riskAllele": positive or alleles,
                         "outcome": ("adverse reaction risk with " + ", ".join(ds[:6]) +
                                     ("" if len(ds) <= 6 else f" and {len(ds) - 6} more"))
                                    if ds else "see the CPIC guideline for this gene"})
            continue
        rows = _get("allele", genesymbol=f"eq.{sym}",
                    select="name,clinicalfunctionalstatus,activityvalue")
        gclass = {r["name"]: DEFICIENCY_CLASS[(r.get("clinicalfunctionalstatus") or "").strip().lower()]
                  for r in rows
                  if (r.get("clinicalfunctionalstatus") or "").strip().lower() in DEFICIENCY_CLASS}
        if gclass and len(gclass) >= 0.5 * len(rows):
            dips = _get("diplotype", genesymbol=f"eq.{sym}", select="diplotype,generesult")
            hit = tot = 0
            for d in dips:
                exp = DEFICIENCY_RESULT.get((d.get("generesult") or "").strip().lower())
                if exp is None:
                    continue
                dip = d.get("diplotype") or ""
                a1, a2 = (dip.split("/", 1) + [None])[:2] if "/" in dip else (dip, None)
                c1 = gclass.get(a1, 1)
                c2 = None if a2 is None else gclass.get(a2, 1)
                tot += 1
                hit += (_deficiency_rule(c1, c2) == exp)
            agree = hit / tot if tot else 0.0
            if agree >= min_agreement:
                graded.append({"symbol": sym, "classes": gclass, "agree": agree, "n": tot,
                               "outcome": ("acute haemolytic anaemia with " +
                                           ", ".join((drugs_of.get(sym) or [])[:6]) +
                                           ("" if len(drugs_of.get(sym) or []) <= 6
                                            else f" and {len(drugs_of.get(sym)) - 6} more"))
                                          if drugs_of.get(sym) else
                                          "see the CPIC guideline for this gene"})
            else:
                unmapped.append((sym, f"graded rule reproduces only {agree:.0%} of {tot}"))
            continue
        scores, skipped = _score_alleles(sym, lookup)
        if not scores:
            unmapped.append((sym, "no allele carries a scoreable function"))
            continue
        dips = _get("diplotype", genesymbol=f"eq.{sym}", select="diplotype,generesult")
        bands, agree, n = _fit_bands(scores, dips)
        if n == 0:
            unmapped.append((sym, "no diplotype maps onto MetabolizerStatus"))
            continue
        if agree < min_agreement:
            unmapped.append((sym, f"only {agree:.0%} of {n} diplotypes reproducible"))
            continue
        metab.append({"symbol": sym, "scores": scores, "bands": bands,
                      "agree": agree, "n": n, "skipped": skipped, "lookup": lookup})

    if report:
        print(f"metaboliser genes: {len(metab)}   risk genes: {len(risk)}   "
              f"graded genes: {len(graded)}   unmapped: {len(unmapped)}")
        for g in graded:
            print(f"  {g['symbol']:12} GRADED         alleles={len(g['classes']):4} "
                  f"agreement={g['agree']:.1%} of {g['n']}")
        for m in metab:
            print(f"  {m['symbol']:12} {m['lookup']:14} alleles={len(m['scores']):4} "
                  f"bands={m['bands']} agreement={m['agree']:.1%} of {m['n']}")
        for s, why in unmapped:
            print(f"  {s:12} SKIPPED — {why}")
    if dry_run:
        return 0

    when = date.today().isoformat()
    head = HEADER.format(scope=scope, when=when)
    _write_genes(out_root, head, metab)
    _write_diplotypes(out_root, head, metab)
    _write_risk(out_root, head, risk)
    _write_carriages(out_root, head, risk)
    _write_graded(out_root, head, graded)
    _write_deficiencies(out_root, head, graded)
    print(f"[pgx] wrote {len(metab)} Gene + {len(risk)} RiskGene + {len(graded)} "
          f"GradedGene record(s) → {out_root}")
    return 0


def _safe(sym: str) -> str:
    """A Modelica-legal class name: HLA-B -> HLA_B."""
    return sym.replace("-", "_").replace(".", "_")


def _write_genes(root: Path, head: str, metab: list) -> None:
    body = [head, "within Pharmacolibrary.Pharmacogenomics;\n",
            'package Genes "allele -> phenotype knowledge, one record per gene"',
            "  extends Modelica.Icons.Package;\n"]
    for m in metab:
        names = sorted(m["scores"])
        p, i, n, r = m["bands"]
        body.append(f'  record {_safe(m["symbol"])}')
        body.append(f'    // CPIC lookupmethod {m["lookup"]}; the fitted bands reproduce '
                    f'{m["agree"]:.1%} of')
        body.append(f'    // the {m["n"]} CPIC diplotypes that map onto MetabolizerStatus.')
        if m["skipped"]:
            body.append(f'    // {len(m["skipped"])} allele(s) left out: CPIC gives them no '
                        f'scoreable function.')
        body.append("    extends PGx.Gene(")
        body.append(f'      symbol        = "{m["symbol"]}",')
        body.append(f"      allele        = {_mo_str_array(names)},")
        body.append(f"      activityScore = {_mo_real_array([m['scores'][x] for x in names])},")
        body.append(f"      poorMax = {p:g}, intermediateMax = {i:g}, "
                    f"normalMax = {n:g}, rapidMax = {r:g});")
        body.append(f'  end {_safe(m["symbol"])};\n')
    body.append("end Genes;")
    (root / "Pharmacogenomics" / "Genes.mo").write_text("\n".join(body) + "\n", encoding="utf-8")


def _write_diplotypes(root: Path, head: str, metab: list) -> None:
    body = [head, "within Pharmacolibrary.Pharmacogenomics;\n",
            'package Diplotypes "a subject\'s alleles, one record per gene — set `allele`"',
            "  extends Modelica.Icons.Package;"]
    for m in metab:
        s = _safe(m["symbol"])
        body.append(f"  record {s} extends PGx.Diplotype("
                    f"redeclare parameter Genes.{s} gene); end {s};")
    body.append("end Diplotypes;")
    (root / "Pharmacogenomics" / "Diplotypes.mo").write_text("\n".join(body) + "\n",
                                                             encoding="utf-8")


def _write_risk(root: Path, head: str, risk: list) -> None:
    body = [head, "within Pharmacolibrary.Pharmacogenomics;\n",
            'package RiskGenes "carriage genes — CPIC assigns these by ALLELE STATUS"',
            "  extends Modelica.Icons.Package;\n"]
    for r in risk:
        body.append(f'  record {_safe(r["symbol"])}')
        body.append("    // Carriage, not activity: see PGx.RiskGene for why this is a Boolean")
        body.append("    // and not a factor on any PK or PD parameter.")
        body.append("    extends PGx.RiskGene(")
        body.append(f'      symbol     = "{r["symbol"]}",')
        body.append(f'      riskAllele = {_mo_str_array(r["riskAllele"])},')
        body.append(f'      outcome    = "{r["outcome"]}");')
        body.append(f'  end {_safe(r["symbol"])};\n')
    body.append("end RiskGenes;")
    (root / "Pharmacogenomics" / "RiskGenes.mo").write_text("\n".join(body) + "\n",
                                                            encoding="utf-8")


def _write_carriages(root: Path, head: str, risk: list) -> None:
    body = [head, "within Pharmacolibrary.Pharmacogenomics;\n",
            'package Carriages "a subject\'s alleles for a risk gene — set `allele`"',
            "  extends Modelica.Icons.Package;"]
    for r in risk:
        s = _safe(r["symbol"])
        body.append(f"  record {s} extends PGx.Carriage("
                    f"redeclare parameter RiskGenes.{s} gene); end {s};")
    body.append("end Carriages;")
    (root / "Pharmacogenomics" / "Carriages.mo").write_text("\n".join(body) + "\n",
                                                            encoding="utf-8")


def _write_graded(root: Path, head: str, graded: list) -> None:
    body = [head, "within Pharmacolibrary.Pharmacogenomics;\n",
            'package GradedGenes "genes whose consequence is a GRADED deficiency"',
            "  extends Modelica.Icons.Package;\n"]
    for g in graded:
        names = sorted(g["classes"])
        body.append(f'  record {_safe(g["symbol"])}')
        body.append(f'    // The combination rule in PGx.deficiencyOf reproduces '
                    f'{g["agree"]:.1%} of the')
        body.append(f'    // {g["n"]} CPIC diplotype calls for this gene.')
        body.append("    extends PGx.GradedGene(")
        body.append(f'      symbol      = "{g["symbol"]}",')
        body.append(f"      allele      = {_mo_str_array(names)},")
        body.append(f"      alleleClass = {{" +
                    ", ".join(str(g['classes'][x]) for x in names) + "},")
        body.append(f'      outcome     = "{g["outcome"]}");')
        body.append(f'  end {_safe(g["symbol"])};\n')
    body.append("end GradedGenes;")
    (root / "Pharmacogenomics" / "GradedGenes.mo").write_text("\n".join(body) + "\n",
                                                              encoding="utf-8")


def _write_deficiencies(root: Path, head: str, graded: list) -> None:
    body = [head, "within Pharmacolibrary.Pharmacogenomics;\n",
            'package Deficiencies "a subject\'s alleles for a graded gene — set `allele`"',
            "  extends Modelica.Icons.Package;"]
    for g in graded:
        s = _safe(g["symbol"])
        body.append(f"  record {s} extends PGx.Deficiency("
                    f"redeclare parameter GradedGenes.{s} gene); end {s};")
    body.append("end Deficiencies;")
    (root / "Pharmacogenomics" / "Deficiencies.mo").write_text("\n".join(body) + "\n",
                                                               encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(paths.modelica_library_dir()),
                    help="the Pharmacolibrary/ package root to write into (default: env "
                         "PHARMACOLIBRARY_DIR, else the folder of PHARMACOLIBRARY_MO's package.mo)")
    ap.add_argument("--clinpgx", default=str(paths.RAW_INPUTS / "clinpgx"),
                    help="ClinPGx snapshot, used to scope the gene set to genes that carry a "
                         "published prescribing guideline ('' for every CPIC gene)")
    ap.add_argument("--min-agreement", type=float, default=0.95,
                    help="omit a gene whose fitted bands reproduce less than this fraction of "
                         "CPIC's own diplotype calls (default 0.95)")
    ap.add_argument("--limit", type=int, help="only the first N genes (for a quick check)")
    ap.add_argument("--dry-run", action="store_true", help="write nothing")
    ap.add_argument("--report", action="store_true", help="print per-gene fit and skips")
    a = ap.parse_args()
    raise SystemExit(build(Path(a.out), Path(a.clinpgx) if a.clinpgx else None,
                           a.min_agreement, a.limit, a.dry_run, a.report))


if __name__ == "__main__":
    main()
