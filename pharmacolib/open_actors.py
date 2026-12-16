"""Drug-to-enzyme and drug-to-target roles from openly licensed sources: the FDA's
drug-interaction tables and ChEMBL.

This is the public build's replacement for DrugBank's curated actor lists, which cannot be
redistributed (publish_profile, LICENSE section 4). It feeds the same tables as before —
adme_actor rows and the "ADME sites" section — through the same gene-to-tissue hand table
(adme_sites.ACTOR_SITES), so only the drug-to-actor edges change source.

  fda_ddi            inputs.fda_ddi      enzyme / transporter, substrate / inhibitor /
                     (public domain)     inducer, matched to a drug by name
  chembl_metabolism  inputs.chembl       metabolising enzyme, matched by the manifest's
                     (CC BY-SA 3.0)      chembl_id; the drug is the enzyme's substrate
  chembl_mechanism   inputs.chembl       the protein the drug acts on, with its gene symbol
                     (CC BY-SA 3.0)      and UniProt accession; human targets only

What it does NOT do: it does not infer a gene from a vague enzyme name. ChEMBL writes
"Cytochrome P450s" or "P450", and the FDA tables name whole families; such a row keeps the
name verbatim and no tissue, exactly as an unmapped DrugBank actor did. The one exception is
GENE_FAMILIES: a family whose members the FDA itself spells out elsewhere in the same tables
("CYP3A" in the clinical index tables 2-1..2-3 is "CYP3A4/5" in the in-vitro tables 1-2, 1-3)
is expanded to those members, and the source keeps the wording of the cell it came from. A
cell that names several proteins ("SLCO1B1, SLCO1B3", "CYP3A4/5") becomes one row per gene,
so each reaches its own tissue and can meet the same gene of another drug. The FDA tables' in-vitro probe rows are kept and marked
"in vitro"; the clinical index tables are marked "clinical" and weigh more.

Coverage is much smaller than DrugBank's: the FDA page names ~98 compounds and ChEMBL's
metabolism table ~151 drugs, against DrugBank's 8,880. The mechanism endpoint reaches ~3,400
KB drugs, but a pharmacological target is not an ADME site and usually maps to no tissue.

    python -m pharmacolib.open_actors --drug clopidogrel
    python -m pharmacolib.open_actors --stats
"""
from __future__ import annotations

import argparse
import re
from functools import lru_cache

from pharmacolib import paths
from pharmacolib.inputs import chembl as _chembl
from pharmacolib.inputs import fda_ddi as _fda
from pharmacolib.inputs import openfda_labels as _labels

EVIDENCE = ("fda_ddi", "chembl_metabolism", "chembl_mechanism")

# A source's own name for an actor -> the gene symbol the hand table uses. Only exact,
# unambiguous aliases belong here; a family name without a member goes in GENE_FAMILIES.
GENE_ALIASES = {
    "P-GP": "ABCB1", "P-GLYCOPROTEIN": "ABCB1", "MDR1": "ABCB1",
    "BCRP": "ABCG2", "BSEP": "ABCB11",
    "OATP1B1": "SLCO1B1", "OATP1B3": "SLCO1B3", "OATP2B1": "SLCO2B1",
    "OAT1": "SLC22A6", "OAT3": "SLC22A8", "OCT1": "SLC22A1", "OCT2": "SLC22A2",
    "MATE1": "SLC47A1", "MATE2-K": "SLC47A2", "MATE2K": "SLC47A2", "MATE-2K": "SLC47A2",
    "PEPT1": "SLC15A1", "PEPT2": "SLC15A2", "NTCP": "SLC10A1",
    "ENT1": "SLC29A1", "ENT2": "SLC29A2",
    "MRP1": "ABCC1", "MRP2": "ABCC2", "MRP3": "ABCC3", "MRP4": "ABCC4", "MRP5": "ABCC5",
    "OATP1A2": "SLCO1A2", "OATP1B2": "SLCO1B7", "OAT2": "SLC22A7", "OAT4": "SLC22A11",
    "OCT3": "SLC22A3", "OCTN1": "SLC22A4", "OCTN2": "SLC22A5", "URAT1": "SLC22A12",
}
# A family name -> the members the source itself names elsewhere. The FDA writes "CYP3A" in
# the clinical index tables (2-1 substrates, 2-2 inhibitors, 2-3 inducers) and "CYP3A4/5" in
# the in-vitro tables (1-2, 1-3) for the same enzymes, so a "CYP3A" row that stayed verbatim
# never met a "CYP3A4/5" row: midazolam (a CYP3A substrate) and itraconazole (a CYP3A4/5
# inhibitor) shared no actor. Only families this narrow belong here. "P450" and
# "Cytochrome P450s" name no member and stay verbatim.
GENE_FAMILIES = {"CYP3A": ("CYP3A4", "CYP3A5")}
# ChEMBL action_type -> the role vocabulary of adme_sites._ROLE
_ACTION_ROLE = {"INHIBITOR": "inhibitor", "ANTAGONIST": "target", "AGONIST": "target",
                "PARTIAL AGONIST": "target", "INVERSE AGONIST": "target", "BLOCKER": "blocker",
                "MODULATOR": "modulator", "POSITIVE ALLOSTERIC MODULATOR": "modulator",
                "NEGATIVE ALLOSTERIC MODULATOR": "modulator", "OPENER": "modulator",
                "ACTIVATOR": "activator", "BINDING AGENT": "binder", "SUBSTRATE": "substrate",
                "RELEASING AGENT": "modulator", "SEQUESTERING AGENT": "binder",
                "DISRUPTING AGENT": "other", "CROSS-LINKING AGENT": "other",
                "STABILISER": "other", "CHELATING AGENT": "binder",
                "HYDROLYTIC ENZYME": "other", "OXIDATIVE ENZYME": "other",
                "PROTEOLYTIC ENZYME": "other", "REDUCING AGENT": "other"}
_HUMAN = ("homo sapiens", "human", "humans")
# a gene symbol: letters, digits, '-'; anything with a space or a slash is a family or a list
_GENE_RE = re.compile(r"^[A-Z][A-Z0-9]*(-[A-Z0-9]+)?$")


def gene_symbol(name: str) -> str | None:
    """*name* as a gene symbol, or None when it names a family rather than one protein."""
    n = " ".join(str(name or "").split()).upper().strip(" .")
    if not n:
        return None
    if n in GENE_ALIASES:
        return GENE_ALIASES[n]
    return n if _GENE_RE.match(n) else None


# the tail of a slash list, written without its stem: 'CYP3A4/5' is CYP3A4 and CYP3A5,
# 'SLC47A1/2' is SLC47A1 and SLC47A2, 'CYP3A4/3A5' is CYP3A4 and CYP3A5
_STEM_RE = re.compile(r"^(?P<stem>[A-Z]+[0-9]*[A-Z]*)(?P<num>[0-9]+)$")
_PREFIX_RE = re.compile(r"^(?P<prefix>[A-Z]+)")
_TAIL_RE = re.compile(r"^[0-9][A-Z0-9]*$")


def split_enzymes(name: str) -> list[str]:
    """The proteins a source names in one field: 'CYP3A4/CYP3A5', 'CYP2C9, CYP2C19',
    'SLCO1B1, SLCO1B3'. A part that is only a number continues the part before it, as the
    FDA's 'CYP3A4/5' does."""
    parts = [p for p in (x.strip() for x in re.split(r"[/,;+&]| and ", str(name or ""))) if p]
    out: list[str] = []
    for part in parts:
        if out and _TAIL_RE.match(part.upper()):
            prev = out[-1].upper()
            if part.isdigit():                      # '5' after 'CYP3A4' -> CYP3A5
                m = _STEM_RE.match(prev)
                if m:
                    out.append(m.group("stem") + part)
                    continue
            else:                                   # '3A5' after 'CYP3A4' -> CYP3A5
                m = _PREFIX_RE.match(prev)
                if m:
                    out.append(m.group("prefix") + part.upper())
                    continue
        out.append(part)
    return out


def genes_of(name: str) -> list[str]:
    """Every gene symbol a source's actor cell names, in order and without repeats: each part
    of a list, each alias resolved, each GENE_FAMILIES family expanded to its members. A part
    that resolves to nothing is kept verbatim, so an unmapped actor is still a row."""
    out: list[str] = []
    for part in split_enzymes(name) or [str(name or "").strip()]:
        if not part:
            continue
        sym = gene_symbol(part)
        for g in GENE_FAMILIES.get(sym or part.upper(), (sym or part,)):
            if g not in out:
                out.append(g)
    return out


# ── the KB's own keys ──────────────────────────────────────────────────────────────────────

def kb_index() -> tuple[dict, dict]:
    """({lower-cased name: slug}, {chembl_id: slug}) over the KB's manifests. The generic name
    wins over a synonym, and the first drug wins an ambiguous synonym (adme_sqlite does the
    same)."""
    names: dict = {}
    chembl: dict = {}
    dirs = sorted({d for d in paths.iter_drug_dirs() if d is not None}, key=lambda p: p.name)
    mans = {}
    for d in dirs:
        m = paths.load_manifest(d) or {}
        mans[d] = m
        slug = d.name[len("drug_"):] if d.name.startswith("drug_") else d.name
        if m.get("generic_name"):
            names.setdefault(str(m["generic_name"]).strip().lower(), slug)
        if m.get("chembl_id"):
            chembl.setdefault(str(m["chembl_id"]).strip(), slug)
    for d in dirs:
        slug = d.name[len("drug_"):] if d.name.startswith("drug_") else d.name
        for syn in mans[d].get("synonyms") or []:
            names.setdefault(str(syn).strip().lower(), slug)
    return names, chembl


# ── the rows ───────────────────────────────────────────────────────────────────────────────

def _fda_rows(payload: dict, names: dict) -> list[tuple]:
    url = payload.get("url") or _fda.FDA_URL
    out = []
    for r in payload.get("rows") or ():
        slug = names.get(str(r.get("drug") or "").strip().lower())
        if not slug:
            continue
        cell = str(r.get("gene") or r.get("actor") or "")
        genes = genes_of(cell) or [cell]
        src = f"FDA table {r.get('table')}"
        if r.get("strength"):
            src += f", {r['strength']}"
        if r.get("setting"):
            src += f" ({r['setting']})"
        # the cell's own wording, when it is not the gene symbol written here
        if cell and cell not in genes:
            src += f" [{cell}]"
        for gene in genes:
            out.append((slug, gene, None, r.get("kind"), r.get("role"), "fda_ddi", src, url))
    return out


def _label_rows(payload: dict, names: dict) -> list[tuple]:
    """The rows read from the FDA's own product labels. The evidence separates what a pattern
    took from a sentence that states the role outright ('openfda_label') from what a model
    read, including what it inferred from an interaction result ('openfda_label_llm'), so a
    model run can be dropped later without touching the rest."""
    url = payload.get("url") or _labels.API
    model = ((payload.get("llm") or {}).get("model") or "").strip()
    out = []
    for r in payload.get("rows") or ():
        slug = names.get(str(r.get("drug") or "").strip().lower())
        gene = str(r.get("gene") or "").strip()
        if not slug or not gene:
            continue
        by_model = r.get("pattern") == "llm"
        src = "FDA label"
        if r.get("strength"):
            src += f", {r['strength']}"
        if r.get("setting"):
            src += f" ({r['setting']})"
        if by_model:
            src += f" read by {model}" if model else " read by a model"
            if r.get("basis") == "inferred":
                src += ", inferred from an interaction study"
        for g in genes_of(gene) or [gene]:
            out.append((slug, g, None, r.get("kind"), r.get("role"),
                        "openfda_label_llm" if by_model else "openfda_label", src, url))
    return out


def _chembl_metabolism_rows(payload: dict, targets: dict, chembl: dict) -> list[tuple]:
    rel = payload.get("chembl_db_version") or "ChEMBL"
    out = []
    for r in payload.get("rows") or ():
        if not r.get("enzyme_name"):
            continue
        if str(r.get("organism") or "").lower() not in _HUMAN + ("",):
            continue
        slug = chembl.get(str(r.get("drug_chembl_id") or "").strip())
        if not slug:
            continue
        t = targets.get(str(r.get("target_chembl_id") or ""), {})
        for gene in genes_of(r["enzyme_name"]):
            out.append((slug, gene, t.get("uniprot"), "enzyme", "substrate", "chembl_metabolism",
                        f"{rel} metabolism",
                        f"https://www.ebi.ac.uk/chembl/compound_report_card/{r['drug_chembl_id']}/"))
    return out


def _chembl_mechanism_rows(payload: dict, targets: dict, chembl: dict) -> list[tuple]:
    rel = payload.get("chembl_db_version") or "ChEMBL"
    out = []
    for r in payload.get("rows") or ():
        mol = str(r.get("parent_molecule_chembl_id") or r.get("molecule_chembl_id") or "").strip()
        slug = chembl.get(mol)
        tid = str(r.get("target_chembl_id") or "")
        t = targets.get(tid) or {}
        if not slug or not t:
            continue
        if str(t.get("organism") or "").lower() not in _HUMAN:
            continue                                   # a viral or bacterial target is not a site
        role = _ACTION_ROLE.get(str(r.get("action_type") or "").upper(), "target")
        for gene in t.get("genes") or ([t["gene"]] if t.get("gene") else []):
            g = gene_symbol(gene)
            if not g:
                continue
            out.append((slug, g, t.get("uniprot"), "target", role, "chembl_mechanism",
                        f"{rel} mechanism: {r.get('mechanism_of_action') or t.get('pref_name') or ''}".strip(),
                        f"https://www.ebi.ac.uk/chembl/target_report_card/{tid}/"))
    return out


@lru_cache(maxsize=1)
def by_slug() -> dict:
    """{slug: [(gene, uniprot, kind, role, evidence, source, url)]} from every snapshot that
    is present, deduplicated and sorted. Missing snapshots are simply absent: a build without
    them keeps working, with fewer rows."""
    names, chembl = kb_index()
    targets = (_chembl.latest("target_genes").get("targets") or {})
    rows: list[tuple] = []
    rows += _fda_rows(_fda.latest(), names)
    rows += _label_rows(_labels.latest(), names)
    rows += _chembl_metabolism_rows(_chembl.latest("metabolism"), targets, chembl)
    rows += _chembl_mechanism_rows(_chembl.latest("mechanism"), targets, chembl)
    out: dict = {}
    for slug, gene, uniprot, kind, role, evidence, source, url in rows:
        out.setdefault(slug, set()).add((gene, uniprot, kind, role, evidence, source, url))
    return {k: sorted(v, key=lambda r: tuple("" if x is None else str(x) for x in r))
            for k, v in out.items()}


def published() -> dict:
    """by_slug() for a build that may show it. These sources replace DrugBank's actors in the
    PUBLIC build only; the local build keeps DrugBank's own lists and is left unchanged
    (publish_profile)."""
    from pharmacolib import publish_profile as pp
    return {} if pp.drugbank_allowed() else by_slug()


def drug_rows(slug: str) -> list[dict]:
    """The open actor rows of one drug, shaped like adme_sites.drug_sites() rows."""
    from pharmacolib import adme_sites as adme
    out = []
    for gene, uniprot, kind, role, evidence, source, url in published().get(slug, ()):
        site = adme.ACTOR_SITES.get(gene)
        for tissue, uberon in (site["tissues"] if site else [(None, None)]):
            out.append({"drug": slug, "process": adme.actor_process(gene, kind, role, tissue),
                        "tissue": tissue, "uberon": uberon, "cell": (site or {}).get("cell"),
                        "actor": gene, "actor_kind": kind, "uniprot": uniprot, "role": role,
                        "evidence": evidence, "source": source, "url": url})
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--drug", help="one KB slug, e.g. clopidogrel")
    ap.add_argument("--stats", action="store_true", help="rows and drugs per source")
    a = ap.parse_args(argv)
    data = by_slug()
    if a.stats or not a.drug:
        from collections import Counter
        rows = Counter(r[4] for v in data.values() for r in v)
        drugs = {e: len({k for k, v in data.items() if any(r[4] == e for r in v)}) for e in EVIDENCE}
        print(f"[open_actors] drugs with any row: {len(data)}")
        for e in EVIDENCE:
            print(f"[open_actors] {e}: {rows.get(e, 0)} rows, {drugs[e]} drugs")
    if a.drug:
        for r in data.get(a.drug, []):
            print(r)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
