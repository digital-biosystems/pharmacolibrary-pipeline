#!/usr/bin/env python3
"""
export/pharmacolibrary_substances.py — Pharmacolibrary.Drugs.Substances: one package of
constants per drug (identity, molar mass, metabolites), named after the drug, no ATC code.

Replaces the removed Drugs.Common.DrugData. A drug sits in the ATC tree once per ATC code; its
data lives here once, and every model of it reads the same constants:

    extends Pharmacolibrary.Pharmacokinetic.Models.PK_3M_3C(
      MW = Substances.Clopidogrel.M,
      MW_m1 = Substances.Clopidogrel.ClopidogrelH4.M, …)

WHY PACKAGES OF CONSTANTS, NOT RECORD CONSTANTS. A stored file may hold only a class definition,
never a bare `constant` — so one-file-per-drug cannot be one record constant per file — and the
Modelica spec restricts a lookup into a non-package class (a record class) to encapsulated
elements, so `Clopidogrel.M` on a record class is non-portable (OpenModelica allows it, stricter
tools need not). A package extending Interfaces.PartialSubstance with modified constants works
in both layouts, in every tool, and names metabolites (Clopidogrel.ClopidogrelH4.M) instead of
indexing them — the same pattern as Modelica.Media.

Data (facts and identifiers only; no DrugBank text): names, ATC codes and identifiers from the KB
manifest; molar mass from the local PubChem index by CID (else the manifest's molecular weight);
logP from the old Drugs.Common.DrugData (PubChem); metabolites and their molar masses from the
extracted records (pk.molar_mass: the paper, else PubChem); the drug summary from
pharmacolib.drug_about (Wikidata-cited, or flagged unverified).

    python -m pharmacolib.export.pharmacolibrary_substances --lib ~/Pharmacolibrary --layout files
    python -m pharmacolib.export.pharmacolibrary_substances --lib /tmp/lib --layout single
"""
from __future__ import annotations

import argparse
import html
import re
import shutil
import sqlite3
import subprocess
from pathlib import Path

import yaml

from pharmacolib import drug_about, paths

PUBCHEM_DB = paths.RAW_INPUTS / "pubchem" / "pubchem.sqlite"
OLD_DRUGDATA_REV = "a07e1b8e5"          # last Pharmacolibrary commit with Drugs.Common
OLD_DRUGDATA = "Pharmacolibrary/Drugs/Common/DrugData.mo"


def _load(f: Path) -> dict:
    try:
        return (yaml.safe_load(f.read_text(encoding="utf-8")) or {}) if f.is_file() else {}
    except (OSError, yaml.YAMLError):
        return {}


def ident(name: str) -> str:
    """'acetylsalicylic acid' → 'AcetylsalicylicAcid'; a leading number moves to the end
    ('5-aminolevulinic acid' → 'AminolevulinicAcid5'); at most 60 characters."""
    toks = [t for t in re.split(r"[^A-Za-z0-9]+", str(name or "")) if t]
    lead = []
    while toks and toks[0][0].isdigit():
        lead.append(toks.pop(0))
    s = "".join(t[:1].upper() + t[1:] for t in toks + lead)
    if s[:1].isdigit():
        # a name that is one token starting with a digit ('3MGA', '183C91', '5FDHU') has
        # nothing to move the number behind: 'package 3MGA' does not parse
        s = "D_" + s
    return (s or "Substance")[:60]


def _str(s) -> str:
    return '"' + str(s or "").replace("\\", "\\\\").replace('"', '\\"') + '"'


def _num(x) -> str:
    return f"{float(x):.6g}"


# ── data ──────────────────────────────────────────────────────────────────────────────────

def _pubchem_mass() -> dict[int, tuple[float, str]]:
    if not PUBCHEM_DB.is_file():
        return {}
    c = sqlite3.connect(PUBCHEM_DB)
    return {int(cid): (float(mw), formula or "") for cid, formula, mw in
            c.execute("SELECT cid, formula, mw FROM mass WHERE mw IS NOT NULL")}


def _pubchem_cid_by_name(names: list[str]) -> str:
    """The PubChem CID the local index ranks first for any of these names, or ''."""
    if not PUBCHEM_DB.is_file():
        return ""
    c = sqlite3.connect(PUBCHEM_DB)
    for n in names:
        r = c.execute("SELECT cid FROM syn WHERE name = ? ORDER BY rank LIMIT 1",
                      (str(n).strip().lower(),)).fetchone()
        if r:
            return str(r[0])
    return ""


def _own_codes(codes: list[str], name: str) -> list[str]:
    """The drug's OWN ATC codes: a code whose WHO name is a combination ('codeine and
    paracetamol', 'paracetamol, combinations excl. psycholeptics') belongs to the product."""
    an = drug_about.atc_names()
    own = [c for c in codes
           if not re.search(r"\band\b|combination", an.get(c, ""), re.I)]
    return own or codes


def _old_drugdata(lib_root: Path) -> dict[str, dict]:
    """{ATC code: {name, logP, molarW, ref}} from the last Drugs.Common.DrugData — values of
    mixed origin (mostly DrugBank), used here only as NOT VERIFIED and only where the
    knowledgebase has nothing better. 0 and nan mean unknown (water solubility was always 0)."""
    try:
        t = subprocess.run(["git", "-C", str(lib_root), "show", f"{OLD_DRUGDATA_REV}:{OLD_DRUGDATA}"],
                           capture_output=True, text=True, check=True).stdout
    except (subprocess.CalledProcessError, OSError):
        return {}
    out = {}
    for m in re.finditer(r"constant DataRecord (\w+)\((.*?)\);", t, flags=re.S):
        body = m.group(2)
        g = lambda k: (re.search(rf"\b{k}\s*=\s*([-0-9.eE+]+|nan)", body) or [None, None])[1]
        lp, mw = g("logP"), g("molarW")
        nm = (re.search(r'\bname\s*=\s*"([^"]*)"', body) or [None, ""])[1]
        num = lambda v: float(v) if v not in (None, "nan") and float(v) != 0 else None
        ref = (re.search(r'\bref\s*=\s*"([^"]*)"', body) or [None, ""])[1]
        out[m.group(1)] = {"logP": num(lp), "molarW": num(mw), "name": nm.strip().lower(),
                           "ref": ref}
    return out


def _metabolites(d: Path, parent_names: set[str]) -> list[dict]:
    """Metabolites the drug's extracted models carry, with their molar masses."""
    out: dict[str, dict] = {}
    recs = _load(d / "papers" / "_interpretv2.yaml")
    for rec in recs.values():
        if not isinstance(rec, dict):
            continue
        mm = rec.get("molar_masses") or {}
        for m in rec.get("metabolites") or []:
            n = str((m or {}).get("name") or "").strip()
            if not n or n.lower() in parent_names:
                continue
            e = mm.get(n) or {}
            key = str(e.get("pubchem_cid") or n.lower())
            cur = out.get(key)
            if cur is None or (not cur.get("M") and e.get("g_per_mol")):
                out[key] = {"name": n, "M": (e.get("g_per_mol") or 0) / 1000.0,
                            "pubchemCid": str(e.get("pubchem_cid") or ""),
                            "formula": e.get("formula") or "", "source": e.get("source") or ""}
    # One molecule under two names across papers ('clopidogrel H4' from a paper's text,
    # 'H4' with a PubChem CID): a metabolite without a CID merges into one WITH a CID when
    # their molar masses agree within 0.02 g/mol — the descriptive name kept, the CID added.
    # Two CID-bearing entries are distinct compounds (isomers share a mass), never merged.
    # the same name twice (oxypurinol under two PubChem CIDs, tautomers): one entry, the
    # first that has a molar mass
    by_name: dict[str, dict] = {}
    for x in out.values():
        k = x["name"].strip().lower()
        if k not in by_name or (not by_name[k]["M"] and x["M"]):
            by_name[k] = x
    items = list(by_name.values())
    with_cid = [x for x in items if x["pubchemCid"] and x["M"]]
    keep = []
    for x in items:
        if not x["pubchemCid"] and x["M"]:
            hit = [y for y in with_cid if abs(y["M"] - x["M"]) * 1000 < 0.02]
            if len(hit) == 1:
                y = hit[0]
                if len(x["name"]) > len(y["name"]) and not re.fullmatch(r"[A-Z]{1,4}\d+\w*", x["name"]):
                    y["alias"] = y["name"]
                    y["name"] = x["name"]
                else:
                    y["alias"] = x["name"]
                continue
        keep.append(x)
    return sorted(keep, key=lambda x: x["name"].lower())


def metabolite_idents(d: Path, parent_ident: str) -> dict[str, str]:
    """{metabolite name or alias (lower case) → its nested package name} for one drug, as
    write() names them — so a model's MW_m1 can point at Substances.<Drug>.<Metabolite>.M."""
    m = _load(d / "manifest.yaml")
    name = str(m.get("generic_name") or "").strip()
    mets = _metabolites(d, {name.lower()} | {str(s).lower() for s in m.get("synonyms") or []})
    used, out = {parent_ident}, {}
    for x in mets:
        i = ident(x["name"])
        while i in used:
            i += "_"
        used.add(i)
        out[x["name"].lower()] = i
        if x.get("alias"):
            out[x["alias"].lower()] = i
    return out


def library_index(lib_root: Path) -> dict[str, str]:
    """{DrugBank id or name (lower case) → Substances package name} of a generated library."""
    out = {}
    for f in (lib_root / "Pharmacolibrary" / "Drugs" / "Substances").glob("*.mo"):
        if f.name == "package.mo":
            continue
        head = f.read_text(encoding="utf-8")[:1500]
        db = re.search(r'drugbankId = "([^"]+)"', head)
        nm = re.search(r'\bname = "([^"]+)"', head)
        if db:
            out[db.group(1)] = f.stem
        if nm:
            out.setdefault(nm.group(1).lower(), f.stem)
    return out


def substances(lib_root: Path) -> list[dict]:
    pc = _pubchem_mass()
    old = _old_drugdata(lib_root)
    out, seen = [], {}
    for d in sorted(paths.iter_drug_dirs()):
        if "drugs_non_atc" in str(d):
            continue
        m = _load(d / "manifest.yaml")
        name = str(m.get("generic_name") or "").strip()
        if not name or "combination" in name.lower():
            continue
        if not (m.get("pubchem_compound_id") or m.get("drugbank_id")):
            continue
        cid = str(m.get("pubchem_compound_id") or "") or _pubchem_cid_by_name(
            [name] + [str(x) for x in (m.get("synonyms") or [])[:5]])
        mass = pc.get(int(cid)) if cid.isdigit() else None
        atc = _own_codes([str(c) for c in (m.get("atc_codes") or [])], name)
        # the old record OF THIS DRUG (its name) only — a combination code's values are the
        # product's (paracetamol's logP came from 'dihydrocodeine and paracetamol')
        oldv = next((old[c] for c in atc if c in old and old[c].get("name") == name.lower()), {})
        notes = []
        biotech = str(m.get("molecule_type") or "").lower() == "biotech"
        if biotech:
            # a protein / antibody: PubChem's small-molecule entry for its name is a fragment
            # (alirocumab 218 g/mol for a 146 kDa antibody) — the old macromolecular value, if
            # any, is kept as not verified; never a small-molecule mass
            mass = None
            cid = str(m.get("pubchem_compound_id") or "")
        if biotech and oldv.get("molarW"):
            M, msrc = oldv["molarW"], UNV
        elif biotech:
            M, msrc = 0, ""
        elif mass:
            M, msrc = mass[0] / 1000.0, f"PubChem CID {cid}"
        elif str(m.get("molecular_weight") or "").replace(".", "", 1).isdigit():  # noqa: SIM114
            M, msrc = float(m["molecular_weight"]) / 1000.0, "knowledgebase (DrugBank calculated)"
        elif oldv.get("molarW"):
            M, msrc = oldv["molarW"], UNV
        else:
            M, msrc = 0, ""
        if M and oldv.get("molarW") and msrc != UNV and abs(oldv["molarW"] - M) / M > 0.01:
            notes.append(f"Drugs.Common 25.09 gave {oldv['molarW'] * 1000:.6g} g/mol "
                         f"({100 * (oldv['molarW'] - M) / M:+.1f} %); replaced by the value above")
        wd = _load(d / "sources" / drug_about.WIKIDATA_FILE)
        idn = ident(name)
        if idn in seen:
            idn = f"{idn}_{m.get('drugbank_id') or len(seen)}"
        seen[idn] = 1
        mets = _metabolites(d, {name.lower()} | {str(s).lower() for s in m.get("synonyms") or []})
        used = {idn}
        for x in mets:
            i = ident(x["name"])
            while i in used:
                i += "_"
            used.add(i)
            x["ident"] = i
        out.append({
            "ident": idn, "dir": d, "name": name, "atcCodes": atc,
            "drugbankId": str(m.get("drugbank_id") or ""), "pubchemCid": cid,
            "chebiId": str(m.get("chebi_id") or ""), "wikidataId": str(wd.get("qid") or ""),
            "formula": (mass[1] if mass else "") or str(m.get("molecular_formula") or ""),
            "M": M, "M_source": msrc, "logP": oldv.get("logP"),
            "logP_source": UNV if oldv.get("logP") is not None else "", "notes": notes,
            "metabolites": mets, "verified": True,
        })
    out += old_only(old, out, seen)
    return out


UNV = "Drugs.Common 25.09, not verified"


def old_only(old: dict, have: list[dict], seen: dict) -> list[dict]:
    """Single substances Drugs.Common had and the knowledgebase has no entry for (by ATC code
    or name): kept, every value flagged not verified. A combination product is skipped."""
    names = {s["name"].lower() for s in have}
    codes = {c for s in have for c in s["atcCodes"]}
    by_name: dict[str, dict] = {}
    for code, r in sorted(old.items()):
        n = r.get("name") or ""
        if (not n or code in codes or n in names
                or re.search(r"\band\b|,|combination|various|other|preparation", n)
                or not re.fullmatch(r"[A-Z]\d\d[A-Z]{2}\d\d", code)):
            continue
        e = by_name.setdefault(n, {"codes": [], "molarW": None, "logP": None, "ref": ""})
        e["codes"].append(code)
        e["molarW"] = e["molarW"] or r.get("molarW")
        e["logP"] = e["logP"] if e["logP"] is not None else r.get("logP")
        e["ref"] = e["ref"] or r.get("ref") or ""
    out = []
    for n, e in sorted(by_name.items()):
        idn = ident(n)
        if idn in seen:
            idn = f"{idn}_{e['codes'][0]}"
        seen[idn] = 1
        db = (re.search(r"(DB\d{5})", e["ref"]) or [None, ""])[1]
        out.append({"ident": idn, "dir": None, "name": n, "atcCodes": e["codes"],
                    "drugbankId": db, "pubchemCid": "", "chebiId": "", "wikidataId": "",
                    "formula": "", "M": e["molarW"] or 0, "M_source": UNV if e["molarW"] else "",
                    "logP": e["logP"], "logP_source": UNV if e["logP"] is not None else "",
                    "notes": ["no knowledgebase entry for this drug: every value is from "
                              "Drugs.Common 25.09 and not verified"],
                    "metabolites": [], "verified": False})
    return out


# ── Modelica text ─────────────────────────────────────────────────────────────────────────

def _doc(s: dict) -> str:
    esc = lambda x: html.escape(str(x), quote=False).replace('"', "&quot;")
    link = lambda url, txt: f'<a href=\\"{url}\\">{esc(txt)}</a>'
    rows = [("name", esc(s["name"])), ("ATC codes", esc(", ".join(s["atcCodes"]) or "—"))]
    if s["drugbankId"]:
        rows.append(("DrugBank", link(f"https://go.drugbank.com/drugs/{s['drugbankId']}", s["drugbankId"])))
    if s["pubchemCid"]:
        rows.append(("PubChem CID", link(f"https://pubchem.ncbi.nlm.nih.gov/compound/{s['pubchemCid']}", s["pubchemCid"])))
    if s["chebiId"]:
        rows.append(("ChEBI", link(f"https://www.ebi.ac.uk/chebi/searchId.do?chebiId=CHEBI:{s['chebiId']}", s["chebiId"])))
    if s["wikidataId"]:
        rows.append(("Wikidata", link(f"https://www.wikidata.org/wiki/{s['wikidataId']}", s["wikidataId"])))
    if s["formula"]:
        rows.append(("formula", esc(s["formula"])))
    if s["M"]:
        rows.append(("molar mass", f"{s['M'] * 1000:.6g} g/mol ({esc(s['M_source'])})"))
    if s.get("logP") is not None:
        rows.append(("logP", f"{s['logP']:.3g} ({esc(s.get('logP_source') or '')})"))
    t = "".join(f"<tr><td>{k}:</td><td>{v}</td></tr>" for k, v in rows)
    a = drug_about.published_about(s["dir"]) if s.get("dir") else {}
    about = ""
    if a.get("text"):
        _, lab = drug_about.label_line(a)
        about = f"<p>{esc(a['text'])}</p><p><small>{lab.replace(chr(34), chr(92) + chr(34))}</small></p>"
    mets = ""
    if s["metabolites"]:
        mets = ("<h4>Metabolites</h4><table>" + "".join(
            f"<tr><td><code>{x['ident']}</code></td><td>{esc(x['name'])}"
            + (f" ({esc(x['alias'])})" if x.get("alias") else "") + "</td><td>"
            + (f"{x['M'] * 1000:.6g} g/mol ({esc(x['source'] or '—')})" if x["M"] else "molar mass unknown")
            + "</td></tr>" for x in s["metabolites"]) + "</table>")
    notes = "".join(f"<p><small>{esc(x)}</small></p>" for x in s.get("notes") or [])
    return f"<html><body>{about}<table>{t}</table>{notes}{mets}</body></html>"


def _package(s: dict, indent: str = "") -> str:
    mods = [f"name = {_str(s['name'])}",
            "atcCodes = {" + ", ".join(_str(c) for c in s["atcCodes"]) + "}" if s["atcCodes"]
            else 'atcCodes = fill("", 0)']
    for k in ("drugbankId", "pubchemCid", "chebiId", "wikidataId", "formula"):
        if s[k]:
            mods.append(f"{k} = {_str(s[k])}")
    if s["M"]:
        mods.append(f"M = {_num(s['M'])}")
    if s["logP"] is not None:
        mods.append(f"logP = {_num(s['logP'])}")
    i2 = indent + "  "
    lines = [f"{indent}package {s['ident']} {_str(s['name'])}",
             f"{i2}extends Pharmacolibrary.Interfaces.PartialSubstance(",
             f"{i2}  " + (",\n" + i2 + "  ").join(mods) + ");"]
    for x in s["metabolites"]:
        mm = [f"name = {_str(x['name'])}"] + ([f"pubchemCid = {_str(x['pubchemCid'])}"] if x["pubchemCid"] else []) \
            + ([f"formula = {_str(x['formula'])}"] if x["formula"] else []) + ([f"M = {_num(x['M'])}"] if x["M"] else [])
        lines += [f"{i2}package {x['ident']} {_str('metabolite: ' + x['name'])}",
                  f"{i2}  extends Pharmacolibrary.Interfaces.PartialMetabolite({', '.join(mm)});",
                  f"{i2}end {x['ident']};"]
    lines += [f'{i2}annotation (Documentation(info = "{_doc(s)}"));', f"{indent}end {s['ident']};"]
    return "\n".join(lines) + "\n"


INTERFACES = {
    "PartialSubstance": '''within Pharmacolibrary.Interfaces;
partial package PartialSubstance "Identity and physicochemical constants of one drug (Drugs.Substances)"
  extends Modelica.Icons.MaterialPropertiesPackage;
  constant String name = "" "INN / common name";
  constant String atcCodes[:] = fill("", 0) "all WHO ATC codes of the drug";
  constant String drugbankId = "" "e.g. DB00758";
  constant String pubchemCid = "" "PubChem compound id";
  constant String chebiId = "" "ChEBI id (number)";
  constant String wikidataId = "" "e.g. Q410238";
  constant String formula = "" "molecular formula";
  constant Modelica.Units.SI.MolarMass M = 0 "molar mass; 0 = unknown";
  constant Real logP = Modelica.Constants.inf "octanol-water partition coefficient (log10); inf = unknown";
  annotation(Documentation(info = "<html><body><p>The constants every package in <b>Drugs.Substances</b> sets. A model reads them directly, e.g. <code>MW = Substances.Clopidogrel.M</code>; a metabolite is a nested package extending <b>PartialMetabolite</b>, e.g. <code>Substances.Clopidogrel.ClopidogrelH4.M</code>.</p></body></html>"));
end PartialSubstance;
''',
    "PartialMetabolite": '''within Pharmacolibrary.Interfaces;
partial package PartialMetabolite "Constants of a metabolite, nested in its parent's Drugs.Substances package"
  extends Modelica.Icons.MaterialPropertiesPackage;
  constant String name = "";
  constant String pubchemCid = "";
  constant String formula = "";
  constant Modelica.Units.SI.MolarMass M = 0 "molar mass; 0 = unknown";
end PartialMetabolite;
''',
}

PACKAGE_DOC = ("<html><body><p>One package per drug: its identity (name, ATC codes, DrugBank, "
               "PubChem, ChEBI and Wikidata ids), molar mass, logP and metabolites, and a short "
               "summary of what the drug is used for. A drug appears in the ATC tree once per "
               "ATC code; its data lives here once. Models read the constants directly, e.g. "
               "<code>MW = Substances.Clopidogrel.M</code>, "
               "<code>MW_m1 = Substances.Clopidogrel.ClopidogrelH4.M</code>.</p>"
               "<p>Generated by pharmacolibrary-pipeline (export.pharmacolibrary_substances): molar "
               "masses from PubChem, metabolites from the models extracted from papers, summaries "
               "written from Wikidata (linked) or flagged unverified. Replaces "
               "Drugs.Common.DrugData (removed in 26.11).</p></body></html>")


def write(lib_root: Path, subs: list[dict], layout: str) -> Path:
    lib = lib_root / "Pharmacolibrary"
    for n, t in INTERFACES.items():
        (lib / "Interfaces" / f"{n}.mo").write_text(t, encoding="utf-8")
        po = lib / "Interfaces" / "package.order"
        order = po.read_text(encoding="utf-8").split()
        if n not in order:
            po.write_text("\n".join(order + [n]) + "\n", encoding="utf-8")
    drugs = lib / "Drugs"
    for old in (drugs / "Substances", drugs / "Substances.mo"):
        if old.is_dir():
            shutil.rmtree(old)
        elif old.exists():
            old.unlink()
    head = (f'within Pharmacolibrary.Drugs;\npackage Substances "Identity and physicochemical data '
            f'of each drug, one package per substance"\n  extends Modelica.Icons.Package;\n')
    tail = f'  annotation (Documentation(info = "{PACKAGE_DOC}"));\nend Substances;\n'
    if layout == "single":
        body = "".join(_package(s, "  ") for s in subs)
        out = drugs / "Substances.mo"
        out.write_text(head + body + tail, encoding="utf-8")
    else:
        out = drugs / "Substances"
        out.mkdir()
        (out / "package.mo").write_text(head + tail, encoding="utf-8")
        for s in subs:
            (out / f"{s['ident']}.mo").write_text(
                "within Pharmacolibrary.Drugs.Substances;\n" + _package(s), encoding="utf-8")
        (out / "package.order").write_text("".join(s["ident"] + "\n" for s in subs),
                                           encoding="utf-8")
    po = drugs / "package.order"
    order = po.read_text(encoding="utf-8").split()
    if "Substances" not in order:
        po.write_text("\n".join(["Substances"] + order) + "\n", encoding="utf-8")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--lib", required=True, help="Pharmacolibrary repository root")
    ap.add_argument("--layout", choices=["single", "files"], required=True)
    a = ap.parse_args()
    lib_root = Path(a.lib).expanduser()
    subs = sorted(substances(lib_root), key=lambda s: s["ident"].lower())
    out = write(lib_root, subs, a.layout)
    n_m = sum(1 for s in subs if s["M"])
    n_met = sum(len(s["metabolites"]) for s in subs)
    print(f"[substances] {len(subs)} substance(s) ({n_m} with molar mass, {n_met} metabolite(s)) "
          f"→ {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
