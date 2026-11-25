"""A local PubChem name → compound index, so resolving molar masses needs no web requests.

    scripts/data/fetch-pubchem.sh                              # mirror the extras (~4.3 GB)
    python -m pharmacolib.pubchem_local --build       # index them (once per mirror)
    python -m pharmacolib.pubchem_local "hydroxy-dabrafenib"

WHY

pk.molar_mass looks every metabolite up in PubChem. Over a KB-wide run that is thousands of
PUG REST requests, and PubChem throttles (HTTP 503 'ServerBusy') and blocks clients that
exceed ~5 requests/s. The compound extras on the NCBI FTP site carry exactly what the lookup
needs — every CID's synonyms, formula and molecular weight — so the index is built from them
and the API is only the fallback for a name the mirror does not have.

SUBSET (what is kept — knowledgebase/inputs/pubchem/compounds.tsv.gz + synonyms.tsv.gz)

The full extras are 63 M compounds (2.4 GB of synonym + mass files). The pipeline needs the
compounds a drug or its metabolite can be: the KB drugs' own CIDs, every compound with a MeSH
entry (PubChem's pharmacologically annotated set), and every compound one of whose names
contains a DISTINCTIVE KB drug name ('hydroxy-dabrafenib', 'O-desmethyltramadol', 'clopidogrel
carboxylic acid'). A name is distinctive when it occurs in at most --max-hits synonyms: 'acetic
acid', 'ethanol', 'piperazine' are drug names too, and alone matched 1.3 M compounds.
`--subset` streams the full files once and writes the subset; `--build` indexes it; the full
files can then be deleted (scripts/data/fetch-pubchem.sh does).

compounds.tsv.gz  cid <tab> formula <tab> molar mass (g/mol) <tab> name
synonyms.tsv.gz   cid <tab> synonym   (up to --max-syn per compound; all for KB CIDs)

The molar mass is computed from the formula with the IUPAC standard atomic weights: CID-Mass
carries the monoisotopic and exact masses, not the average molar mass (CID 1: 203.116 vs
203.24 g/mol).

INDEX (knowledgebase/inputs/pubchem/pubchem.sqlite)

  syn(name TEXT, cid INTEGER, rank INTEGER)   lower-cased synonym → CID; rank = position in
                                              the CID's synonym list (0 = PubChem's preferred
                                              name, used as the title)
  mass(cid INTEGER PRIMARY KEY, formula TEXT, mw REAL)
"""
from __future__ import annotations

import argparse
import gzip
import re
import sqlite3
import sys
import time
from pathlib import Path

from pharmacolib import paths

DIR = paths.RAW_INPUTS / "pubchem"
DB = DIR / "pubchem.sqlite"
SYN, MASS, MESH = DIR / "CID-Synonym-filtered.gz", DIR / "CID-Mass.gz", DIR / "CID-MeSH"
CMP_OUT, SYN_OUT = DIR / "compounds.tsv.gz", DIR / "synonyms.tsv.gz"

_conn: sqlite3.Connection | None = None
_REGISTRY = re.compile(r"^(?:\d{2,7}-\d{2}-\d|DTXSID\d+|DTXCID\d+|(?=[A-Z]*\d)[A-Z0-9]{10}|"
                       r"CHEMBL\d+|SCHEMBL\d+|AKOS\d+|NSC\d+|ZINC\d+|MFCD\d+)$")


def key(name: str) -> str:
    """Lookup key: lower-cased, letters and digits only — 'Hydroxy dabrafenib' and
    'hydroxy-dabrafenib' are one name."""
    return re.sub(r"[^a-z0-9]", "", str(name or "").lower())


def is_registry_code(name: str) -> bool:
    """CAS numbers, UNIIs, DSSTox, ChEMBL, … — identifiers, not names (never a title)."""
    return bool(_REGISTRY.match(str(name or "").strip())) or not re.search(r"[A-Za-z]", name)


def available() -> bool:
    return DB.is_file()


def _db() -> sqlite3.Connection | None:
    global _conn
    if _conn is None and available():
        _conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True, check_same_thread=False)
    return _conn


def lookup(name: str, limit: int = 8) -> list[dict]:
    """Compounds whose synonym is *name* (case-insensitive), best-known first:
    [{cid, title, formula, mw}]. Empty when the index is absent or has no match."""
    c = _db()
    if c is None or not str(name or "").strip():
        return []
    rows = c.execute(
        "SELECT s.cid, m.formula, m.mw, s.rank FROM syn s LEFT JOIN mass m ON m.cid = s.cid "
        "WHERE s.name = ? GROUP BY s.cid ORDER BY MIN(s.rank), s.cid LIMIT ?",
        (key(name), limit)).fetchall()
    out = []
    for cid, formula, mw, _rank in rows:
        t = c.execute("SELECT title FROM mass WHERE cid = ?", (cid,)).fetchone()
        out.append({"cid": cid, "title": (t[0] if t else "") or "", "formula": formula or "",
                    "mw": mw})
    return out


def compound(cid: int) -> dict | None:
    c = _db()
    if c is None:
        return None
    r = c.execute("SELECT formula, mw, title FROM mass WHERE cid = ?", (int(cid),)).fetchone()
    if not r:
        return None
    return {"cid": int(cid), "formula": r[0] or "", "mw": r[1], "title": r[2] or ""}


# IUPAC standard atomic weights (abridged); D/T for labelled compounds
_W = dict(H=1.008, He=4.0026, Li=6.94, Be=9.0122, B=10.81, C=12.011, N=14.007, O=15.999,
          F=18.998, Ne=20.180, Na=22.990, Mg=24.305, Al=26.982, Si=28.085, P=30.974, S=32.06,
          Cl=35.45, Ar=39.95, K=39.098, Ca=40.078, Sc=44.956, Ti=47.867, V=50.942, Cr=51.996,
          Mn=54.938, Fe=55.845, Co=58.933, Ni=58.693, Cu=63.546, Zn=65.38, Ga=69.723,
          Ge=72.630, As=74.922, Se=78.971, Br=79.904, Kr=83.798, Rb=85.468, Sr=87.62,
          Y=88.906, Zr=91.224, Nb=92.906, Mo=95.95, Tc=97.0, Ru=101.07, Rh=102.91, Pd=106.42,
          Ag=107.87, Cd=112.41, In=114.82, Sn=118.71, Sb=121.76, Te=127.60, I=126.90,
          Xe=131.29, Cs=132.91, Ba=137.33, La=138.91, Ce=140.12, Pr=140.91, Nd=144.24,
          Sm=150.36, Eu=151.96, Gd=157.25, Tb=158.93, Dy=162.50, Ho=164.93, Er=167.26,
          Tm=168.93, Yb=173.05, Lu=174.97, Hf=178.49, Ta=180.95, W=183.84, Re=186.21,
          Os=190.23, Ir=192.22, Pt=195.08, Au=196.97, Hg=200.59, Tl=204.38, Pb=207.2,
          Bi=208.98, Ra=226.0, Th=232.04, U=238.03, D=2.014, T=3.016)
_EL = re.compile(r"([A-Z][a-z]?)(\d*)")


def molar_mass(formula: str) -> float | None:
    """g/mol from a molecular formula ('C25H27N3O2S' -> 433.57); a trailing charge is ignored
    (an electron is 0.0005 g/mol); None for an element outside the table."""
    f = re.sub(r"[+\-]\d*$", "", str(formula or "").strip())
    if not f or not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", f):
        return None
    tot = 0.0
    for el, n in _EL.findall(f):
        if el not in _W:
            return None
        tot += _W[el] * (int(n) if n else 1)
    return round(tot, 3)


def _kb_names_and_cids() -> tuple[list[str], set[int]]:
    import yaml
    names, cids = set(), set()
    for d in paths.iter_drug_dirs() if hasattr(paths, "iter_drug_dirs") else []:
        try:
            m = yaml.safe_load((Path(d) / "manifest.yaml").read_text(encoding="utf-8")) or {}
        except (OSError, yaml.YAMLError):
            continue
        c = str(m.get("pubchem_compound_id") or "")
        if c.isdigit():
            cids.add(int(c))
        g = str(m.get("generic_name") or "").lower().strip()
        if len(g) >= 6 and re.fullmatch(r"[a-z][a-z0-9 \-]+", g):
            names.add(g)
    return sorted(names), cids


def _metabolite_names() -> set[str]:
    """Lookup keys of the metabolite names the KB and DrugBank already know: every
    metabolite a paper screen named, and every product of a DrugBank metabolism reaction
    (DBMET entries — DrugBank names DM-3411, but its molar masses live in a separate
    structure file). A compound bearing one of these names is kept whatever else it is called
    (DM-3412's PubChem names never mention brexpiprazole)."""
    import yaml
    keys = set()
    for d in paths.iter_drug_dirs():
        f = Path(d) / "papers" / "_screenv2.yaml"
        if not f.is_file():
            continue
        try:
            scr = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
        except (OSError, yaml.YAMLError):
            continue
        for v in scr.values():
            for c in (v or {}).get("compounds") or [] if isinstance(v, dict) else []:
                if isinstance(c, dict) and "metabol" in str(c.get("role") or "").lower():
                    k = key(c.get("name"))
                    if len(k) >= 4:
                        keys.add(k)
    xml = paths.RAW_INPUTS / "drugbank" / "full database.xml"
    if xml.is_file():
        import xml.etree.ElementTree as ET
        ns = "{http://www.drugbank.ca}"
        for _, el in ET.iterparse(xml, events=("end",)):
            if el.tag == ns + "right-element":
                k = key(el.findtext(ns + "name"))
                if len(k) >= 4:
                    keys.add(k)
            elif el.tag == ns + "drug":
                el.clear()
    return keys


def subset(max_hits: int = 300, max_syn: int = 25) -> None:
    """Stream the full extras once (twice for the synonyms) and write the relevant subset."""
    import ahocorasick
    for f in (SYN, MASS, MESH):
        if not f.is_file():
            sys.exit(f"missing {f} — run scripts/data/fetch-pubchem.sh first")
    t0 = time.time()
    names, kb = _kb_names_and_cids()
    mesh = {int(l.split("\t", 1)[0]) for l in MESH.read_text(encoding="utf-8").splitlines()
            if l.split("\t", 1)[0].isdigit()}

    def automaton(words):
        a = ahocorasick.Automaton()
        for w in words:
            a.add_word(w, w)
        a.make_automaton()
        return a

    # pass 1: how many synonyms each drug name occurs in — a name in hundreds of thousands
    # ('acetic acid') is chemistry, not a drug
    hits = dict.fromkeys(names, 0)
    auto = automaton(names)
    with gzip.open(SYN, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            for _, w in auto.iter(line.partition("\t")[2].lower()):
                hits[w] += 1
    keep_names = [n for n in names if 0 < hits[n] <= max_hits]
    print(f"[pubchem] {len(keep_names)}/{len(names)} drug names distinctive "
          f"(≤ {max_hits} synonyms) ({time.time() - t0:.0f} s)", flush=True)
    # pass 2: the relevant CIDs, and their synonyms
    auto = automaton(keep_names)
    metab = _metabolite_names()
    print(f"[pubchem] {len(metab):,} metabolite names from the KB screens and DrugBank "
          f"reactions ({time.time() - t0:.0f} s)", flush=True)
    rel = set(kb) | mesh
    with gzip.open(SYN, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            cid, _, name = line.rstrip("\n").partition("\t")
            if key(name) in metab:
                rel.add(int(cid))
                continue
            for _ in auto.iter(name.lower()):
                rel.add(int(cid))
                break
    print(f"[pubchem] {len(rel):,} relevant compounds (KB {len(kb):,}, MeSH {len(mesh):,}) "
          f"({time.time() - t0:.0f} s)", flush=True)
    first: dict[int, str] = {}
    count: dict[int, int] = {}
    with gzip.open(SYN, "rt", encoding="utf-8", errors="replace") as fh, \
            gzip.open(SYN_OUT, "wt", encoding="utf-8", compresslevel=9) as out:
        for line in fh:
            cid, _, name = line.rstrip("\n").partition("\t")
            c = int(cid)
            if c not in rel:
                continue
            k = count.get(c, 0)
            if c not in first and not is_registry_code(name):
                first[c] = name                       # the first real name is the title
            if k < max_syn or c in kb:
                out.write(f"{c}\t{name}\n")
            count[c] = k + 1
    n = 0
    with gzip.open(MASS, "rt", encoding="utf-8", errors="replace") as fh, \
            gzip.open(CMP_OUT, "wt", encoding="utf-8", compresslevel=9) as out:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if not parts[0].isdigit() or int(parts[0]) not in rel or len(parts) < 2:
                continue
            c = int(parts[0])
            out.write(f"{c}\t{parts[1]}\t{molar_mass(parts[1]) or ''}\t{first.get(c, '')}\n")
            n += 1
    print(f"[pubchem] subset: {n:,} compounds → {CMP_OUT.name} "
          f"({CMP_OUT.stat().st_size / 1e6:.1f} MB), {SYN_OUT.name} "
          f"({SYN_OUT.stat().st_size / 1e6:.1f} MB) ({time.time() - t0:.0f} s)")


def build() -> None:
    """Index the subset (compounds.tsv.gz + synonyms.tsv.gz) into pubchem.sqlite."""
    for f in (CMP_OUT, SYN_OUT):
        if not f.is_file():
            sys.exit(f"missing {f} — run --subset (or scripts/data/fetch-pubchem.sh)")
    tmp = DB.with_suffix(".sqlite.tmp")
    tmp.unlink(missing_ok=True)
    c = sqlite3.connect(tmp)
    c.executescript("PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF;"
                    "CREATE TABLE syn(name TEXT, cid INTEGER, rank INTEGER);"
                    "CREATE TABLE mass(cid INTEGER PRIMARY KEY, formula TEXT, mw REAL, title TEXT);")
    rows, last, rank = [], None, 0
    with gzip.open(SYN_OUT, "rt", encoding="utf-8") as fh:
        for line in fh:
            cid, _, name = line.rstrip("\n").partition("\t")
            cid = int(cid)
            rank = rank + 1 if cid == last else 0
            last = cid
            rows.append((key(name), cid, rank))
    c.executemany("INSERT INTO syn VALUES (?,?,?)", rows)
    rows = []
    with gzip.open(CMP_OUT, "rt", encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            rows.append((int(p[0]), p[1], float(p[2]) if p[2] else None,
                         p[3] if len(p) > 3 else ""))
    c.executemany("INSERT OR REPLACE INTO mass VALUES (?,?,?,?)", rows)
    c.executescript("CREATE INDEX syn_name ON syn(name); CREATE INDEX syn_cid ON syn(cid, rank);")
    c.commit()
    c.close()
    tmp.replace(DB)
    print(f"[pubchem] built {DB} ({DB.stat().st_size / 1e6:.0f} MB)")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("name", nargs="?")
    ap.add_argument("--subset", action="store_true", help="write the relevant subset from the full extras")
    ap.add_argument("--build", action="store_true", help="index the subset into pubchem.sqlite")
    ap.add_argument("--max-hits", type=int, default=300)
    ap.add_argument("--max-syn", type=int, default=25)
    args = ap.parse_args()
    if args.subset:
        subset(args.max_hits, args.max_syn)
    if args.build:
        build()
    if args.subset or args.build:
        return 0
    if not args.name:
        ap.error("give a name or --build")
    for r in lookup(args.name):
        print(r)
    return 0


if __name__ == "__main__":
    sys.exit(main())
