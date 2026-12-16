#!/usr/bin/env python3
"""
pharmacolib.inputs.download — refresh raw input databases.

Downloads / scrapes the source databases that feed build_kb:
  - WHO ATC-DDD codes  (from atcddd.fhi.no via pharmacolib.inputs.who_atc)
  - EMA authorised medicines + orphan designations (JSON from ema.europa.eu)
  - ClinPGx guideline data (zip archives from api.clinpgx.org)
  - T3DB toxins (toxins.xml.zip from t3db.ca)
  - FDA drug-interaction tables (via pharmacolib.inputs.fda_ddi)
  - ChEMBL metabolism and mechanisms (via pharmacolib.inputs.chembl)

Usage:
  python -m pharmacolib.inputs.download [--source {all,atc,ema,clinpgx,t3db,fda,chembl}]
"""

import argparse
import json
import shutil
import zipfile
from io import BytesIO
from pathlib import Path

import requests

from pharmacolib import paths, tls


INPUTS = paths.INPUTS

EMA_URLS = {
    "Medicines_output_medicines_en.json":
        "https://www.ema.europa.eu/en/documents/report/medicines-output-medicines_json-report_en.json",
    "Medicines_output_orphan_designations_en.json":
        "https://www.ema.europa.eu/en/documents/report/medicines-output-orphan_designations-json-report_en.json",
}

CLINPGX_URLS = {
    "chemicals":            "https://api.clinpgx.org/v1/download/file/data/chemicals.zip",
    "drugs":                "https://api.clinpgx.org/v1/download/file/data/drugs.zip",
    "drugLabels":           "https://api.clinpgx.org/v1/download/file/data/drugLabels.zip",
    "guidelineAnnotations": "https://api.clinpgx.org/v1/download/file/data/guidelineAnnotations.json.zip",
    # variant–drug clinical annotations: level of evidence (1A–4), phenotype category
    # (Metabolism/PK, Efficacy, Toxicity, Dosage) — an evidence source for the Sites page roles
    "clinicalAnnotations":  "https://api.clinpgx.org/v1/download/file/data/clinicalAnnotations.zip",
    # gene–drug (and other entity) relationships: associated / ambiguous / not associated
    "relationships":        "https://api.clinpgx.org/v1/download/file/data/relationships.zip",
}

T3DB_URL = "https://www.t3db.ca/system/downloads/current/toxins.xml.zip"


def scrape_atc(atc_dir: Path | None = None) -> Path:
    """
    Download the WHO ATC-DDD index (pharmacolib.inputs.who_atc) and copy the result to
    data/inputs/. Returns the path of the dated CSV in data/inputs/.
    """
    from pharmacolib.inputs import who_atc
    atc_dir = Path(atc_dir) if atc_dir else INPUTS / "atc_codes"
    produced = who_atc.download(atc_dir / "output")
    date = produced.stem.replace("WHO ATC-DDD ", "").strip()
    dest = INPUTS / f"WHO_ATC-DDD_{date}.csv"
    shutil.copyfile(produced, dest)
    print(f"ATC CSV → {dest}")
    return dest


def download_ema(dest_dir: Path | None = None) -> None:
    """Download both EMA JSON files to the shared raw inputs (best-effort per file)."""
    dest_dir = Path(dest_dir) if dest_dir else paths.raw_inputs_root() / "ema"
    dest_dir.mkdir(parents=True, exist_ok=True)
    for filename, url in EMA_URLS.items():
        dest = dest_dir / filename
        print(f"EMA: {filename} ...", end=" ", flush=True)
        try:
            r = requests.get(url, timeout=120, verify=tls.verify())
            r.raise_for_status()
            data = r.json()
            dest.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
            n = len(data) if isinstance(data, list) else len(data.get("results", data))
            print(f"done — {n} records → {dest}")
        except Exception as e:
            print(f"WARN: {e} — keeping existing {dest.name if dest.exists() else '(not cached)'}")


def download_clinpgx(dest_dir: Path | None = None, only: list[str] | None = None) -> None:
    """Download and extract ClinPGx zip archives to the shared raw inputs. *only* limits it to
    the named archives (keys of CLINPGX_URLS) — a refresh of one archive must not replace the
    guideline annotations the KB was built from."""
    dest_dir = Path(dest_dir) if dest_dir else paths.raw_inputs_root() / "clinpgx"
    dest_dir.mkdir(parents=True, exist_ok=True)
    unknown = [n for n in (only or []) if n not in CLINPGX_URLS]
    if unknown:
        raise SystemExit(f"unknown ClinPGx archive(s): {unknown} — choose from {list(CLINPGX_URLS)}")
    for name, url in CLINPGX_URLS.items():
        if only and name not in only:
            continue
        out = dest_dir / name
        print(f"ClinPGx: {name} ...", end=" ", flush=True)
        try:
            r = requests.get(url, timeout=120, allow_redirects=True, verify=tls.verify())
            r.raise_for_status()
            if out.exists():
                shutil.rmtree(out)
            out.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(BytesIO(r.content)) as zf:
                zf.extractall(out)
            print(f"done — {len(list(out.rglob('*')))} items → {out}")
        except Exception as e:
            print(f"ERROR: {e}")
            print(f"  Verify URLs at https://www.clinpgx.org/downloads")


def download_t3db(dest_dir: Path | None = None) -> None:
    """Download toxins.xml.zip from t3db.ca and store toxins.xml in the shared raw inputs."""
    dest_dir = Path(dest_dir) if dest_dir else paths.raw_inputs_root() / "t3db"
    dest_dir.mkdir(parents=True, exist_ok=True)
    print(f"T3DB: toxins.xml ...", end=" ", flush=True)
    try:
        r = requests.get(T3DB_URL, timeout=300, allow_redirects=True, verify=tls.verify())
        r.raise_for_status()
        with zipfile.ZipFile(BytesIO(r.content)) as zf:
            member = next((n for n in zf.namelist() if n.endswith("toxins.xml")), None)
            if member is None:
                raise ValueError(f"toxins.xml not found in archive (members: {zf.namelist()})")
            dest = dest_dir / "toxins.xml"
            with zf.open(member) as src, open(dest, "wb") as out:
                shutil.copyfileobj(src, out)
        print(f"done — {dest.stat().st_size} bytes → {dest}")
    except Exception as e:
        print(f"ERROR: {e}")
        print(f"  Verify URL: {T3DB_URL}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Refresh raw input databases.")
    parser.add_argument(
        "--source", choices=["all", "atc", "ema", "clinpgx", "t3db", "fda", "chembl"],
        default="all",
        help="Which source to refresh (default: all).",
    )
    parser.add_argument(
        "--clinpgx-only", metavar="NAME[,NAME]", default=None,
        help=f"with --source clinpgx: only these archives ({', '.join(CLINPGX_URLS)})",
    )
    args = parser.parse_args()
    if args.source in ("all", "atc"):
        scrape_atc()
    if args.source in ("all", "ema"):
        download_ema()
    if args.source in ("all", "clinpgx"):
        download_clinpgx(only=[x.strip() for x in args.clinpgx_only.split(",") if x.strip()]
                         if args.clinpgx_only else None)
    if args.source in ("all", "t3db"):
        download_t3db()
    if args.source in ("all", "fda"):
        from pharmacolib.inputs import fda_ddi
        fda_ddi.download()
    if args.source in ("all", "chembl"):
        from pharmacolib.inputs import chembl
        chembl.download()


if __name__ == "__main__":
    main()
