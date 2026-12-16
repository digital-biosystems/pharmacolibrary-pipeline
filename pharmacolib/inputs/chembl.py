"""ChEMBL's curated drug data: which enzyme metabolises a drug, and which protein a drug acts
on (EMBL-EBI, https://www.ebi.ac.uk/chembl/).

Two endpoints of the ChEMBL web API, with the targets resolved to gene symbols:

  /metabolism   drug -> metabolising enzyme (enzyme_name), substrate and metabolite
  /mechanism    drug -> target protein and action type (INHIBITOR, AGONIST, ...)
  /target       target -> organism, UniProt accession, gene symbol (fetched in batches for
                the targets the other two name)

ChEMBL data are licensed CC BY-SA 3.0 Unported (the ChEMBL interface documentation, "Data
Licensing"): rows derived from them are share-alike and are listed
as such in the site's LICENSE (section 3d) and THIRD_PARTY_NOTICES.md. The release the
snapshot came from is recorded in the file (chembl_db_version).

    python -m pharmacolib.inputs.chembl [--out DIR]

writes metabolism-<date>.json, mechanism-<date>.json and target_genes-<date>.json into the
raw inputs. Drugs are joined to the KB by each manifest's chembl_id (adme_sites).
"""
from __future__ import annotations

import argparse
import json
import time
from datetime import date, datetime, timezone
from pathlib import Path

import requests

from pharmacolib import paths, tls

API = "https://www.ebi.ac.uk/chembl/api/data"
PAGE = 1000               # the API's maximum page size
TARGET_BATCH = 25         # target_chembl_id__in: short enough for the query string
LICENCE = "CC BY-SA 3.0 Unported (https://creativecommons.org/licenses/by-sa/3.0/)"


def _get(session, path: str, params: dict, *, timeout: float, delay: float) -> dict:
    time.sleep(delay)
    r = session.get(f"{API}/{path}.json", params=params, timeout=timeout, verify=tls.verify(),
                    headers={"User-Agent": "pharmacolibrary-pipeline"})
    r.raise_for_status()
    return r.json()


def release(session=None, *, timeout: float = 60) -> str:
    """The ChEMBL release the API serves, e.g. 'ChEMBL_37'."""
    s = session or requests.Session()
    return str(_get(s, "status", {}, timeout=timeout, delay=0).get("chembl_db_version") or "")


def fetch_all(session, path: str, key: str, *, timeout: float = 90, delay: float = 0.2) -> list[dict]:
    """Every record of an endpoint, page by page. The API reports the total, so a short read
    raises rather than passing for a complete download."""
    out: list[dict] = []
    total = None
    while total is None or len(out) < total:
        data = _get(session, path, {"limit": PAGE, "offset": len(out)}, timeout=timeout, delay=delay)
        total = data["page_meta"]["total_count"] if total is None else total
        page = data[key]
        if not page:
            break
        out += page
        print(f"[chembl] {path}: {len(out)}/{total}", flush=True)
    if total is not None and len(out) != total:
        raise ValueError(f"ChEMBL {path}: got {len(out)} of {total} records")
    return out


def _gene_and_uniprot(component: dict) -> tuple[str | None, str | None]:
    genes = [s.get("component_synonym") for s in component.get("target_component_synonyms") or ()
             if s.get("syn_type") == "GENE_SYMBOL" and s.get("component_synonym")]
    return (genes[0] if genes else None), component.get("accession")


def fetch_targets(session, ids, *, timeout: float = 90, delay: float = 0.2) -> dict:
    """{target_chembl_id: {organism, gene, uniprot, pref_name, target_type}} for *ids*. A target
    of several proteins (a complex or a family) keeps the genes of all of them."""
    ids = sorted({i for i in ids if i})
    out: dict = {}
    for i in range(0, len(ids), TARGET_BATCH):
        batch = ids[i:i + TARGET_BATCH]
        data = _get(session, "target", {"target_chembl_id__in": ",".join(batch),
                                        "limit": TARGET_BATCH}, timeout=timeout, delay=delay)
        for t in data["targets"]:
            pairs = [_gene_and_uniprot(c) for c in t.get("target_components") or ()]
            genes = [g for g, _ in pairs if g]
            out[t["target_chembl_id"]] = {
                "organism": t.get("organism"), "pref_name": t.get("pref_name"),
                "target_type": t.get("target_type"), "gene": genes[0] if genes else None,
                "genes": genes, "uniprot": next((u for _, u in pairs if u), None)}
        print(f"[chembl] target: {len(out)}/{len(ids)}", flush=True)
    return out


def _write(out_dir: Path, name: str, payload: dict) -> Path:
    out = out_dir / f"{name}-{date.today().isoformat()}.json"
    out.write_text(json.dumps(payload, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[chembl] -> {out}")
    return out


def download(out_dir: Path | None = None, *, timeout: float = 90, delay: float = 0.2) -> dict:
    """Download both endpoints and the targets they name; returns {name: path}."""
    out_dir = Path(out_dir) if out_dir else paths.raw_inputs_root() / "chembl"
    out_dir.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    rel = release(session, timeout=timeout)
    head = {"source": f"ChEMBL ({rel}), EMBL-EBI", "url": "https://www.ebi.ac.uk/chembl/",
            "licence": LICENCE, "chembl_db_version": rel,
            "retrieved": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    met = fetch_all(session, "metabolism", "metabolisms", timeout=timeout, delay=delay)
    mech = fetch_all(session, "mechanism", "mechanisms", timeout=timeout, delay=delay)
    targets = fetch_targets(session, [x.get("target_chembl_id") for x in met + mech],
                            timeout=timeout, delay=delay)
    return {"metabolism": _write(out_dir, "metabolism", {**head, "rows": met}),
            "mechanism": _write(out_dir, "mechanism", {**head, "rows": mech}),
            "target_genes": _write(out_dir, "target_genes", {**head, "targets": targets})}


def latest(name: str, out_dir: Path | None = None) -> dict:
    """The newest snapshot of one file ('metabolism', 'mechanism', 'target_genes'), or {}."""
    out_dir = Path(out_dir) if out_dir else paths.raw_inputs_root() / "chembl"
    files = sorted(out_dir.glob(f"{name}-*.json")) if out_dir.is_dir() else []
    if not files:
        return {}
    try:
        return json.loads(files[-1].read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, default=None, help="output folder (default: raw inputs)")
    ap.add_argument("--timeout", type=float, default=90)
    ap.add_argument("--delay", type=float, default=0.2, help="seconds between requests")
    a = ap.parse_args(argv)
    download(a.out, timeout=a.timeout, delay=a.delay)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
