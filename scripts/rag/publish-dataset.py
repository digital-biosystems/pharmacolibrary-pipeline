#!/usr/bin/env python3
"""
scripts/rag/publish-dataset.py — push an exported demo's data/ to a Hugging Face dataset.

    hf auth login                                   # once; needs a write token
    python scripts/rag/publish-dataset.py ~/pharma-rag-demo --repo tkulhanek/pharma-rag-demo
    python scripts/rag/publish-dataset.py ~/pharma-rag-demo --repo ... --tag v2026.09

The dataset mirrors the demo's data/ directory: rag/ (chunks.sqlite, vectors.f32.npy,
kb.sqlite, manifest.json, demo.json) and assets/ (table markdown). pharma_demo resolves it
with snapshot_download and reads rag/ — so the layout here IS the contract.

Locked chunks are ciphertext (scripts/rag/export-demo.py); the dataset card says so and
names the licence rule, and the key is never uploaded. --tag creates a revision the demo
can pin with PHARMA_DEMO_REVISION.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

CARD = """---
license: other
license_name: mixed-see-card
pretty_name: Pharmacolibrary RAG index
tags: [pharmacokinetics, retrieval, sqlite, pharmacology]
---

# Pharmacolibrary RAG index

The retrieval index and knowledge-base export behind the `pharma-rag-demo` agent: an
extracted population-PK / PD / pharmacogenomics knowledge base built from the literature
by the Pharmacolibrary pipeline.

| file | what |
|---|---|
| `rag/kb.sqlite` | extracted records: drug, paper, record, parameter, pd_record, pgx_record, qcode |
| `rag/chunks.sqlite` | {chunks:,} retrievable chunks + FTS5 index (see licensing below) |
| `rag/vectors.f32.npy` | one L2-normalised {dim}-d embedding per chunk, row i = chunk id i ({model}) |
| `rag/manifest.json` | embedder, counts, what is locked |
| `rag/demo.json` | a recorded transcript of the demo questions |
| `assets/` | table markdown for openly licensed papers |

## Licensing

Extracted records, screening verdicts and chart descriptions are the project's own work.
Abstracts are redistributed as PubMed does. The papers' verbatim text (full-text sections,
figure captions, tables) is included in clear **only for papers under a Creative Commons or
public-domain licence**; for every other paper those chunks are AES-256-GCM ciphertext —
the vector and citation remain, the text does not. {locked:,} chunks are locked, {clear:,}
verbatim chunks are in clear. No key is distributed here.

Use with: https://github.com/tkulhanek/pharma-rag-demo
"""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("demo", help="the exported demo repository (its data/ is uploaded)")
    ap.add_argument("--repo", required=True, help="dataset id, e.g. user/pharma-rag-demo")
    ap.add_argument("--tag", help="also tag this upload as a revision")
    ap.add_argument("--private", action="store_true")
    ap.add_argument("--dry-run", action="store_true", help="list what would be uploaded")
    args = ap.parse_args()

    data = Path(args.demo).expanduser() / "data"
    man = json.loads((data / "rag" / "manifest.json").read_text())
    if man.get("locked") is None:
        raise SystemExit("[publish] manifest says nothing is locked — this export was made with "
                         "--no-lock and must not be published")
    files = sorted(p for p in data.rglob("*") if p.is_file())
    size = sum(p.stat().st_size for p in files)
    print(f"[publish] {len(files)} files, {size / 2**30:.2f} GiB → {args.repo}"
          + (f" (tag {args.tag})" if args.tag else ""))
    card = CARD.format(chunks=man["total"], dim=man["dim"], model=man["model"],
                       locked=man["locked"]["chunks"], clear=man["locked"]["clear"])
    if args.dry_run:
        for p in files[:10]:
            print("   ", p.relative_to(data), f"{p.stat().st_size / 2**20:.1f} MiB")
        print("    …" if len(files) > 10 else "")
        return 0

    from huggingface_hub import HfApi
    api = HfApi()
    api.create_repo(args.repo, repo_type="dataset", private=args.private, exist_ok=True)
    api.upload_folder(repo_id=args.repo, repo_type="dataset", folder_path=str(data),
                      commit_message=f"index: {man['total']:,} chunks, {man['locked']['chunks']:,} locked")
    api.upload_file(repo_id=args.repo, repo_type="dataset", path_or_fileobj=card.encode(),
                    path_in_repo="README.md", commit_message="dataset card")
    if args.tag:
        api.create_tag(args.repo, repo_type="dataset", tag=args.tag, exist_ok=True)
    print(f"[publish] done: https://huggingface.co/datasets/{args.repo}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
