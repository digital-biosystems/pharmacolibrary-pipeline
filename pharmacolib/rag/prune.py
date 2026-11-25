#!/usr/bin/env python3
"""
rag/prune.py — erase or prune records from the drug-document RAG index.

  --all            erase the entire collection (drop it)
  --drug NAME      delete every chunk for one drug
  --source SET     delete every chunk for each drug in a source set (dbs|pgx|atc|all|combinations)
  --doc-type T     restrict --drug/--source deletion to one doc_type (abstract|fulltext|table|pk_record)

Usage (CLI):
  python -m pharmacolib.rag.prune --all
  python -m pharmacolib.rag.prune --drug tolvaptan
  python -m pharmacolib.rag.prune --source dbs --doc-type fulltext

Usage (Python / notebook):
  from pharmacolib.rag.prune import prune
  prune(all=True)                       # wipe everything
  prune(drug="tolvaptan")               # one drug
  prune(source="dbs", doc_type="table") # one doc_type across a set

(The whole vector store is also just a directory — knowledgebase/.chroma/ — so
`rm -rf knowledgebase/.chroma` erases everything outside Python too.)
"""

from __future__ import annotations

import argparse

from pharmacolib import paths
from pharmacolib.rag import common


def prune(
    all: bool = False,
    drug: str | None = None,
    source: str | None = None,
    doc_type: str | None = None,
    path=common.VECTORSTORE_DIR,
    collection_name: str = common.COLLECTION,
) -> int:
    """Erase the whole collection (all=True) or delete records by drug/source,
    optionally narrowed to one doc_type. Returns records removed (-1 for a full drop)."""
    if all:
        ok = common.delete_collection(path=path, name=collection_name)
        print(f"erased collection {collection_name!r}" if ok else "collection not found")
        return -1 if ok else 0

    drugs: list[str] = []
    if drug:
        drugs = [drug]
    elif source:
        drugs = [d.name[5:] for d in paths.resolve_source_dirs(source)]
    else:
        raise ValueError("nothing to prune — pass all=True, drug=..., or source=...")

    removed = 0
    for name in drugs:
        clauses = [{"drug": name}]
        if doc_type:
            clauses.append({"doc_type": doc_type})
        where = clauses[0] if len(clauses) == 1 else {"$and": clauses}
        n = common.prune_where(path=path, name=collection_name, where=where)
        removed += n
        if n:
            print(f"  {name:<40} -{n} record(s)")
    print(f"pruned {removed} record(s) from {len(drugs)} drug(s)")
    return removed


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--all", action="store_true", help="erase the entire collection")
    g.add_argument("--drug", metavar="NAME", help="delete all chunks for one drug")
    g.add_argument("--source", choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "atc", "combinations"],
                   help="delete all chunks for each drug in a source set")
    ap.add_argument("--doc-type", choices=["abstract", "fulltext", "table", "pk_record"],
                    help="restrict --drug/--source deletion to one doc_type")
    ap.add_argument("--path", default=str(common.VECTORSTORE_DIR),
                    help="Chroma persistent store directory")
    ap.add_argument("--collection", default=common.COLLECTION)
    args = ap.parse_args()

    prune(all=args.all, drug=args.drug, source=args.source, doc_type=args.doc_type,
          path=args.path, collection_name=args.collection)


if __name__ == "__main__":
    main()
