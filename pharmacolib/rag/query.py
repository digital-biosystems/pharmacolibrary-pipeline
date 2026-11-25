#!/usr/bin/env python3
"""
rag/query.py — query the drug-document RAG vector index.

Embeds the query with the same Ollama embedding model used to build the index and
returns the nearest chunks from the Chroma collection, optionally filtered by drug,
ATC code or document type. Intended as the retrieval half of a RAG pipeline (feed
the returned chunks as context to an LLM).

Usage (CLI):
  python -m pharmacolib.rag.query "clearance of tolvaptan in heart failure"
  python -m pharmacolib.rag.query "volume of distribution" --drug tolvaptan -k 8
  python -m pharmacolib.rag.query "absorption half-life" --doc-type fulltext

Usage (Python / notebook):
  from pharmacolib.rag.query import query
  hits = query("clearance in cirrhosis", drug="tolvaptan", k=5)
  for h in hits:
      print(h["metadata"]["source_paper"], h["distance"], h["document"][:200])
"""

from __future__ import annotations

import argparse

from pharmacolib.rag import common


def query(
    text: str,
    drug: str | None = None,
    atc: str | None = None,
    doc_type: str | None = None,
    k: int = 5,
    embed_model: str = common.DEFAULT_EMBED_MODEL,
    ollama_url: str = common.DEFAULT_OLLAMA_URL,
    path=common.VECTORSTORE_DIR,
    collection_name: str = common.COLLECTION,
) -> list[dict]:
    """Return the top-*k* chunks for *text*, each as
    {"id","document","metadata","distance"}, nearest first.

    drug / atc / doc_type apply Chroma metadata filters (combined with AND).
    """
    collection = common.get_collection(path=path, name=collection_name, create=False)

    clauses = []
    if drug:
        clauses.append({"drug": drug})
    if atc:
        clauses.append({"atc": atc})
    if doc_type:
        clauses.append({"doc_type": doc_type})
    where = None if not clauses else (clauses[0] if len(clauses) == 1 else {"$and": clauses})

    embedding = common.embed_texts([text], model=embed_model, ollama_url=ollama_url)[0]
    res = collection.query(query_embeddings=[embedding], n_results=k, where=where,
                           include=["documents", "metadatas", "distances"])

    ids = (res.get("ids") or [[]])[0]
    docs = (res.get("documents") or [[]])[0]
    metas = (res.get("metadatas") or [[]])[0]
    dists = (res.get("distances") or [[]])[0]
    return [
        {"id": i, "document": d, "metadata": m, "distance": dist}
        for i, d, m, dist in zip(ids, docs, metas, dists)
    ]


def query_names(
    text: str,
    k: int = 5,
    embed_model: str = common.DEFAULT_EMBED_MODEL,
    ollama_url: str = common.DEFAULT_OLLAMA_URL,
    path=common.VECTORSTORE_DIR,
    names_collection: str = common.NAMES_COLLECTION,
) -> list[dict]:
    """Return the top-*k* drug-name records nearest to *text* from NAMES_COLLECTION.

    Each hit: {"id"(slug),"drug","generic_name","names"(the generic|synonym|brand
    document),"distance"}. Use this to look up which drug a synonym/brand belongs to
    and to see all known names/synonyms for the matched drug(s).
    """
    collection = common.get_collection(path=path, name=names_collection, create=False)
    embedding = common.embed_texts([text], model=embed_model, ollama_url=ollama_url)[0]
    res = collection.query(query_embeddings=[embedding], n_results=k,
                           include=["documents", "metadatas", "distances"])

    ids = (res.get("ids") or [[]])[0]
    docs = (res.get("documents") or [[]])[0]
    metas = (res.get("metadatas") or [[]])[0]
    dists = (res.get("distances") or [[]])[0]
    return [
        {"id": i, "drug": (m or {}).get("drug", i),
         "generic_name": (m or {}).get("generic_name", ""),
         "names": d, "distance": dist}
        for i, d, m, dist in zip(ids, docs, metas, dists)
    ]


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("text", help="the query text")
    ap.add_argument("--names", action="store_true",
                    help="query the drug-name/synonym collection instead of drug_docs "
                         "(returns matching drugs + their known synonyms/brands)")
    ap.add_argument("--drug", metavar="NAME", help="filter to this drug")
    ap.add_argument("--atc", metavar="CODE", help="filter to this ATC code")
    ap.add_argument("--doc-type", choices=["abstract", "fulltext", "table", "pk_record"],
                    help="filter to this document type")
    ap.add_argument("-k", "--top-k", type=int, default=5, help="number of chunks (default 5)")
    ap.add_argument("--preview", type=int, default=0, metavar="CHARS",
                    help="truncate each printed chunk to CHARS (0 = full chunk, default)")
    ap.add_argument("--embed-model", default=common.DEFAULT_EMBED_MODEL)
    ap.add_argument("--ollama-url", default=common.DEFAULT_OLLAMA_URL)
    ap.add_argument("--path", default=str(common.VECTORSTORE_DIR))
    ap.add_argument("--collection", default=common.COLLECTION)
    ap.add_argument("--names-collection", default=common.NAMES_COLLECTION)
    args = ap.parse_args()

    if args.names:
        hits = query_names(
            args.text, k=args.top_k, embed_model=args.embed_model,
            ollama_url=args.ollama_url, path=args.path,
            names_collection=args.names_collection,
        )
        if not hits:
            print("No matches.")
            return
        for h in hits:
            print(f"\n[{h['distance']:.3f}] {h['drug']}  (generic: {h['generic_name']})")
            print(f"  names: {h['names']}")
        return

    hits = query(
        args.text, drug=args.drug, atc=args.atc, doc_type=args.doc_type, k=args.top_k,
        embed_model=args.embed_model, ollama_url=args.ollama_url,
        path=args.path, collection_name=args.collection,
    )
    if not hits:
        print("No matches.")
        return
    for h in hits:
        m = h["metadata"]
        doc = h["document"].strip()
        body = doc if args.preview <= 0 else doc[:args.preview]
        print(f"\n[{h['distance']:.3f}] {m.get('drug')} / {m.get('source_paper')} "
              f"({m.get('doc_type')})  {len(doc.split())} words, {len(doc)} chars")
        print(f"  {body}")


if __name__ == "__main__":
    main()
