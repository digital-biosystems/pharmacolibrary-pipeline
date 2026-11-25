#!/usr/bin/env python3
"""
rag/build.py — build/refresh the drug-document RAG vector index.

For each drug in a source set it gathers the indexable documents (abstracts, GROBID
full text, extracted tables, PK-record notes), chunks them, embeds the chunks with
an Ollama embedding model, and upserts them into the persistent Chroma collection at
knowledgebase/.chroma/. Chunk ids are stable ({drug}::{stem}::{doc_type}::{idx}) so
re-runs upsert in place — the build is idempotent, like build_kb / the extract steps.

The drug set is resolved by pharmacolib.paths.resolve_source_dirs, so 'dbs'
tracks the configured drugs-of-interest list (paths.DRUGS_OF_INTEREST).

Usage (CLI):
  python -m pharmacolib.rag.build --source dbs
  python -m pharmacolib.rag.build --source all --limit 100
  python -m pharmacolib.rag.build --drug tolvaptan --embed-model Tutorify/jina-embeddings-v5-omni-small-retrieval:F16

Usage (Python / notebook):
  from pharmacolib.rag.build import build_index
  build_index(source="dbs")
"""

from __future__ import annotations

import argparse
import os
import time

from pharmacolib import paths
from pharmacolib.rag import common


def index_drug(drug_dir, collection, *, embed_model: str, ollama_url: str,
               batch: int = 64) -> int:
    """Gather, chunk, embed and upsert one drug's documents. Returns chunk count."""
    docs = common.gather_documents(drug_dir)
    ids, texts, metas = [], [], []
    # Several documents can share the same (source_paper, doc_type) — e.g. one paper
    # yields many pk_record entries (one per population/model) and several tables.
    # Use a running index per (source_paper, doc_type) so chunk ids stay unique across
    # all of them (a per-document index restarting at 0 collides).
    seq: dict[tuple[str, str], int] = {}
    for d in docs:
        for chunk in common.chunks_for(d):
            i = seq.get((d.source_paper, d.doc_type), 0)
            seq[(d.source_paper, d.doc_type)] = i + 1
            ids.append(common.chunk_id(d.drug, d.source_paper, d.doc_type, i))
            texts.append(chunk)
            metas.append({"drug": d.drug, "atc": d.atc, "doc_type": d.doc_type,
                          "source_paper": d.source_paper, "chunk": i})
    if not ids:
        return 0

    for s in range(0, len(ids), batch):
        sl = slice(s, s + batch)
        embeddings = common.embed_texts(texts[sl], model=embed_model, ollama_url=ollama_url)
        collection.upsert(ids=ids[sl], documents=texts[sl],
                          metadatas=metas[sl], embeddings=embeddings)
    return len(ids)


def build_index(
    source: str = "dbs",
    drug: str | None = None,
    limit: int = 0,
    embed_model: str = common.DEFAULT_EMBED_MODEL,
    ollama_url: str = common.DEFAULT_OLLAMA_URL,
    path=common.VECTORSTORE_DIR,
    collection_name: str = common.COLLECTION,
    reset: bool = False,
) -> dict:
    """Build/refresh the RAG index for a source set (or a single --drug).

    reset=True erases the whole collection first (full rebuild).
    Returns {"drugs","indexed","chunks","errors"}.
    """
    dirs = [paths.find_drug_dir(drug)] if drug else paths.resolve_source_dirs(source)
    total = len(dirs)
    if reset:
        if common.delete_collection(path=path, name=collection_name):
            print(f"reset: erased collection {collection_name!r}")
    collection = common.get_collection(path=path, name=collection_name, create=True)

    print(f"Source: {drug or source}  ({total} drug(s))  embed-model={embed_model}\n"
          f"Vector store: {path}  collection: {collection_name}")

    stats = {"drugs": total, "indexed": 0, "chunks": 0, "errors": 0}
    t0 = time.monotonic()
    for i, d in enumerate(dirs, 1):
        if limit and stats["indexed"] >= limit:
            print(f"\nlimit {limit} reached, stopping.")
            break
        name = d.name[5:] if d.name.startswith("drug_") else d.name
        try:
            n = index_drug(d, collection, embed_model=embed_model, ollama_url=ollama_url)
            stats["indexed"] += 1
            stats["chunks"] += n
            print(f"  [{i}/{total}] {name:<40} {n} chunk(s)", flush=True)
        except Exception as exc:
            print(f"  [ERROR] {name}: {exc}", flush=True)
            stats["errors"] += 1

    elapsed = time.monotonic() - t0
    print(f"\nFinished in {elapsed/60:.1f}min — indexed={stats['indexed']}  "
          f"chunks={stats['chunks']}  errors={stats['errors']}  "
          f"collection size≈{collection.count()}")
    return stats


def build_names(
    embed_model: str = common.DEFAULT_EMBED_MODEL,
    ollama_url: str = common.DEFAULT_OLLAMA_URL,
    path=common.VECTORSTORE_DIR,
    collection_name: str = common.NAMES_COLLECTION,
    reset: bool = False,
    batch: int = 256,
) -> dict:
    """Build/refresh the drug-name resolution collection (one record per drug: generic
    name + synonyms + brands). Always spans ALL drugs so any drug is resolvable.

    Returns {"drugs"}.
    """
    if reset and common.delete_collection(path=path, name=collection_name):
        print(f"reset: erased collection {collection_name!r}")
    collection = common.get_collection(path=path, name=collection_name, create=True)

    ids, texts, metas = [], [], []
    for slug, generic, names_text in common.iter_drug_name_records():
        ids.append(slug)
        texts.append(names_text)
        metas.append({"drug": slug, "generic_name": generic})

    print(f"Building name index: {len(ids)} drug(s)  embed-model={embed_model}\n"
          f"Vector store: {path}  collection: {collection_name}")
    # Exact synonym/brand -> slug map (primary resolver; written first so it works even
    # if the embedding step below cannot reach the embed host).
    smap = common.build_synonym_map(path=path)
    print(f"  wrote {common.SYNONYMS_FILENAME} ({len(smap)} name(s))")
    for s in range(0, len(ids), batch):
        sl = slice(s, s + batch)
        embeddings = common.embed_texts(texts[sl], model=embed_model, ollama_url=ollama_url)
        collection.upsert(ids=ids[sl], documents=texts[sl],
                          metadatas=metas[sl], embeddings=embeddings)
        print(f"  {min(s + batch, len(ids))}/{len(ids)} ...", flush=True)
    print(f"Done — name collection size≈{collection.count()}")
    return {"drugs": len(ids)}


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--source", choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "atc", "combinations"],
                    default="dbs", help="Which drug set to index (default: dbs)")
    ap.add_argument("--drug", metavar="NAME", help="Index only drug_{NAME} (overrides --source)")
    ap.add_argument("--limit", type=int, default=0, metavar="N",
                    help="Stop after N drugs indexed (0 = all)")
    ap.add_argument("--embed-model", default=common.DEFAULT_EMBED_MODEL,
                    help=f"Ollama embedding model (default: {common.DEFAULT_EMBED_MODEL})")
    ap.add_argument("--ollama-url", default=common.DEFAULT_OLLAMA_URL)
    ap.add_argument("--path", default=str(common.VECTORSTORE_DIR),
                    help="Chroma persistent store directory")
    ap.add_argument("--collection", default=common.COLLECTION)
    ap.add_argument("--reset", action="store_true",
                    help="erase the whole collection before building (full rebuild)")
    ap.add_argument("--names", action="store_true",
                    help="build the drug-name resolution collection (name+synonyms+brands "
                         "for every drug) instead of the document index")
    args = ap.parse_args()

    if args.names:
        build_names(embed_model=args.embed_model, ollama_url=args.ollama_url,
                    path=args.path, reset=args.reset)
        return

    build_index(
        source=args.source, drug=args.drug, limit=args.limit,
        embed_model=args.embed_model, ollama_url=args.ollama_url,
        path=args.path, collection_name=args.collection, reset=args.reset,
    )


if __name__ == "__main__":
    main()
