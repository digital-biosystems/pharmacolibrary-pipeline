#!/usr/bin/env python3
"""
rag/ask.py — full RAG question-answering over the drug-document index.

Pipeline:
  1. resolve the drug — use --drug if given, otherwise ask the LLM to extract a drug
     name from the prompt and resolve it to an indexed drug (paths.find_drug_dir_fuzzy).
  2. retrieve — embed the prompt and pull the top-k chunks from Chroma, filtered to
     that drug when one was resolved (rag.query.query).
  3. answer — feed the retrieved chunks as context to the LLM (pk.agent backends) and
     return a grounded answer that cites the source papers.

Usage (CLI):
  python -m pharmacolib.rag.ask "What is the clearance of tolvaptan in heart failure?"
  python -m pharmacolib.rag.ask "volume of distribution in cirrhosis" --drug tolvaptan
  python -m pharmacolib.rag.ask "absorption half-life" --drug ibuprofen --backend claudecli

Usage (Python / notebook):
  from pharmacolib.rag.ask import ask
  out = ask("clearance of tolvaptan in cirrhosis")
  print(out["answer"]); print(out["drug"], len(out["hits"]), "chunks")
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import os

from pharmacolib import paths
from pharmacolib.pk.agent import DEFAULT_MODELS, make_backend
from pharmacolib.rag import common
from pharmacolib.rag.query import query

# Total characters of retrieved context handed to the LLM (cap so a few large
# fulltext chunks don't blow the model's window; the embedding model's 32k context
# does not bound the LLM's).
MAX_CONTEXT_CHARS = 24000

_INFER_SYSTEM = (
    "You extract the single drug or generic substance name a question is about. "
    "Output ONLY that name on one line, nothing else. If the question names no drug, "
    "output exactly NONE."
)

_ANSWER_SYSTEM = (
    "You are a pharmacokinetics assistant. Answer the question using ONLY the numbered "
    "context passages provided. Cite the passages you use as [n] (their source paper is "
    "shown in each header). If the context does not contain the answer, say so plainly — "
    "do not invent values."
)


def infer_drug(prompt: str, backend_obj, *, embed_model: str, embed_ollama_url: str,
               path, names_collection: str) -> str | None:
    """Ask the LLM for the drug the prompt is about; resolve it to an indexed drug
    slug via common.resolve_drug (exact/Latin fuzzy first, then the drug_names
    embedding collection — so synonyms/brands resolve). Returns None if unresolvable."""
    resp = (backend_obj.complete(_INFER_SYSTEM, prompt) or "").strip()
    name = resp.splitlines()[0].strip().strip("\"'.,") if resp else ""
    if not name or name.upper() == "NONE":
        return None
    slug = common.resolve_drug(name, path=path, names_collection=names_collection,
                               embed_model=embed_model, ollama_url=embed_ollama_url)
    if slug is None:
        print(f"[ask] inferred drug {name!r} not resolvable — querying unfiltered")
    return slug


def _build_context(hits: list[dict]) -> str:
    blocks, used = [], 0
    for n, h in enumerate(hits, 1):
        m = h.get("metadata") or {}
        head = f"[{n}] {m.get('drug')} / {m.get('source_paper')} ({m.get('doc_type')})"
        body = (h.get("document") or "").strip()
        block = f"{head}\n{body}"
        if used + len(block) > MAX_CONTEXT_CHARS and blocks:
            break
        blocks.append(block)
        used += len(block)
    return "\n\n".join(blocks)


def ask(
    prompt: str,
    drug: str | None = None,
    k: int = 8,
    backend: str = DEFAULT_BACKEND,
    model: str | None = None,
    ollama_url: str = ollama_host(),
    embed_model: str = common.DEFAULT_EMBED_MODEL,
    embed_ollama_url: str = common.DEFAULT_OLLAMA_URL,
    doc_type: str | None = None,
    path=common.VECTORSTORE_DIR,
    collection_name: str = common.COLLECTION,
    names_collection: str = common.NAMES_COLLECTION,
) -> dict:
    """Answer *prompt* with RAG over the drug-document index.

    If *drug* is None it is inferred from the prompt via the LLM and used as a
    retrieval filter (unfiltered if it can't be resolved). Returns
    {"answer","drug","hits"}.
    """
    model_id = model or DEFAULT_MODELS[backend]
    backend_obj = make_backend(backend, model_id, ollama_url)

    if not drug:
        drug = infer_drug(prompt, backend_obj, embed_model=embed_model,
                          embed_ollama_url=embed_ollama_url, path=path,
                          names_collection=names_collection)
        print(f"[ask] inferred drug: {drug or '(none — querying all drugs)'}")
    else:
        drug = common.resolve_drug(drug, path=path, names_collection=names_collection,
                                   embed_model=embed_model, ollama_url=embed_ollama_url) or drug

    hits = query(prompt, drug=drug, doc_type=doc_type, k=k,
                 embed_model=embed_model, ollama_url=embed_ollama_url,
                 path=path, collection_name=collection_name)
    # If the resolved drug has no documents indexed, the drug filter yields nothing —
    # retry unfiltered so the question is still answered from whatever IS indexed.
    if not hits and drug:
        print(f"[ask] no documents indexed for {drug!r} — retrying without drug filter")
        drug = None
        hits = query(prompt, drug=None, doc_type=doc_type, k=k,
                     embed_model=embed_model, ollama_url=embed_ollama_url,
                     path=path, collection_name=collection_name)
    if not hits:
        return {"answer": "No relevant context found in the index for this question.",
                "drug": drug, "hits": []}

    context = _build_context(hits)
    user = (f"Question: {prompt}\n\n=== CONTEXT PASSAGES ===\n{context}\n=== END ===\n\n"
            f"Answer the question using only the passages above, citing them as [n].")
    answer = backend_obj.complete(_ANSWER_SYSTEM, user)
    return {"answer": answer, "drug": drug, "hits": hits}


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("prompt", help="the question to answer")
    ap.add_argument("--drug", metavar="NAME",
                    help="filter retrieval to this drug (inferred from the prompt if omitted)")
    ap.add_argument("--doc-type", choices=["abstract", "fulltext", "table", "pk_record"],
                    help="restrict retrieval to one document type")
    ap.add_argument("-k", "--top-k", type=int, default=8, help="chunks retrieved (default 8)")
    # LLM backend (answer + drug inference):
    ap.add_argument("--backend", choices=["ollama", "local", "openai", "einfracz", "anthropic", "claudecli"], default=DEFAULT_BACKEND)
    ap.add_argument("--model", help="LLM model id (backend default if omitted)")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    # embedding (retrieval) — must match what built the index:
    ap.add_argument("--embed-model", default=common.DEFAULT_EMBED_MODEL)
    ap.add_argument("--embed-ollama-url", default=common.DEFAULT_OLLAMA_URL)
    ap.add_argument("--path", default=str(common.VECTORSTORE_DIR))
    ap.add_argument("--collection", default=common.COLLECTION)
    args = ap.parse_args()

    out = ask(
        args.prompt, drug=args.drug, doc_type=args.doc_type, k=args.top_k,
        backend=args.backend, model=args.model, ollama_url=args.ollama_url,
        embed_model=args.embed_model, embed_ollama_url=args.embed_ollama_url,
        path=args.path, collection_name=args.collection,
    )

    print("\n=== ANSWER ===")
    print(out["answer"])
    if out["hits"]:
        print("\n=== SOURCES ===")
        for n, h in enumerate(out["hits"], 1):
            m = h.get("metadata") or {}
            print(f"  [{n}] {m.get('drug')} / {m.get('source_paper')} "
                  f"({m.get('doc_type')})  dist={h.get('distance'):.3f}")


if __name__ == "__main__":
    main()
