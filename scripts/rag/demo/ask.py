#!/usr/bin/env python3
"""
pharma_demo/ask.py — plain retrieval-augmented QA, without the tool-calling agent.

The simpler sibling of `pharma_demo.chat`: no SQL, no route, no number verification. It
does three things and shows its work for each:

  1. infer the drug — show the model the drugs in the index and ask which one the question
     is about (brand names and synonyms included, so "Samsca" → tolvaptan), then resolve
     the answer to its slug (`--drug` skips the inference)
  2. retrieve — hybrid search (vector + FTS5) over the chunk table, filtered to that drug
  3. answer — hand the top-k passages to the model as numbered context and ask for a
     grounded answer that cites them as [n]

Every step logs what it is doing and how long it took (`[ask +1.2s] ...`, on stderr), every
model call reports its token usage as it happens (`[tokens] stage/model: in=+N out=+M`),
and the run ends with the total, so the cost of inference + answer is visible per question.

Usage:
  python -m pharma_demo.ask "What is the clearance of tolvaptan in heart failure?"
  python -m pharma_demo.ask "volume of distribution in cirrhosis" --drug tolvaptan
  python -m pharma_demo.ask "absorption lag time" --drug ibuprofen --kind fulltext -k 12

Python:
  from pharma_demo.ask import ask
  out = ask("clearance of tolvaptan in cirrhosis")
  print(out["answer"]); print(out["drug"], len(out["hits"]), "chunks", out["tokens"])
"""
from __future__ import annotations

import argparse
import os
import re
import sqlite3
import sys
import time

from pharma_demo import data_dir
# Same model, host and window as the agent: the embedder shares the Ollama host, and
# agent.py explains why the window must stay small enough to leave it resident.
from pharma_demo.agent import DEFAULT_HOST, DEFAULT_MODEL, NUM_CTX
from pharma_demo.store import LOCKED_TEXT, Hit, Store


# Total characters of retrieved context handed to the model: ~3 chars per token, and the
# window must also hold the system prompt, the question and the answer.
MAX_CONTEXT_CHARS = NUM_CTX * 2

# A closed choice, not an open extraction. Asked to "extract the drug name", a model that
# follows instructions literally returns the brand it was given ("Samsca") and nothing in
# the demo can map that to tolvaptan — there is no synonym table here. Shown the seven
# drugs the index holds, every model tested maps brand, salt or synonym to the right one,
# and says NONE for a drug that is not there instead of guessing a neighbour.
_T0 = time.perf_counter()


def log(msg: str) -> None:
    """Progress line on stderr, stamped with seconds since the script started, so a slow
    step (model load, embedding, generation) is visible as it happens rather than after."""
    print(f"[ask +{time.perf_counter() - _T0:5.1f}s] {msg}", file=sys.stderr, flush=True)


_INFER_SYSTEM = (
    "You identify which drug a question is about. The question may name it by generic "
    "name, brand name, salt, or synonym. Choose from this list ONLY:\n  {names}\n"
    "Output ONLY the matching name from the list on one line, nothing else. "
    "If the question is about none of them, output exactly NONE."
)

_ANSWER_SYSTEM = (
    "You are a pharmacokinetics assistant. Answer the question using ONLY the numbered "
    "context passages provided. Cite the passages you use as [n] (their source paper is "
    "shown in each header). If the context does not contain the answer, say so plainly — "
    "do not invent values."
)


class LLM:
    """One Ollama chat model with per-call token accounting.

    Ollama reports exact prompt/completion token counts in every response; each call
    prints them as a greppable `[tokens]` line and adds them to `totals`.
    """

    def __init__(self, model: str = DEFAULT_MODEL, host: str = DEFAULT_HOST,
                 num_ctx: int = NUM_CTX, think: bool = False):
        import ollama
        self.client = ollama.Client(host=host)
        self.model, self.host, self.num_ctx, self.think = model, host, num_ctx, think
        self.totals = {"in": 0, "out": 0, "calls": 0}

    def complete(self, system: str, user: str, *, stage: str = "-") -> str:
        msgs = [{"role": "system", "content": system}, {"role": "user", "content": user}]
        opts = {"temperature": 0.0, "seed": 1, "num_ctx": self.num_ctx, "num_predict": 4096}
        log(f"{stage}: calling {self.model} ({len(system) + len(user):,} chars of prompt)")
        t0 = time.perf_counter()
        resp = self.client.chat(model=self.model, messages=msgs, think=self.think, options=opts)
        self._record(stage, resp)
        txt = (resp["message"].get("content") or "").strip()
        if not txt:                              # a thinking model sometimes burns the budget
            log(f"{stage}: empty reply — retrying with thinking off")
            resp = self.client.chat(model=self.model, messages=msgs, think=False, options=opts)
            self._record(stage, resp)
            txt = (resp["message"].get("content") or "").strip()
        log(f"{stage}: done in {time.perf_counter() - t0:.1f}s, {len(txt):,} chars back")
        return txt

    def _record(self, stage: str, resp) -> None:
        i, o = int(resp.get("prompt_eval_count") or 0), int(resp.get("eval_count") or 0)
        self.totals["in"] += i
        self.totals["out"] += o
        self.totals["calls"] += 1
        print(f"[tokens] {stage}/{self.model}: in=+{i} out=+{o}", file=sys.stderr, flush=True)


# ── drug resolution ───────────────────────────────────────────────────────────

def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", s.strip().lower()).strip("_")


def indexed_drugs(store: Store) -> dict[str, str]:
    """{slug: generic name} for every drug that has chunks — the only drugs a filter can hit."""
    slugs = [r[0] for r in store.conn.execute("SELECT DISTINCT drug_slug FROM chunk")]
    names = {}
    kb_db = data_dir() / "kb.sqlite"
    if kb_db.exists():
        kb = sqlite3.connect(kb_db)
        names = dict(kb.execute("SELECT slug, generic_name FROM drug"))
        kb.close()
    return {s: names.get(s, s.removeprefix("drug_").replace("_", " ")) for s in slugs}


def resolve_drug(name: str, store: Store) -> str | None:
    """Map a drug name to an indexed slug: exact slug/name match, then a unique prefix or
    containment match (so 'ibuprofen sodium' and 'semaglutid' still resolve). None if the
    name matches nothing or is ambiguous."""
    key = _norm(name)
    if not key:
        return None
    drugs = indexed_drugs(store)
    for slug, generic in drugs.items():
        if key in (slug, _norm(generic), slug.removeprefix("drug_")):
            return slug
    loose = [s for s, g in drugs.items()
             if key.startswith(_norm(g)) or _norm(g).startswith(key) or key in _norm(g)]
    return loose[0] if len(loose) == 1 else None


def infer_drug(prompt: str, llm: LLM, store: Store) -> tuple[str | None, str | None]:
    """Ask the model which of the indexed drugs the prompt is about, and resolve its
    answer to a slug. Returns (slug, name-as-inferred); slug is None when unresolvable."""
    names = ", ".join(sorted(indexed_drugs(store).values()))
    log(f"infer: which of {names} is the question about?")
    resp = llm.complete(_INFER_SYSTEM.format(names=names), prompt, stage="infer")
    name = resp.splitlines()[0].strip().strip("\"'.,") if resp else ""
    if not name or name.upper() == "NONE":
        return None, None
    return resolve_drug(name, store), name


# ── retrieval + answer ────────────────────────────────────────────────────────

def _kinds(hits: list[Hit]) -> str:
    counts: dict[str, int] = {}
    for h in hits:
        counts[h.kind] = counts.get(h.kind, 0) + 1
    return ", ".join(f"{n} {k}" for k, n in sorted(counts.items(), key=lambda kv: -kv[1]))


def _build_context(hits: list[Hit]) -> str:
    """Numbered passages for the model. A locked hit (not openly licensed, no key) keeps
    its number and citation so the answer can still point at the paper, but carries no
    text — the model is told so rather than handed an empty passage."""
    blocks, used = [], 0
    for n, h in enumerate(hits, 1):
        body = LOCKED_TEXT if h.locked else h.text.strip()
        block = f"[{n}] {h.cite}\n{body}"
        if used + len(block) > MAX_CONTEXT_CHARS and blocks:
            break
        blocks.append(block)
        used += len(block)
    return "\n\n".join(blocks)


def ask(prompt: str, *, drug: str | None = None, k: int = 8, kind: str | None = None,
        model: str = DEFAULT_MODEL, host: str = DEFAULT_HOST, llm: LLM | None = None,
        store: Store | None = None) -> dict:
    """Answer *prompt* with RAG over the chunk index.

    If *drug* is None it is inferred from the prompt (and used as a retrieval filter when
    it resolves to an indexed drug). Returns {"answer", "drug", "inferred", "hits", "tokens"}.
    """
    llm = llm or LLM(model=model, host=host)
    if store is None:
        log("store: loading chunk table + vectors")
        store = Store()
        log(f"store: {store.n:,} chunks, {len(indexed_drugs(store))} drugs indexed")
    inferred = None
    if drug:
        slug = resolve_drug(drug, store)
        if slug is None:
            log(f"drug: {drug!r} is not an indexed drug — querying all drugs")
        else:
            log(f"drug: --drug {drug!r} → {slug}")
        drug = slug
    else:
        drug, inferred = infer_drug(prompt, llm, store)
        if inferred and drug is None:
            log(f"drug: model inferred {inferred!r}, not in the index — querying all drugs")
        elif inferred:
            log(f"drug: model inferred {inferred!r} → {drug}")
        else:
            log("drug: model found no drug in the question — querying all drugs")

    where = f"drug={drug}" if drug else "all drugs"
    where += f", kind={kind}" if kind else ""
    log(f"retrieve: embedding the question + hybrid search ({where}, top {k})")
    t0 = time.perf_counter()
    hits = store.search(prompt, drug=drug, kind=kind, k=k)
    if not hits and drug:
        log(f"retrieve: nothing for {drug!r} — retrying without drug filter")
        drug = None
        hits = store.search(prompt, kind=kind, k=k)
    n_locked = sum(h.locked for h in hits)
    log(f"retrieve: {len(hits)} hits in {time.perf_counter() - t0:.1f}s"
        + (f" — {_kinds(hits)}" if hits else "")
        + (f"; {n_locked} locked (no PHARMA_DEMO_KEY)" if n_locked else ""))
    if not hits:
        return {"answer": "No relevant context found in the index for this question.",
                "drug": drug, "inferred": inferred, "hits": [], "tokens": dict(llm.totals)}

    context = _build_context(hits)
    n_used = context.count("\n[") + 1
    log(f"context: {n_used} of {len(hits)} passages fit the {MAX_CONTEXT_CHARS:,}-char "
        f"budget ({len(context):,} chars)")
    user = (f"Question: {prompt}\n\n=== CONTEXT PASSAGES ===\n{context}\n=== END ===\n\n"
            f"Answer the question using only the passages above, citing them as [n].")
    answer = llm.complete(_ANSWER_SYSTEM, user, stage="answer")
    t = llm.totals
    log(f"done: {t['calls']} model calls, {t['in'] + t['out']:,} tokens")
    return {"answer": answer, "drug": drug, "inferred": inferred, "hits": hits,
            "tokens": dict(llm.totals)}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("prompt", help="the question to answer")
    ap.add_argument("--drug", metavar="NAME",
                    help="filter retrieval to this drug (inferred from the prompt if omitted)")
    ap.add_argument("--kind", choices=["abstract", "fulltext", "table", "caption", "chart",
                                       "record", "verdict"],
                    help="restrict retrieval to one chunk kind")
    ap.add_argument("-k", "--top-k", type=int, default=8, help="chunks retrieved (default 8)")
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--host", default=DEFAULT_HOST)
    ap.add_argument("--num-ctx", type=int, default=NUM_CTX)
    ap.add_argument("--think", action="store_true", help="let a thinking model reason first")
    args = ap.parse_args()

    llm = LLM(model=args.model, host=args.host, num_ctx=args.num_ctx, think=args.think)
    print(f"model {args.model} on {args.host}", file=sys.stderr)
    out = ask(args.prompt, drug=args.drug, k=args.top_k, kind=args.kind, llm=llm)

    print("\n=== DRUG ===")
    if out["inferred"]:
        print(f"inferred {out['inferred']!r} → {out['drug'] or 'not in index (unfiltered)'}")
    else:
        print(out["drug"] or "(unfiltered)")
    print("\n=== ANSWER ===")
    print(out["answer"])
    if out["hits"]:
        print("\n=== SOURCES ===")
        for n, h in enumerate(out["hits"], 1):
            print(f"  [{n}] {h.cite}  score={h.score:.4f}")
    t = out["tokens"]
    print(f"\n=== TOKENS ===\n{t['calls']} call(s): in={t['in']} out={t['out']} total={t['in'] + t['out']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
