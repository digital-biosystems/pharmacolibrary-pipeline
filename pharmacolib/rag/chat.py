#!/usr/bin/env python3
"""
rag/chat.py — the demo: ask the knowledge base a question, in a terminal.

    python -m pharmacolib.rag.chat                       # interactive
    python -m pharmacolib.rag.chat --ask "why do metformin CL/F values disagree?"
    python -m pharmacolib.rag.chat --demo                # the eight use cases

WHAT THE DEMO IS ACTUALLY DEMONSTRATING

Not that a model can write fluent pharmacology — it can, with or without this corpus. What
is being shown is that every answer carries its route, its citations, the figures behind it
and the SQL rows each number came from, so a reader can check it without trusting anyone.
That is why --demo prints the route for every question rather than just the prose: the
workflow IS the result.

The eight questions are the use cases this was designed around, in order:

  1 provenance          where a specific extracted value came from
  2 disagreement        why two papers report different values for the same parameter
  3 methods             model structure across papers, which lives only in prose
  4 curation triage     why a paper was screened out
  5 model brief         a parameter set with a citation for each
  6 cross-drug          how a drug class differs
  7 pipeline gaps       papers whose values the pipeline never captured
  8 pgx                 gene-parameter links, guideline against literature
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

import argparse
import json
import sys
import time
from pathlib import Path

from pharmacolib.rag.agent import Agent, render

DEFAULT_MODEL = "qwen3.8:27b-mtp-q8_0"
DEFAULT_HOST = ollama_host()

DEMO = [
    ("provenance",
     "Where does the tolvaptan clearance value come from, which papers report it, "
     "and how was it linked?"),
    ("disagreement",
     "Metformin's apparent clearance values disagree by a large factor across papers. "
     "Show the extreme values and explain what differs between those studies."),
    ("methods",
     "Which absorption model structures do the allopurinol population PK papers use, "
     "and did any of them use a lag time or transit compartments?"),
    ("triage",
     "Which amoxicillin papers were judged not relevant for popPK extraction, and why?"),
    ("model brief",
     "Give me the parameters needed for a one-compartment oral model of allopurinol, "
     "with the paper behind each value and whether it was read from that paper or "
     "borrowed from a review."),
    ("cross-drug",
     "How do the extracted popPK records for semaglutide and metformin differ in "
     "model topology and population?"),
    ("pipeline gap",
     "Are there clopidogrel papers whose screening verdict says they report PK "
     "parameters but which have no extracted parameters in the database?"),
    ("pgx",
     "What does the knowledge base hold on CYP2C19 and clopidogrel: which parameter is "
     "affected, and what do the papers say about the loss-of-function alleles?"),
]

BANNER = """\
pharmacolibrary RAG — ask about the extracted knowledge base.
  numbers come from SQL, prose and citations from the papers.
  :q to quit, :demo to run the eight use cases, :model <name> to switch model.
"""


def run_one(agent: Agent, question: str, *, label: str = "", show_sql: bool = True) -> dict:
    head = f"[{label}] " if label else ""
    print(f"\n\033[1m{head}{question}\033[0m", flush=True)
    try:
        out = agent.ask(question)
    except Exception as e:
        print(f"  failed: {type(e).__name__}: {e}")
        return {"question": question, "label": label, "error": str(e)}
    print(render(out, show_sql=show_sql))
    out["label"] = label
    return out


def demo(agent: Agent, *, out_path: Path | None = None, show_sql: bool = True) -> list[dict]:
    results = []
    t0 = time.perf_counter()
    for label, question in DEMO:
        print("\n" + "─" * 96)
        results.append(run_one(agent, question, label=label, show_sql=show_sql))

    print("\n" + "═" * 96)
    print(f"{'use case':16s} {'steps':>5} {'sec':>6} {'cites':>6} {'sql rows':>9}  unverified")
    for r in results:
        if r.get("error"):
            print(f"{r['label']:16s} {'—':>5} {'—':>6} {'—':>6} {'—':>9}  {r['error'][:40]}")
            continue
        rows = sum(len(b["rows"]) for b in r["sql_rows"])
        flag = ", ".join(r["unverified"]) if r["unverified"] else "-"
        if r.get("error"):                     # a failed turn is not a shorter answer
            flag = f"FAILED: {r['error'][:46]}"
        print(f"{r['label']:16s} {r['steps']:5d} {r['seconds']:6.1f} "
              f"{len(r['citations']):6d} {rows:9d}  {flag}")
    print(f"\ntotal {time.perf_counter() - t0:.0f}s over {len(results)} questions")

    if out_path:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(results, default=str, indent=2) + "\n")
        print(f"transcript -> {out_path}")
    return results


def repl(agent: Agent) -> None:
    print(BANNER)
    while True:
        try:
            q = input("\033[1m> \033[0m").strip()
        except (EOFError, KeyboardInterrupt):
            print()
            return
        if not q:
            continue
        if q in (":q", ":quit", "exit"):
            return
        if q == ":demo":
            demo(agent)
            continue
        if q.startswith(":model "):
            agent.model = q.split(None, 1)[1].strip()
            print(f"  model -> {agent.model}")
            continue
        run_one(agent, q)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ask", help="one question, then exit")
    ap.add_argument("--demo", action="store_true", help="run the eight use cases")
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--host", default=DEFAULT_HOST)
    ap.add_argument("--max-steps", type=int, default=10)
    ap.add_argument("--num-ctx", type=int, default=8192)
    ap.add_argument("--no-sql", action="store_true", help="hide the backing SQL rows")
    ap.add_argument("--verbose", action="store_true", help="print each tool call as it runs")
    ap.add_argument("--out", help="write the demo transcript here as JSON")
    args = ap.parse_args()

    agent = Agent(model=args.model, host=args.host, max_steps=args.max_steps,
                  num_ctx=args.num_ctx, verbose=args.verbose)
    print(f"model {args.model} on {args.host}", file=sys.stderr)

    if args.demo:
        demo(agent, out_path=Path(args.out) if args.out else None, show_sql=not args.no_sql)
    elif args.ask:
        run_one(agent, args.ask, show_sql=not args.no_sql)
    else:
        repl(agent)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
