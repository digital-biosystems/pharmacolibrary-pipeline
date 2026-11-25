#!/usr/bin/env python3
"""
rag/agent.py — the SQL + retrieval loop that answers a question.

A plain tool-calling loop against Ollama. No framework: the whole control flow is "call the
model, run whatever tools it asked for, hand back the results, repeat until it stops asking",
which is thirty lines and debuggable, and the interesting part of this system is the corpus
and the invariant rather than the orchestration.

THE INVARIANT, AND HOW IT IS CHECKED

Numbers come from `sql`; retrieval supplies prose, citations and figures. The prompt says so,
but a prompt is a request, not a guarantee — so the answer is scanned afterwards for decimal
numbers that appear in no SQL result. Anything unaccounted for is reported as `unverified`
rather than quietly shipped. Decimals specifically: they are what PK values look like, while
integers are years, counts and sample sizes that legitimately come from prose.

That check is advisory by design. It cannot prove an answer right — a model can quote a real
number in a wrong context — but it catches the failure that matters here, a plausible value
that exists nowhere in the extraction.

    python -m pharmacolib.rag.agent "why do metformin CL/F values disagree?"
    python -m pharmacolib.rag.agent "where does tolvaptan CL come from?" --show-route
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

import argparse
import json
import re
import time

from pharmacolib.rag import tools as tools_mod
from pharmacolib.rag.tools import Tools, as_text

DEFAULT_HOST = ollama_host()
# qwen emits tool calls as clean JSON; gpt-oss interleaves reasoning and trips
# ollama's parser, which is a server-side 500 rather than something to parse around.
DEFAULT_MODEL = "qwen3.5:9b"
# 10, not 8: the multi-paper comparison questions legitimately need a query, a correction,
# two searches and a summary, and hitting the ceiling costs the whole answer.
MAX_STEPS = 10
# Ollama defaults to a small context window unless the model file says otherwise, and a
# single search turn is several thousand characters of paper text — too small and the run
# dies with "input exceeds maximum context length" partway through an investigation.
#
# But too LARGE fails the same way from the other side: the KV cache for a big window pushes
# the embedding model off the same host, and the next search dies reloading it. 8192 holds a
# system prompt, a question and four trimmed tool results, and leaves the embedder resident.
NUM_CTX = 8192

SYSTEM = """\
You answer questions about a pharmacokinetics knowledge base built from published papers.

You have two tools:
  sql(query)    — the extracted knowledge base. THE ONLY place numbers may come from.
  search(query, drug, kind, k) — passages from the papers: full text, tables, figure
                  captions, chart descriptions, extracted-record cards, screening verdicts.

Rules:
1. Any numeric value you state — a parameter estimate, a count, a ratio — must have come
   from a sql result in this conversation. Never quote a number out of a search passage.
   If sql returns nothing for it, say the knowledge base does not hold that value.
2. Use search to explain, to describe study methods and model structure, and to say where
   something is stated. Cite passages as drug/Paper_Year.
3. Prefer one good query over many. If a sql query errors, read the message and fix it.
4. Answer in a few sentences. No preamble, no restating the question. If the evidence is
   thin or the two sources disagree, say so plainly.
"""


def _tool_calls(message) -> list[tuple[str, dict]]:
    """Normalise ollama's tool-call shape, which differs between client versions."""
    raw = getattr(message, "tool_calls", None) or (
        message.get("tool_calls") if isinstance(message, dict) else None) or []
    out = []
    for tc in raw:
        fn = getattr(tc, "function", None) or (tc.get("function") if isinstance(tc, dict) else {})
        name = getattr(fn, "name", None) or (fn.get("name") if isinstance(fn, dict) else None)
        args = getattr(fn, "arguments", None) or (
            fn.get("arguments") if isinstance(fn, dict) else {})
        if isinstance(args, str):
            try:
                args = json.loads(args)
            except json.JSONDecodeError:
                args = {"query": args}
        if name:
            out.append((name, args or {}))
    return out


def _content(message) -> str:
    c = getattr(message, "content", None)
    if c is None and isinstance(message, dict):
        c = message.get("content")
    return (c or "").strip()


def _salvage(err: str) -> str:
    """Pull the model's prose out of a rejected tool-call turn, if it said anything useful."""
    m = re.search(r"raw='(.*?)'(?:, err=|$)", err, re.S)
    if not m:
        return ""
    text = m.group(1)
    text = re.split(r'\{"', text)[0].strip()      # drop the JSON fragment it tried to emit
    return text if len(text) > 80 else ""


def _mantissa(x: float) -> float:
    """The digits of a number, stripped of its power of ten: 4.67e-06 and 16.8 -> 4.67, 1.68."""
    if x == 0:
        return 0.0
    x = abs(x)
    while x >= 10:
        x /= 10
    while x < 1:
        x *= 10
    return x


def unverified_numbers(answer: str, sql_rows: list[dict]) -> list[str]:
    """Decimals in the answer that correspond to no value in any SQL result.

    Deliberately lenient about magnitude and rounding, because the question it answers is
    "does this value exist in the extraction at all", not "are the units right". A model
    writing 4.67 x 10^-6 for a stored 4.666666666666667e-06 has quoted the store correctly;
    flagging that would train the reader to ignore the warning, which is the one thing a
    warning must not do. A fabricated value matches nothing at any scale.
    """
    haystack = json.dumps(sql_rows, default=str)
    # A readable answer converts: 1140 mL/min becomes 68.4 L/h, a per-kg value becomes a
    # 70 kg one. Those digits are the store's, arrived at by arithmetic the reader can see,
    # so the common factors are folded in. Powers of ten come free — the comparison is on
    # mantissas.
    FACTORS = (1, 60, 1 / 60, 70, 1 / 70, 3600, 1 / 3600)
    stored = []
    for m in re.findall(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?", haystack):
        try:
            val = float(m)
        except ValueError:
            continue
        for f in FACTORS:
            stored.append(_mantissa(val * f))
    out = []
    for tok in re.findall(r"\d+\.\d+", answer):
        if tok in haystack:
            continue
        try:
            want = _mantissa(float(tok))
        except ValueError:
            continue
        # Match on significant figures rather than a percentage. A readable answer writes
        # ~3.2e-6 for a stored 3.1666666666666667e-06, which is 1% off — past any tolerance
        # tight enough to still catch a wrong value. Rounding the stored number to the same
        # precision the answer used is exact in both directions: 3.2 matches, 8.25 does not.
        sig = len(re.sub(r"[^0-9]", "", tok).lstrip("0")) or 1
        if any(round(s, sig - 1) == round(want, sig - 1) for s in stored):
            continue
        if any(abs(want - s) <= 0.005 * max(want, 1.0) for s in stored):
            continue
        out.append(tok)
    return sorted(set(out))


class Agent:
    def __init__(self, *, model: str = DEFAULT_MODEL, host: str = DEFAULT_HOST,
                 tools: Tools | None = None, max_steps: int = MAX_STEPS,
                 verbose: bool = False, num_ctx: int = NUM_CTX):
        from pharmacolib.pk.agent import ollama_client
        self.client = ollama_client(host)
        self.model = model
        self.host = host
        self.tools = tools if tools is not None else Tools()
        self.max_steps = max_steps
        self.verbose = verbose
        self.num_ctx = num_ctx

    def _fit_window(self, messages: list) -> list:
        """Bring the conversation inside the context budget without breaking its structure.

        Messages after the system prompt and the question come in GROUPS: one assistant turn
        carrying tool_calls, followed by the tool replies to it. A group is the smallest thing
        that can be removed — dropping a single message orphans tool replies from the turn
        that requested them, and the chat template then rejects the whole conversation with
        "no user query found in messages", an error that points nowhere near its cause.

        Oldest groups go first: the recent ones are what the answer is being built from.
        """
        budget = self.num_ctx * 3               # ~3 chars per token, conservatively
        head, rest = messages[:2], messages[2:]

        groups, current = [], []
        for m in rest:
            if m.get("role") == "assistant" and current:
                groups.append(current)
                current = [m]
            else:
                current.append(m)
        if current:
            groups.append(current)

        def size(msgs):
            return sum(len(m.get("content") or "") for m in msgs)

        while len(groups) > 1 and size(head) + sum(size(g) for g in groups) > budget:
            groups.pop(0)
        # One group left and still over budget: shorten its tool payloads rather than drop the
        # only evidence the next turn has.
        if groups and size(head) + sum(size(g) for g in groups) > budget:
            room = max(budget - size(head), 1000) // max(len(groups[-1]), 1)
            for m in groups[-1]:
                if m.get("role") == "tool" and len(m.get("content") or "") > room:
                    m["content"] = m["content"][:room] + " …[trimmed]"
        return head + [m for g in groups for m in g]

    def _answer_without_tools(self, question: str, messages: list) -> str:
        """A plain completion over the evidence already gathered, no tools offered.

        The tool-call failures this recovers from are formatting problems, not reasoning
        ones: the sql rows and passages in `messages` are exactly what the answer needed.
        Returns "" if even this fails, so the caller can report the original error honestly.
        """
        gathered = "\n\n".join(m["content"] for m in messages
                                if m.get("role") == "tool")[:6000]
        if not gathered:
            return ""
        try:
            resp = self.client.chat(
                model=self.model,
                messages=[{"role": "system", "content": SYSTEM},
                          {"role": "user", "content":
                           f"{question}\n\nEvidence gathered from the knowledge base:\n"
                           f"{gathered}\n\nAnswer from this evidence alone."}],
                options={"num_ctx": self.num_ctx})
            return _content(resp["message"] if isinstance(resp, dict) else resp.message)
        except Exception:
            return ""

    def ask(self, question: str) -> dict:
        self.tools.reset()
        messages = [{"role": "system", "content": SYSTEM},
                    {"role": "user", "content": question}]
        seen_calls: set[tuple] = set()
        t0 = time.perf_counter()
        answer, steps, error = "", 0, None

        for steps in range(1, self.max_steps + 1):
            try:
                resp = self.client.chat(model=self.model, messages=messages,
                                        tools=tools_mod.TOOL_SPEC,
                                        options={"num_ctx": self.num_ctx})
            except Exception as e:
                # Some models (gpt-oss notably) emit their reasoning ahead of the JSON tool
                # call, and ollama rejects the whole turn server-side with a 500 rather than
                # salvaging the JSON. The work done so far is still good, so nudge once for a
                # clean call and otherwise answer from what is already gathered — losing a
                # finished investigation to a formatting quirk helps nobody.
                # A trimmed conversation can end up in a shape the chat template refuses
                # ("no user query found in messages"). Rather than trim ever more cleverly,
                # collapse the evidence into one plain user turn — a shape no template can
                # object to — and let the model answer from it. The tool results are what the
                # answer needed anyway; the assistant/tool scaffolding around them was not.
                if "no user query" in str(e).lower() and steps < self.max_steps:
                    gathered = "\n\n".join(
                        m["content"] for m in messages if m.get("role") == "tool")[:6000]
                    messages = [{"role": "system", "content": SYSTEM},
                                {"role": "user", "content":
                                 f"{question}\n\nEvidence already gathered:\n{gathered}\n\n"
                                 "Answer from this evidence."}]
                    continue
                if "tool call" not in str(e).lower() or steps >= self.max_steps:
                    # Last resort before giving up: ask once WITHOUT tools. Every failure that
                    # reaches here is a failure to emit or parse a tool call, and by this point
                    # the evidence has already been gathered — so a plain completion over that
                    # evidence answers the question, where salvaged half-sentences did not.
                    error = f"{type(e).__name__}: {str(e)[:160]}"
                    answer = self._answer_without_tools(question, messages)
                    if answer:
                        error = None
                    else:
                        answer = _salvage(str(e)) or f"(no answer — {error})"
                    break
                messages.append({"role": "user", "content":
                                 "Your last turn mixed prose into the tool call. Either emit "
                                 "one tool call with no other text, or give the final answer."})
                continue
            msg = resp["message"] if isinstance(resp, dict) else resp.message
            calls = _tool_calls(msg)
            messages.append({"role": "assistant", "content": _content(msg),
                             **({"tool_calls": getattr(msg, "tool_calls", None)} if calls else {})})
            if not calls:
                answer = _content(msg)
                break
            for name, args in calls:
                key = (name, json.dumps(args, sort_keys=True, default=str))
                if key in seen_calls:
                    # Repeating a call cannot produce a different result, but it does burn a
                    # step and re-spend the context the answer needs. One question looped ten
                    # identical searches and then died without answering.
                    messages.append({"role": "tool", "name": name,
                                     "content": "You already ran this exact call. Use the "
                                                "earlier result, or answer now."})
                    continue
                seen_calls.add(key)
                if self.verbose:
                    print(f"  · {name}({json.dumps(args, default=str)[:120]})", flush=True)
                result = self.tools.call(name, args)
                messages.append({"role": "tool", "name": name,
                                 "content": as_text(result)[:3000]})
            # Keep the window bounded over a long investigation: the system prompt and the
            # question stay, the oldest tool results are dropped first. An answer built on
            # the last few tool results is worth more than a crash on the next call.
            messages = self._fit_window(messages)
        else:
            # Out of steps with the model still calling tools: answer from what was gathered
            # rather than returning nothing, and say that is what happened.
            answer = ("(step limit reached — answering from the evidence gathered so far)\n"
                      + (_content(msg) or ""))

        sql_rows = self.tools.sql_rows()
        return {
            "question": question,
            "answer": answer,
            "route": self.tools.route(),
            "citations": self.tools.citations(),
            "assets": self.tools.assets(),
            "sql_rows": sql_rows,
            "unverified": unverified_numbers(answer, sql_rows),
            "error": error,
            "steps": steps,
            "seconds": time.perf_counter() - t0,
        }


def render(out: dict, *, show_route: bool = True, show_sql: bool = True) -> str:
    lines = [out["answer"].strip()]
    if show_route:
        lines.append(f"\nroute: {out['route']}   ({out['steps']} steps, {out['seconds']:.1f}s)")
    if out["citations"]:
        lines.append("sources: " + "; ".join(out["citations"][:6]))
    if out["assets"]:
        lines.append("figures: " + "; ".join(a.split("/")[-1] for a in out["assets"][:4]))
    if show_sql and out["sql_rows"]:
        lines.append("\nnumbers came from:")
        for block in out["sql_rows"][:3]:
            lines.append(f"  {block['sql'][:150]}")
            for row in block["rows"][:6]:
                lines.append("    " + json.dumps(row, default=str)[:150])
    if out["unverified"]:
        lines.append("\n⚠ numbers in the answer with no SQL row behind them: "
                     + ", ".join(out["unverified"]))
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("question")
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--host", default=DEFAULT_HOST)
    ap.add_argument("--max-steps", type=int, default=MAX_STEPS)
    ap.add_argument("--num-ctx", type=int, default=NUM_CTX)
    ap.add_argument("--verbose", action="store_true", help="print each tool call as it runs")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    agent = Agent(model=args.model, host=args.host, max_steps=args.max_steps,
                  verbose=args.verbose, num_ctx=args.num_ctx)
    out = agent.ask(args.question)
    print(json.dumps(out, default=str, indent=2) if args.json else render(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
