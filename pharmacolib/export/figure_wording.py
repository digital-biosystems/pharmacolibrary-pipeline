"""
export/figure_wording.py — short rewrites of what chart digitisation copied from a figure's
caption, for the public exports.

Chart digitisation reads the figure's image, and its `title` and `notes` often repeat the paper's
caption word for word. A paper without a redistribution licence ships a rewrite of those two
fields instead. This step is the only one that calls a model: it stores each rewrite in
WORDING_FILE, keyed by a hash of the original fields, and the export only reads that file. A field
with no accepted rewrite ships nothing, never the original. The file holds no original text.

    python -m pharmacolib.export.figure_wording --source all     # resumes; run before the export
    python -m pharmacolib.export.figure_wording --source ddd --dry-run

A rewrite is accepted when it is at most MAX_WORDS words, shares no run of CLOSE_RUN words with the
original or the paper's text, adds no number, and keeps the title's numbers. A title may not be
empty. A rejected answer is retried once, with the reason; a field still rejected is recorded in
`rejected` and left out.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

from pharmacolib import paths
from pharmacolib.export import graph_policy as gp, graph_sync as gs

WORDING_FILE = paths.REPO_ROOT / "data" / "graph_export" / "figure_wording.jsonl"
PROMPT_VERSION = 3
MAX_WORDS = 25
CLOSE_RUN = 8
SYSTEM = """You describe a figure from a scientific paper for a database index. Rewrite each given field in your own words as one short plain phrase of 15 words at most: what is plotted, in whom, under which conditions.
Rules:
- Do not reuse the wording or sentence structure of the original.
- Keep drug names and every dose, count, unit and p-value exactly, as digits. A count keeps what it counts, and n=7 stays n=7.
- Add nothing that is not in the original. Keep each field's content in that field.
- Leave out figure numbers, panel letters, symbol shapes and colours, axis ranges, plot types and remarks on how the image could be read.
- Keep what the panels and symbols stand for: groups, genotypes, compartments, measures, observed data against model fits. Also keep results and where the data came from.
- "title" must always get a rewrite.
- "notes" must get a rewrite if anything is left after those removals. Give JSON null only if nothing is left.
Answer only a JSON object with the same keys as the input."""
# a digit inside a name (T3, CYP3A4) is not a number; "[3H]" is counted, and harmless
_NUM = re.compile(r"(?<![A-Za-z])\d+(?:[.,]\d+)?")
# "one" is left out of what a title must keep: "one tablet" reads the same as "a tablet"
_NUMBER_WORDS = {w: str(i) for i, w in enumerate(
    "two three four five six seven eight nine ten eleven twelve".split(), 2)}
_WORD_NUM = re.compile(r"\b(" + "|".join(_NUMBER_WORDS) + r")\b", re.I)
_FIGURE_LABEL = re.compile(r"^\s*(?:supplementary\s+)?fig(?:ure)?\.?\s*\w*\d\w*[.:]?\s*", re.I)


def load(path: Path = WORDING_FILE) -> dict[str, dict]:
    """sha → its latest row; empty when the step has not run."""
    if not path.is_file():
        return {}
    rows = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            row = json.loads(line)
            rows[row["sha"]] = row
    return rows


def runs_of(text: str) -> set[str]:
    w = gp._words(text)
    return {" ".join(w[i:i + CLOSE_RUN]) for i in range(len(w) - CLOSE_RUN + 1)}


def _numbers(text: str) -> set[str]:
    """The numbers in a text, a number written as a word counting as its digits."""
    return set(_NUM.findall(_WORD_NUM.sub(lambda m: _NUMBER_WORDS[m[1].lower()], text)))


def _empty(value) -> bool:
    return value is None or (isinstance(value, str) and value.strip().lower() in {"", "null", "none", "n/a"})


def check(source: dict, answer: dict, paper_runs: set[str]) -> tuple[dict, dict]:
    """(accepted fields, rejected field → reason) of one answer."""
    accepted, rejected = {}, {}
    original_text = " ".join(source.values())
    known = _numbers(original_text) | ({"1"} if re.search(r"\bone\b", original_text, re.I) else set())
    for field_name, original in source.items():
        text = answer.get(field_name)
        if _empty(text):
            if field_name == "title":
                rejected[field_name] = "empty title"
            continue
        text = str(text).strip()
        words = gp._words(text)
        close = runs_of(original) | paper_runs
        if len(words) > MAX_WORDS:
            rejected[field_name] = f"{len(words)} words, the limit is {MAX_WORDS}"
        elif any(" ".join(words[i:i + CLOSE_RUN]) in close for i in range(len(words) - CLOSE_RUN + 1)):
            rejected[field_name] = f"repeats {CLOSE_RUN} or more words of the original in a row"
        elif _numbers(text) - known:
            rejected[field_name] = f"adds numbers {sorted(_numbers(text) - known)}"
        else:
            accepted[field_name] = text
    if "title" in accepted:
        kept = _numbers(" ".join(str(answer.get(k) or "") for k in source))
        lost = _numbers(_FIGURE_LABEL.sub("", source["title"])) - kept
        if lost:
            del accepted["title"]
            rejected["title"] = f"loses numbers {sorted(lost)}"
    return accepted, rejected


def _ask(client, model: str, backend: str, messages: list[dict]) -> dict:
    from pharmacolib.pk import agent
    resp = client.chat.completions.create(
        model=model, temperature=0, messages=messages, response_format={"type": "json_object"},
        extra_body=agent.openai_extra_body(backend, model))
    try:
        answer = json.loads(resp.choices[0].message.content or "{}")
    except json.JSONDecodeError:
        return {}
    return answer if isinstance(answer, dict) else {}


def rewrite(client, model: str, backend: str, source: dict, paper_runs: set[str]) -> dict:
    """One figure's row for WORDING_FILE. A rejected field is asked once more, with the reason."""
    question = json.dumps(source, ensure_ascii=False)
    messages = [{"role": "system", "content": SYSTEM}, {"role": "user", "content": question}]
    answer = _ask(client, model, backend, messages)
    accepted, rejected = check(source, answer, paper_runs)
    if rejected:
        messages += [{"role": "assistant", "content": json.dumps(answer, ensure_ascii=False)},
                     {"role": "user", "content": "Rejected: " + json.dumps(rejected) + ". Answer again."}]
        answer = _ask(client, model, backend, messages)
        again, rejected = check(source, answer, paper_runs)
        accepted = {**accepted, **again}
        rejected = {k: v for k, v in rejected.items() if k not in accepted}
    row = {"sha": gp.wording_sha(source.get("title"), source.get("notes")), "model": model,
           "prompt": PROMPT_VERSION, **accepted}
    return {**row, "rejected": rejected} if rejected else row


def figures_of(g: dict) -> list[tuple[dict, set[str]]]:
    """(original fields, runs of the paper's text) of each figure that ships as a rewrite. The
    chart chunks are left out of the paper's text: they hold the fields being rewritten."""
    classes = gp.paper_classes(g)
    text: dict[str, list[str]] = {}
    for c in g["chunks"]:
        if c["props"].get("kind") != "chart":
            text.setdefault(c["paper"], []).append(c["props"].get("text", ""))
    out = []
    for f in g["figures"]:
        source = gp.figure_source(f["props"])
        if source and classes.get(f["paper"], "closed") not in gp.REDIST:
            out.append((source, runs_of(" ".join(text.get(f["paper"], [])))))
    return out


def has_charts(drug_dir: Path) -> bool:
    return next((drug_dir / "extracted").glob("*_chart_data.json"), None) is not None


def main(argv: list[str] | None = None) -> int:
    from pharmacolib.export import graph_export_filtered as gf
    from pharmacolib.llm_defaults import EINFRACZ_DEFAULT_MODEL
    from pharmacolib.pk import agent

    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--source", default="all", help="as graph_export --source; comma-separated panels")
    ap.add_argument("--dry-run", action="store_true", help="count the figures; call no model")
    ap.add_argument("--force", action="store_true", help="rewrite figures that already have a row")
    ap.add_argument("--backend", default="einfracz", choices=sorted(agent.OPENAI_COMPATIBLE))
    ap.add_argument("--model", default=EINFRACZ_DEFAULT_MODEL)
    ap.add_argument("--out", type=Path, default=WORDING_FILE)
    ap.add_argument("--limit", type=int, help="stop after this many rewrites")
    args = ap.parse_args(argv)

    dirs = [(d, t) for d, t in gf.source_dirs(args.source) if has_charts(d)]
    licences = gf.shared_licences(gf.source_dirs(args.source))
    done = {} if args.force else {k for k, r in load(args.out).items() if r.get("prompt") == PROMPT_VERSION}
    print(f"[figure-wording] {len(dirs):,} folder(s) with chart readings; {len(done):,} rewrite(s) done", flush=True)
    client = None
    if not args.dry_run:
        from openai import OpenAI
        url, key = agent.openai_provider(args.backend)
        client = OpenAI(base_url=url, api_key=key, timeout=120)
        args.out.parent.mkdir(parents=True, exist_ok=True)
    seen, written, rejected, failed = set(done), 0, 0, 0
    for i, (d, toxin) in enumerate(dirs, 1):
        with gf.toxin_mode(toxin):
            g = gs.collect(d)
        gf.apply_shared_licences(g, licences)
        for source, paper_runs in figures_of(g):
            sha = gp.wording_sha(source.get("title"), source.get("notes"))
            if sha in seen or (args.limit and written >= args.limit):
                continue
            seen.add(sha)
            if args.dry_run:
                continue
            try:
                row = rewrite(client, args.model, args.backend, source, paper_runs)
            except Exception as exc:                 # noqa: BLE001 — one figure, not the run; a rerun retries it
                failed += 1
                print(f"[figure-wording]   {d.name} {sha}: {type(exc).__name__}: {str(exc)[:160]}", flush=True)
                continue
            with args.out.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps(row, ensure_ascii=False) + "\n")
            written += 1
            rejected += bool(row.get("rejected"))
        if i % 100 == 0 or i == len(dirs):
            print(f"[figure-wording]   [{i:,}/{len(dirs):,}] {d.name}: {len(seen) - len(done):,} new figure(s), "
                  f"{written:,} rewritten, {rejected:,} with a field left out, {failed:,} failed", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
