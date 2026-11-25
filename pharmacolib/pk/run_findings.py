#!/usr/bin/env python3
"""
pk/run_findings.py — the evidence bundle a finished run leaves behind, and a draft entry
for the improvements notes file.

Every group and panel so far was read BY HAND after it finished: open the log, count the
verdicts, grep for the recurring warnings, compare with the run record, then write the
`### <label> — <date>` entry. The counting part is mechanical and was the part most often
skipped when several groups landed at once — which is how a whole evening's PD cross-check
blocking 94 % of its verdicts went unnoticed until someone read the notifications.

The COUNTING is deterministic: what the run DID (stage timings, token spend, record outcomes,
the most frequent blocking reasons, cross-check verdict mix, the log's recurring complaints
with one example each). On top of it an LLM drafts the JUDGEMENT the entry is for — findings,
improvements for this group, and improvements to the generic workflow that processes every
drug — from those counts alone, marked as LLM-drafted so a curator verifies it (--backend none
skips it; the run-group/run-panel hooks pass the run's own host and model).

    python -m pharmacolib.pk.run_findings dg-N06A-1              # print the bundle
    python -m pharmacolib.pk.run_findings dph --append           # + draft entry
    python -m pharmacolib.pk.run_findings dg-N06A-1 --log scholar-dg-N06A-1.log

A group's entry is appended by `reviewer_agent_set --source <group>` at the end of its review
(the reviewer is the last stage of a group); this CLI remains for a panel, a scholar-only run,
or redoing an entry by hand.

The draft is appended ABOVE the newest existing `### ` entry, the order the file has always
used, and is marked so a curator can see it has not been through a human yet.
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host
from pharmacolib.publication_safety import public_host, redact_log

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import json
import os
import re
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths

IMPROVEMENTS = Path(os.environ.get("PK_IMPROVEMENTS_FILE", "IMPROVEMENTS_2609.md"))   # private dev notes; absent = skipped
FINDINGS_DIR = Path("data/runs/findings")

# What a line is ABOUT, so 684 lines containing the word 'failed' collapse into the handful of
# distinct complaints a curator would act on. Order matters: the first pattern that matches a
# line wins, so the specific ones come first.
BUCKETS: tuple[tuple[str, str], ...] = (
    ("OA source transient (retried next run)", r"\[transient\]"),
    ("all OA sources exhausted for a paper", r"exhausted=\d+ \(all OA sources failed"),
    ("GROBID unparsable PDF (no text blocks, scanned?) — cached, pdfplumber fallback",
     r"\[grobid\].*unparsable PDF"),
    ("GROBID unreachable — pdfplumber fallback", r"not reachable.*falling back|grobid.*falling back"),
    ("Ollama host down / DNS", r"HOST-DOWN|ConnectionError|does not resolve|Connection refused"),
    ("OpenModelica build/simulate failure", r"\[engineer_agent\].*(OMC|compil|simulat).*(fail|error)"),
    # The scholar's own unit lines (since 2026-11-03), one bucket per cause; the engineer's
    # older "unit … not recognised" line stays below for logs written before that.
    ("unit: no unit printed for a dimensioned parameter", r"\[unit gap\] no unit\b"),
    ("unit: printed unit not parseable", r"\[unit gap\] unparsed\b"),
    ("unit: dimension conflicts with the parameter", r"\[unit gap\] dimension conflict\b"),
    ("unit: statistic (%/CV/fold) in place of an estimate", r"\[unit gap\] statistic\b"),
    ("unit: dimension matches but no SI conversion", r"\[unit gap\] no conversion\b"),
    ("unit not recognised — library default used", r"unit .* not recognised|no unit captured"),
    ("model quarantined", r"quarantin"),
    ("secondary review reading produced no model", r"no buildable model|no model could be built"),
    ("PD response duplicate pruned", r"dropped \d+ record\(s\) this pass did not produce"),
    ("LLM answer unparseable / schema retry", r"could not be parsed|schema retry|ValidationError"),
    ("stage exception (caught, run continued)", r"Traceback|FAILED \("),
)

XCHECK_RE = re.compile(
    r"\[(?P<tier>scholarv2|scholarpd|scholarpgx|review) xcheck\] (?P<key>\S+): "
    r"(?P<effect>elevate|flag|block|retry_primary|secondary_empty)")
STAGE_TOKENS_RE = re.compile(r"TOKENS by stage: (?P<body>.+)$")
DRUG_RE = re.compile(r"=== \[(?P<i>\d+)/(?P<n>\d+)\] scholar_agent (?P<drug>\S+)")


def _load_yaml(p: Path) -> dict:
    if not p.is_file():
        return {}
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return {}


def run_record(label: str) -> dict:
    p = Path("data/runs") / f"{label}.json"
    if not p.is_file():
        return {}
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return {}


def read_log(label: str, log: Path | None) -> tuple[Path | None, list[str]]:
    candidates = [log] if log else [Path(f"logs/scholar-{label}.log"), Path(f"logs/{label}.log")]
    for c in candidates:
        if c and c.is_file():
            return c, c.read_text(encoding="utf-8", errors="replace").splitlines()
    return None, []


def redact(line: str) -> str:
    """Findings are tracked; never copy endpoints or credentials from log examples."""
    return redact_log(line)


def bucket_lines(lines: list[str]) -> list[dict]:
    """[{bucket, count, example}] — one row per distinct complaint, most frequent first."""
    hits: dict = {}
    for line in lines:
        for name, pat in BUCKETS:
            if re.search(pat, line, re.IGNORECASE):
                e = hits.setdefault(name, {"bucket": name, "count": 0,
                                           "example": redact(line.strip())})
                e["count"] += 1
                break
    return sorted(hits.values(), key=lambda r: -r["count"])


def xcheck_mix(lines: list[str]) -> dict:
    """{tier: Counter(effect)} over the run's cross-check verdicts."""
    out: dict = {}
    for line in lines:
        m = XCHECK_RE.search(line)
        if m:
            out.setdefault(m.group("tier"), Counter())[m.group("effect")] += 1
    return out


SUMMARY_RE = re.compile(
    r"\[scholar_agent\] SUMMARY (?P<drug>\S+): popPK_papers=(?P<papers>\d+) "
    r"relevant=(?P<relevant>\d+) records=(?P<records>\d+)")


def yield_funnel(lines: list[str]) -> dict:
    """Where each drug of the run lost its records, from the scholar's SUMMARY lines.

    {drugs, with_records, no_papers: [...], none_relevant: [...], relevant_no_records: [...],
     records}. A run whose drugs all end in `no_papers` is a search problem (the name the query
    used), one that ends in `none_relevant` a screen problem, `relevant_no_records` a locate or
    transcribe problem — three different fixes behind one "0 records" (tg-IND-3: 29 drugs, 0
    records, nothing in the log said which)."""
    last: dict[str, dict] = {}
    for line in lines:
        m = SUMMARY_RE.search(line)
        if m:
            last[m.group("drug")] = {k: int(m.group(k)) for k in ("papers", "relevant", "records")}
    out: dict = {"drugs": len(last), "with_records": 0, "records": 0,
                 "no_papers": [], "none_relevant": [], "relevant_no_records": []}
    for drug, v in last.items():
        out["records"] += v["records"]
        if v["records"]:
            out["with_records"] += 1
        elif not v["papers"]:
            out["no_papers"].append(drug)
        elif not v["relevant"]:
            out["none_relevant"].append(drug)
        else:
            out["relevant_no_records"].append(drug)
    return out


def warnings_for(funnel: dict, xcheck: dict) -> list[str]:
    """Plain-language warnings a reader of the brief should not have to derive."""
    out = []
    n = funnel.get("drugs", 0)
    if n and not funnel.get("records"):
        out.append(f"zero yield: {n} drug(s) and no record. "
                   f"{len(funnel['no_papers'])} found no popPK paper (check the search names), "
                   f"{len(funnel['none_relevant'])} found papers but the screen kept none, "
                   f"{len(funnel['relevant_no_records'])} had relevant papers and gave no record "
                   "(look at locate / transcribe).")
    if funnel.get("records") and not xcheck:
        out.append(f"cross-check silent: {funnel['records']} record(s) extracted and not one "
                   "cross-check verdict in the log (second reader not running, or the log "
                   "lost its lines).")
    return out


def drugs_seen(lines: list[str]) -> list[str]:
    seen = []
    for line in lines:
        m = DRUG_RE.search(line)
        if m and m.group("drug") not in seen:
            seen.append(m.group("drug"))
    return seen


def issues_line(lines: list[str]) -> dict:
    """The run's own ISSUES summary (screen_no_text=18 grobid_fallback=… …) as a dict.

    The pipeline already counts these; re-deriving them from the log would be a second,
    disagreeing count."""
    for line in reversed(lines):
        if "ISSUES:" in line:
            body = line.split("ISSUES:", 1)[1]
            return {k: int(v) for k, v in re.findall(r"(\w+)=(\d+)", body)}
    return {}


def stage_tokens(lines: list[str]) -> str:
    for line in reversed(lines):
        m = STAGE_TOKENS_RE.search(line)
        if m:
            return m.group("body").strip()
    return ""


def trace_summary(label: str) -> dict:
    """The run's stage trace, if it recorded one (pk.trace)."""
    from pharmacolib.pk import trace as _trace
    events = _trace.load(label)
    if not events:
        return {}
    s = _trace.summarise(events)
    return {"events": s["events"], "total": _trace._hms(s["total_seconds"]),
            "stages": [(k, _trace._hms(v["seconds"])) for k, v in list(s["by_stage"].items())[:6]]}


def kb_outcomes(drugs: list[str]) -> dict:
    """Per-domain record status counts, read from the KB the run just wrote."""
    files = {"popPK": "_interpretv2.yaml", "PD": "_interpretpd.yaml", "PGx": "_interpretpgx.yaml"}
    out = {d: Counter() for d in files}
    review_records = 0
    unchecked = Counter()
    for name in drugs:
        d = paths.find_drug_dir(name)
        if d is None:
            continue
        for dom, fname in files.items():
            for key, rec in (_load_yaml(d / "papers" / fname)).items():
                if not isinstance(rec, dict):
                    continue
                out[dom][str(rec.get("status") or "unknown")] += 1
                if ((rec.get("provenance") or {}).get("source")) == "review-secondary":
                    review_records += 1
                rel = ((rec.get("cross_check") or {}).get("reliability"))
                if rel:
                    unchecked[f"{dom}:{rel}"] += 1
    return {"status": out, "review_records": review_records, "reliability": unchecked}


def blockers(drugs: list[str], top: int = 12) -> list[tuple[str, int]]:
    """The most frequent reasons records of these drugs were held back: validate's blocking
    reasons (popPK) and the reviewer's, normalised (numbers and names stripped) so that the
    same reason on different papers counts as one."""
    c = Counter()
    for name in drugs:
        d = paths.find_drug_dir(name)
        if d is None:
            continue
        for fname, path in (("_validatev2.yaml", ("scholar_validation", "blocking_reasons")),
                            ("_reviewv2.yaml", ("review", "blocking_reasons"))):
            for rec in _load_yaml(d / "papers" / fname).values():
                if not isinstance(rec, dict):
                    continue
                for b in (rec.get(path[0]) or {}).get(path[1]) or []:
                    # per-record detail after the reason (the C5 conflict names its units)
                    b = re.sub(r" — unit dimension conflicts with the parameter:.*$", "", str(b))
                    t = re.sub(r"\d+(?:\.\d+)?(?:e-?\d+)?", "#", str(b))
                    t = re.sub(r"'[^']*'|\"[^\"]*\"", "'…'", t)[:140]
                    c[f"{fname[1:-5]}: {t}"] += 1
    return c.most_common(top)


_LLM_SYSTEM = (
    "You curate the improvement log of a literature-extraction pipeline for pharmacokinetic "
    "(popPK), pharmacodynamic (PD) and pharmacogenomic (PGx) parameters. Each drug's papers "
    "go through screen -> locate (the parameter table) -> transcribe -> interpret (ontology "
    "linking, units, topology) -> validate (arithmetic checks C0-C9) -> engineer (Modelica "
    "model, simulation) -> reviewer (replication against reported values); a second LLM "
    "cross-checks each record. Runs are done per ATC drug group. From the run's counts you "
    "are given, write three short sections in Markdown bullets:\n"
    "**Findings** — 3-6 bullets: what went well or badly in THIS run, citing the numbers "
    "(record outcomes, blocking reasons, cross-check mix, time/token hot spots, log "
    "complaints). No speculation beyond the evidence.\n"
    "**Improvements — this group** — 1-4 bullets specific to these drugs/papers.\n"
    "**Improvements — generic workflow** — 1-4 bullets that would help EVERY drug: name the "
    "stage or component that should change and what the change is.\n"
    "Be concrete and brief (one or two lines per bullet). Output only the three sections.")


def llm_analysis(b: dict, make_backend_fn) -> str:
    """The judgement half of the entry, drafted by an LLM from the bundle; '' on failure."""
    if make_backend_fn is None:
        return ""
    facts = render(b)
    if b.get("blockers"):
        facts += "\n\n## most frequent blocking reasons\n" + "\n".join(
            f"- ×{n} {t}" for t, n in b["blockers"])
    try:
        out = make_backend_fn().complete(_LLM_SYSTEM, facts[:12000])
    except Exception as e:                            # never fatal: the counts still land
        return f"_LLM analysis failed ({type(e).__name__})._"
    out = re.sub(r"<think>.*?</think>", "", str(out or ""), flags=re.S).strip()
    return out


def _delta(prev: dict, cur: dict) -> list[str]:
    """Human-readable differences between two bundles of the same label — the comparison a
    curator makes by hand between a group's runs."""
    out: list[str] = []
    pr, cr = prev.get("record") or {}, cur.get("record") or {}
    # Only what CHANGED: an unchanged number in a diff is noise a curator has to read past.
    if pr.get("elapsed_h") and cr.get("elapsed_h") and pr["elapsed_h"] != cr["elapsed_h"]:
        out.append(f"elapsed {_hms(pr['elapsed_h'])} → {_hms(cr['elapsed_h'])}")
    pt, ct = pr.get("tokens") or {}, cr.get("tokens") or {}
    if pt.get("calls") and ct.get("calls") and (pt["calls"], pt.get("out")) != (ct["calls"], ct.get("out")):
        out.append(f"LLM calls {pt['calls']:,} → {ct['calls']:,}, "
                   f"tokens out {pt.get('out', 0):,} → {ct.get('out', 0):,}")
    for dom in ("popPK", "PD", "PGx"):
        a = (prev.get("kb", {}).get("status", {}) or {}).get(dom) or {}
        c = (cur.get("kb", {}).get("status", {}) or {}).get(dom) or {}
        keys = sorted(set(a) | set(c))
        moved = [f"{k} {a.get(k, 0)}→{c.get(k, 0)}" for k in keys if a.get(k, 0) != c.get(k, 0)]
        if moved:
            out.append(f"{dom}: " + ", ".join(moved))
    for tier in sorted(set(prev.get("xcheck", {})) | set(cur.get("xcheck", {}))):
        a, c = prev.get("xcheck", {}).get(tier, {}), cur.get("xcheck", {}).get(tier, {})
        if a != c:
            out.append(f"{tier} verdicts {a} → {c}")
    return out


def collect(label: str, *, log: Path | None = None, out_dir: Path | None = None) -> dict:
    rec = run_record(label)
    if "host" in rec:
        rec["host"] = public_host(rec["host"])
    log_path, lines = read_log(label, log)
    drugs = drugs_seen(lines)
    if not drugs:                     # log rotated away: the group's own drug list
        try:
            drugs = [Path(d).name.removeprefix("drug_") for d in paths.resolve_source_dirs(label)]
        except Exception:
            drugs = []
    bundle = {
        "label": label,
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "record": rec,
        "log": redact(log_path.name) if log_path else None,
        "log_lines": len(lines),
        "drugs_seen": drugs,
        "stage_tokens": stage_tokens(lines),
        "xcheck": {k: dict(v) for k, v in xcheck_mix(lines).items()},
        "funnel": yield_funnel(lines),
        "buckets": bucket_lines(lines),
        "issues": issues_line(lines),
        "kb": kb_outcomes(drugs),
        "trace": trace_summary(label),
    }
    prior_path = (out_dir or FINDINGS_DIR) / f"{label}.json"
    if prior_path.is_file():
        try:
            bundle["previous"] = _delta(json.loads(prior_path.read_text(encoding="utf-8")),
                                        bundle)
        except (json.JSONDecodeError, TypeError):
            pass
    return bundle


def _hms(hours) -> str:
    try:
        h = float(hours)
    except (TypeError, ValueError):
        return "?"
    return f"{int(h)} h {int(round((h - int(h)) * 60)):02d} min"


def render(b: dict) -> str:
    rec, kb = b["record"], b["kb"]
    host = str(rec.get("host") or "?").replace("http://", "").split(".")[0]
    out: list[str] = []
    out.append(f"# findings — {b['label']}  ({b['generated_at']})")
    out.append("")
    out.append(f"- host `{host}`, model `{rec.get('model', '?')}`, status "
               f"`{rec.get('status', '?')}`, {rec.get('processed', '?')}/{rec.get('drugs', '?')} "
               f"drug(s), {_hms(rec.get('elapsed_h'))}, attempts {rec.get('attempts', '?')}")
    tok = rec.get("tokens") or {}
    if tok:
        out.append(f"- tokens in/out {tok.get('in', 0):,}/{tok.get('out', 0):,} over "
                   f"{tok.get('calls', 0):,} call(s)")
    if b["stage_tokens"]:
        out.append(f"- by stage: {b['stage_tokens']}")
    if rec.get("totals"):
        out.append(f"- run-record totals: {json.dumps(rec['totals'], sort_keys=True)}")
    out.append("")

    out.append("## record outcomes in the KB")
    for dom, counts in kb["status"].items():
        if counts:
            out.append(f"- **{dom}**: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))
    if kb["review_records"]:
        out.append(f"- review-secondary records present: {kb['review_records']}")
    if kb["reliability"]:
        out.append("- cross-check reliability: "
                   + ", ".join(f"{k} {v}" for k, v in sorted(kb["reliability"].items())))
    out.append("")

    fun = b.get("funnel") or {}
    if fun.get("drugs"):
        out.append("## where the drugs lost their records")
        out.append(f"- {fun['drugs']} drug(s): {fun['with_records']} with records "
                   f"({fun['records']} record(s)), {len(fun['no_papers'])} without any popPK paper, "
                   f"{len(fun['none_relevant'])} with papers none kept by the screen, "
                   f"{len(fun['relevant_no_records'])} with relevant papers and no record")
        for key, label in (("no_papers", "no popPK paper"), ("none_relevant", "none kept"),
                           ("relevant_no_records", "relevant, no record")):
            if fun[key]:
                out.append(f"  - {label}: " + ", ".join(fun[key][:12])
                           + (f" … (+{len(fun[key]) - 12})" if len(fun[key]) > 12 else ""))
        for w in warnings_for(fun, b.get("xcheck") or {}):
            out.append(f"- WARNING: {w}")
        out.append("")

    out.append("## cross-check verdicts this run")
    if b["xcheck"]:
        for tier, mix in sorted(b["xcheck"].items()):
            total = sum(mix.values())
            share = ", ".join(f"{k} {v} ({v / total:.0%})" for k, v in sorted(mix.items()))
            out.append(f"- **{tier}** — {total} verdict(s): {share}")
    else:
        out.append("- none in the log")
    out.append("")

    if b.get("issues"):
        nonzero = {k: v for k, v in b["issues"].items() if v}
        out.append("## the run's own ISSUES counters")
        out.append("- " + (", ".join(f"{k}={v}" for k, v in sorted(nonzero.items()))
                           if nonzero else "all zero"))
        out.append("")

    prev = b.get("previous")
    if prev:
        out.append("## against the previous run of this label")
        for line in prev:
            out.append(f"- {line}")
        out.append("")

    if b.get("trace"):
        t = b["trace"]
        out.append("## where the time went (pk.trace)")
        out.append(f"- {t['events']} stage event(s), {t['total']} of recorded stage time — "
                   f"`data/runs/traces/{b['label']}.html`")
        out.append("- slowest stages: "
                   + ", ".join(f"{k} {v}" for k, v in t["stages"]))
        out.append("")

    out.append("## what the log complained about")
    if b["buckets"]:
        for row in b["buckets"]:
            out.append(f"- **{row['bucket']}** ×{row['count']}")
            out.append(f"  - e.g. `{row['example'][:160]}`")
    else:
        out.append("- nothing matched the known buckets — read the log if that is surprising")
    out.append("")
    return "\n".join(out)


def draft_entry(b: dict) -> str:
    """The improvements-file section. Facts only — the suggestions are the curator's."""
    rec = b["record"]
    host = str(rec.get("host") or "?").replace("http://", "").split(".")[0]
    day = (rec.get("finished_at") or b["generated_at"])[:10]
    kb = b["kb"]
    lines = [f"### {b['label']} — {day} ({host}; {rec.get('processed', '?')} of "
             f"{rec.get('drugs', '?')} drugs; {_hms(rec.get('elapsed_h'))})",
             "",
             f"Evidence bundle `data/runs/findings/{b['label']}.md` "
             f"(`python -m pharmacolib.pk.run_findings {b['label']}`). "
             f"**Auto-collected — not yet curated.**",
             ""]
    tok = rec.get("tokens") or {}
    if tok:
        lines.append(f"- {tok.get('calls', 0):,} LLM call(s), tokens in/out "
                     f"{tok.get('in', 0):,}/{tok.get('out', 0):,}"
                     + (f"; by stage {b['stage_tokens']}" if b["stage_tokens"] else ""))
    for dom, counts in kb["status"].items():
        if counts:
            lines.append(f"- **{dom}** records: "
                         + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))
    for tier, mix in sorted(b["xcheck"].items()):
        total = sum(mix.values())
        lines.append(f"- **{tier} cross-check** — {total} verdict(s): "
                     + ", ".join(f"{k} {v} ({v / total:.0%})" for k, v in sorted(mix.items())))
    for row in b["buckets"]:
        lines.append(f"- **{row['bucket']}** ×{row['count']} — `{row['example'][:120]}`")
    for t, n in b.get("blockers") or []:
        lines.append(f"- blocker ×{n}: {t}")
    if b.get("analysis"):
        lines += ["", "_Findings and improvements below are LLM-drafted from the counts above "
                  "— verify before acting._", "", b["analysis"]]
    else:
        lines.append("- **TODO curate** — the bullets above are counts. Name the component that "
                     "owns each recurring complaint, give it a code (S/E/G/…), and delete the "
                     "ones that are already known.")
    lines.append("")
    return "\n".join(lines)


def append_entry(text: str, path: Path = IMPROVEMENTS) -> bool:
    """Insert ABOVE the newest existing '### ' entry, the order this file has always used.

    IDEMPOTENT by heading: an entry whose first line already appears is REPLACED, not added
    again. Two collectors can race for one run — the runner's own hook and a hand-started
    waiter — and on 2026-09-24 both fired for dph and wrote the same section twice. A findings
    entry describes a run; a run has one entry."""
    if not path.is_file():
        return False
    body = path.read_text(encoding="utf-8")
    heading = text.splitlines()[0].strip()
    # keyed by '### <label> — <day>': the parenthesised counts may differ between the
    # reviewer's entry and a later hand/hook run for the same run, and must not duplicate it
    key = heading.split(" (", 1)[0]
    existing = re.search(rf"^{re.escape(key)}(?: \(.*\))?\s*$", body, re.MULTILINE)
    if existing:
        # replace from this heading up to the next '### ' (or end of file)
        start = existing.start()
        nxt = re.search(r"^### ", body[existing.end():], re.MULTILINE)
        end = existing.end() + nxt.start() if nxt else len(body)
        path.write_text(body[:start] + text + "\n" + body[end:], encoding="utf-8")
        return True
    marker = re.search(r"^### ", body, re.MULTILINE)
    if marker:
        at = marker.start()
        path.write_text(body[:at] + text + "\n" + body[at:], encoding="utf-8")
    else:
        path.write_text(body.rstrip() + "\n\n" + text + "\n", encoding="utf-8")
    return True


def report(label: str, *, log: Path | None = None, out_dir: Path = FINDINGS_DIR,
           append: bool = False, make_backend_fn=None) -> dict:
    """Collect the run's bundle, write data/runs/findings/<label>.{md,json}, print it, and with
    *append* add the draft entry to the improvements file — the LLM's findings/improvements
    only when *make_backend_fn* is given. Called by this CLI and by reviewer_agent_set, which
    ends every group review with it."""
    bundle = collect(label, log=log, out_dir=out_dir)
    bundle["blockers"] = blockers(bundle.get("drugs_seen") or [])
    if append and make_backend_fn is not None:
        bundle["analysis"] = llm_analysis(bundle, make_backend_fn)
    text = render(bundle)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / f"{label}.md").write_text(text + "\n", encoding="utf-8")
    (out_dir / f"{label}.json").write_text(json.dumps(bundle, indent=1, sort_keys=True,
                                                      default=str) + "\n", encoding="utf-8")
    print(text)
    print(f"[findings] wrote {out_dir / (label + '.md')}")
    if append:
        ok = append_entry(draft_entry(bundle))
        print(f"[findings] {'appended draft to ' + str(IMPROVEMENTS) if ok else 'IMPROVEMENTS file not found'}")
    return bundle


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("label", help="run label: a dg-*/tg-* group or a panel (ddd, dbs, dph, dse)")
    ap.add_argument("--log", type=Path, default=None, help="log file (default: logs/scholar-<label>.log)")
    ap.add_argument("--append", action="store_true",
                    help="also append the draft entry to the improvements file (PK_IMPROVEMENTS_FILE)")
    ap.add_argument("--out-dir", type=Path, default=FINDINGS_DIR)
    ap.add_argument("--backend", default=DEFAULT_BACKEND, help="ollama | openai | anthropic | none")
    ap.add_argument("--llm-model", default="qwen3.8:27b-mtp-q8_0")
    ap.add_argument("--llm-url", default=None, help="Ollama host (default: $OLLAMA_HOST)")
    a = ap.parse_args()

    make = None
    if a.append and a.backend != "none":
        import os
        from pharmacolib.pk import scholarv2 as v2
        url = a.llm_url or ollama_host()
        make = lambda: v2.make_backend(a.backend, a.llm_model, url)  # noqa: E731
    report(a.label, log=a.log, out_dir=a.out_dir, append=a.append, make_backend_fn=make)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
