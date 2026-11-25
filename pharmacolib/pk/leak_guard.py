"""pk/leak_guard.py — keep prompt or template text out of extracted fields (release item 5a).

A model that answers a screen prompt badly may echo the prompt ("# The final JSON object must
contain only the fields listed in the prompt …"), a template placeholder (`<null>`, `</string>`)
or its whole JSON answer into one flat-YAML field. `_parse_screen_response` stored it verbatim:
clopidogrel `Jung_2024` carried that sentence as `n_subjects`.

Two rules, applied by the screen parsers and by the repair tool below:

* a typed field is validated against its type (`n_subjects` is a positive integer or 'unknown');
* any string field that matches a prompt fragment is replaced by 'unknown' and counted.

    python -m pharmacolib.pk.leak_guard --source all            # census, writes nothing
    python -m pharmacolib.pk.leak_guard --source all --write    # null the affected fields
"""
from __future__ import annotations

import argparse
import re
from collections import Counter
from pathlib import Path

import yaml

UNKNOWN = "unknown"

# Fragments of the screen/interpret prompts and of model chatter about them. Deliberately
# specific: a paper's own sentence ("the final JSON file") would not match all of a pattern.
PROMPT_FRAGMENT_RE = re.compile(
    r"final JSON|must contain only|Return only|return the JSON|JSON object|You are a[n]? |"
    r"the fields listed|fields listed in|listed in the prompt|the user (?:asked|prompt)|"
    r"system prompt|ignore (?:the )?YAML|internal thought|thought process|"
    r"</?(?:string|parameter|answer|json|null)>|<null>|Now output|Providing (?:the )?(?:final|cleaned)",
    re.I)

_INT_RE = re.compile(r"^\s*(?:n\s*=\s*)?(\d{1,3}(?:,\d{3})+|\d+)\s*$", re.I)


def is_prompt_leak(value) -> bool:
    """True when a string value contains prompt or template text."""
    return isinstance(value, str) and bool(PROMPT_FRAGMENT_RE.search(value))


def clean_n_subjects(value):
    """A subject count: a positive int, else 'unknown'.

    Accepts an int, an integral float, '24', '24.0', '1,234', 'N = 24'. Everything else —
    a comparator and a number ('>=75', which would turn a lower bound into a count), prose,
    markup, a whole JSON answer, prompt text — is not a count: 'unknown'."""
    if value is None or isinstance(value, bool):
        return UNKNOWN
    if isinstance(value, int):
        return value if value > 0 else UNKNOWN
    if isinstance(value, float):
        return int(value) if value.is_integer() and value > 0 else UNKNOWN
    s = str(value).strip()
    if re.fullmatch(r"\d+\.0+", s):
        s = s.split(".")[0]
    m = _INT_RE.match(s)
    if not m:
        return UNKNOWN
    n = int(m.group(1).replace(",", ""))
    return n if n > 0 else UNKNOWN


def sanitize_screen(data: dict, typed: dict | None = None) -> tuple[dict, list[str]]:
    """(cleaned copy of a parsed screen answer, the fields that were replaced).

    `typed` maps field → validator (default: n_subjects). String fields matching a prompt
    fragment become 'unknown'; list fields (compounds, links) are left to their own parsers."""
    typed = {"n_subjects": clean_n_subjects, **(typed or {})}
    out, bad = dict(data), []
    for k, v in data.items():
        if k in typed:
            nv = typed[k](v)
            if nv != v and not (str(nv) == str(v)):
                bad.append(k)
            out[k] = nv
        elif is_prompt_leak(v):
            out[k], _ = UNKNOWN, bad.append(k)
    return out, bad


# ── repair of stored caches ─────────────────────────────────────────────────────────────

_STAGE_FILES = ("_screenv2.yaml", "_screenv2__xcheck.yaml", "_screenpd.yaml",
                "_screenpgx.yaml", "_interpretv2.yaml", "_interpretv2__xcheck.yaml",
                "_interpretpd.yaml", "_interpretpgx.yaml")
_SKIP_KEYS = {"quote", "evidence", "snippet", "raw", "final_table_hint", "model_statement"}


def _walk(obj, path, hits):
    """Collect (path, key) of every string value that matches a prompt fragment."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in _SKIP_KEYS:
                continue
            if isinstance(v, str):
                if is_prompt_leak(v):
                    hits.append((path + [k], v))
            else:
                _walk(v, path + [k], hits)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _walk(v, path + [i], hits)


def repair_file(path: Path, write: bool) -> Counter:
    """Count (and with write, null) invalid n_subjects and prompt-text fields of one stage file.
    The counter keys are 'stage-file:field:kind'."""
    cnt: Counter = Counter()
    try:
        data = yaml.load(path.read_text(encoding="utf-8"), Loader=yaml.CSafeLoader)
    except (OSError, yaml.YAMLError, UnicodeDecodeError):
        return cnt
    if not isinstance(data, dict):
        return cnt
    changed = False
    for key, rec in data.items():
        if not isinstance(rec, dict):
            continue
        holders = [rec]
        if isinstance(rec.get("study_population"), dict):
            holders.append(rec["study_population"])
        for h in holders:
            if "n_subjects" in h:
                nv = clean_n_subjects(h["n_subjects"])
                old = h["n_subjects"]
                # a stored None / 'unknown' / valid count stays as it is
                if old not in (None, UNKNOWN) and nv != old and str(nv) != str(old):
                    kind = "prompt_text" if is_prompt_leak(old) else "invalid_type"
                    cnt[f"{path.name}:n_subjects:{kind}"] += 1
                    h["n_subjects"] = None if h is not rec or path.name.startswith("_interpret") \
                        else UNKNOWN
                    changed = True
        hits: list = []
        _walk(rec, [], hits)
        for p, v in hits:
            if p[-1] == "n_subjects":
                continue
            cnt[f"{path.name}:{p[-1]}:prompt_text"] += 1
            if write:
                cur = rec
                for seg in p[:-1]:
                    cur = cur[seg]
                cur[p[-1]] = UNKNOWN if not path.name.startswith("_interpret") else None
                changed = True
    if changed and write:
        path.write_text(yaml.dump(data, allow_unicode=True, sort_keys=True,
                                  default_flow_style=False), encoding="utf-8")
    return cnt


def main() -> int:
    from pharmacolib import paths
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="all")
    ap.add_argument("--write", action="store_true", help="null the affected fields (default: count)")
    args = ap.parse_args()
    total: Counter = Counter()
    for src in args.source.split(","):
        for d in paths.resolve_source_dirs(src.strip()):
            for fn in _STAGE_FILES:
                f = d / "papers" / fn
                if f.is_file():
                    total.update(repair_file(f, args.write))
    for k, n in sorted(total.items()):
        print(f"{n:6d}  {k}")
    print(f"[leak_guard] {sum(total.values())} field(s) {'nulled' if args.write else 'found'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
