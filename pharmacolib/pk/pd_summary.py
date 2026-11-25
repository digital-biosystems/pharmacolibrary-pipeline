"""One sentence per PD record on what drives what, in the paper's own terms.

    python -m pharmacolib.pk.pd_summary --drug allopurinol
    python -m pharmacolib.pk.pd_summary --source dg-M04A --ollama-url http://host:56456

WHY. A PD record page listed a response ("hypoxanthine"), a model family code and a parameter
table whose rows were the DRIVER's PK (allopurinol and oxypurinol clearances) — a reader could
not tell what drives what, by which mechanism, or at what rate. The docs page now opens with a
sentence built from the record's fields (docs.build._pd_sentence); this adds the paper's own
account: the LLM reads the record and the paragraphs of the paper that describe the response
and the model, and says in at most two sentences which concentrations (or dose) act on which
response, by what mechanism, and the potency / rate values the paper states.

The same guards as the review notes (pk.review_text): every number must appear in the facts
or the answer is sent back once, then dropped; the note records the model that wrote it; a
note is reused while the facts and the model are unchanged. The docs render it as the paper's
terms "summarised by <model>, not checked by a person". Where the paper contradicts the
record's model family, the sentence follows the paper — which is also how such an extraction
error becomes visible on the page.

    papers/_pd_summaries.yaml   {record key: {summary, written_by, written_at, facts_hash}}
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import hashlib
import json
import re
import sys
from datetime import datetime, timezone

import yaml

OUTPUT = "_pd_summaries.yaml"
SYSTEM = (
    "You summarise ONE pharmacodynamic (PD) model from a paper for a pharmacologist. From "
    "the RECORD (what an extraction pipeline read) and the PAPER EXCERPTS, write at most two "
    "sentences: which drug concentrations (or dose) act on which measured response, by what "
    "mechanism (e.g. the drug inhibits the production or the elimination of the response, "
    "or a direct Emax effect, an effect compartment), and the key potency and rate values "
    "with units when the paper states them (Imax, IC50, EC50, Emax, kin, kout, ke0, gamma). "
    "Rules: use only the record and the excerpts; every number must appear in them; if the "
    "paper describes the mechanism differently from the record, follow the paper; say "
    "plainly when the paper does not give the mechanism. No advice, no mention of the "
    "extraction pipeline. JSON only.")
SCHEMA = {"type": "object", "properties": {"summary": {"type": "string"}},
          "required": ["summary"]}
_WORDS = re.compile(r"\b(?:I\s*max|IC\s*50|EC\s*50|E\s*max|k\s*in|k\s*out|ke0|indirect|"
                    r"effect[- ]compartment|turnover|inhibit\w*|stimulat\w*|Hill|gamma|"
                    r"pharmacodynamic|PD model|response)\b", re.I)


def _excerpts(text: str, rec: dict, limit: int = 5000) -> str:
    resp = rec.get("response") or {}
    names = [str(x) for x in (resp.get("name"), resp.get("abbrev"),
                              (rec.get("driver") or {}).get("driver_compound")) if x]
    paras = [x.strip() for x in re.split(r"\n\s*\n|(?<=\.)\s{2,}", text or "") if x.strip()]
    scored = []
    for i, p in enumerate(paras):
        sc = len(_WORDS.findall(p)) + 3 * sum(p.lower().count(n.lower()) for n in names[:2])
        if sc >= 3:
            scored.append((-sc, i, p[:1200]))
    picked, used = [], 0
    for _, i, p in sorted(scored):
        if used + len(p) <= limit:
            picked.append((i, p))
            used += len(p)
    return "\n\n".join(p for _, p in sorted(picked))


def facts(rec: dict, drug: str, excerpts: str) -> str:
    resp = rec.get("response") or {}
    params = [{k: p.get(k) for k in ("label_verbatim", "value", "unit_verbatim")
               if p.get(k) not in (None, "")} for p in (rec.get("parameters") or [])[:30]]
    f = {"drug": drug, "response": {k: resp.get(k) for k in ("name", "abbrev", "unit_verbatim",
                                                              "type") if resp.get(k)},
         "driver": rec.get("driver"), "model_family": rec.get("model_family"),
         "effect_direction": rec.get("effect_direction"), "effect_form": rec.get("effect_form"),
         "parameters": params or None}
    return (yaml.safe_dump({k: v for k, v in f.items() if v not in (None, "", [], {})},
                           sort_keys=False, allow_unicode=True, width=110)
            + "\nPAPER EXCERPTS:\n" + (excerpts or "(no full text available)"))


def summarise(rec: dict, drug: str, text: str, *, make_backend_fn, written_by: dict,
              previous: dict | None = None) -> dict | None:
    from pharmacolib.pk.review_text import _numbers_ok
    fact_text = facts(rec, drug, _excerpts(text, rec))
    h = hashlib.sha1(fact_text.encode("utf-8")).hexdigest()[:16]
    prev = previous or {}
    if prev.get("facts_hash") == h and prev.get("summary") and \
            (prev.get("written_by") or {}).get("model") == written_by.get("model"):
        return prev
    note = ""
    for _ in range(2):
        try:
            raw = make_backend_fn().complete_json(SYSTEM, "RECORD:\n" + fact_text + note, SCHEMA)
            s = str(json.loads(raw[raw.find("{"):raw.rfind("}") + 1]).get("summary") or "").strip()
        except Exception as e:
            print(f"[pd_summary]   LLM call failed ({type(e).__name__})", flush=True)
            return None
        bad = _numbers_ok(s, fact_text)
        if s and not bad:
            return {"summary": s[:700], "written_by": written_by,
                    "written_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                    "facts_hash": h}
        note = (f"\n\nYOUR PREVIOUS ANSWER: {s!r}\nIt used numbers that are not in the record "
                f"or the excerpts: {', '.join(bad[:5])}. Use only numbers given there.")
    return None


def run_drug(drug: str, *, make_backend_fn, written_by: dict, force: bool = False) -> int:
    from pharmacolib import paths
    from pharmacolib.pk import metabolite_topology
    d = paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", drug.lower()).strip("_"))
    if not d:
        return 0
    pdir = d / "papers"
    f = pdir / "_interpretpd.yaml"
    if not f.is_file():
        return 0
    recs = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    out_f = pdir / OUTPUT
    out = (yaml.safe_load(out_f.read_text(encoding="utf-8")) or {}) if out_f.is_file() else {}
    texts: dict = {}
    n = 0
    for key, rec in sorted(recs.items()):
        if not isinstance(rec, dict) or str(rec.get("status") or "") == "rejected":
            continue
        stem = str(rec.get("stem") or key.split("::")[0])
        if stem not in texts:
            t = metabolite_topology.paper_text(d / "extracted", stem)
            if not t:
                ab = pdir / f"{stem}_abstract.txt"
                t = ab.read_text(encoding="utf-8", errors="replace") if ab.is_file() else ""
            texts[stem] = t
        got = summarise(rec, drug, texts[stem], make_backend_fn=make_backend_fn,
                        written_by=written_by, previous=None if force else out.get(key))
        if got and got is not out.get(key):
            out[key] = got
            n += 1
            print(f"[pd_summary] {drug}/{key}: {got['summary']}", flush=True)
    if n:
        out_f.write_text(yaml.safe_dump(out, sort_keys=True, allow_unicode=True, width=120),
                         encoding="utf-8")
    return n


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug", action="append")
    g.add_argument("--source")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model", default="qwen3.8:27b-mtp-q8_0")
    ap.add_argument("--ollama-url", default=ollama_host())
    ap.add_argument("--force", action="store_true", help="ignore cached summaries")
    ap.add_argument("--workers", type=int, default=1,
                    help="drugs in parallel (a hosted API takes several; a local host 1)")
    a = ap.parse_args()
    from pharmacolib import paths
    from pharmacolib.pk.agent import make_backend
    from pharmacolib.pk.review_text import written_by_label
    drugs = a.drug or [p.name[len("drug_"):] for p in paths.resolve_source_dirs(a.source)
                       if (p / "papers" / "_interpretpd.yaml").is_file()]
    who = written_by_label(a.backend, a.model, a.ollama_url)
    make = lambda: make_backend(a.backend, a.model, a.ollama_url)  # noqa: E731
    print(f"[pd_summary] {len(drugs)} drug(s) with PD records; text by {who['model']} "
          f"({who['host']}), {a.workers} worker(s)", flush=True)

    def one(dr: str) -> int:
        try:
            return run_drug(dr, make_backend_fn=make, written_by=who, force=a.force)
        except Exception as e:
            print(f"[pd_summary] {dr}: FAILED {type(e).__name__}: {e}", flush=True)
            return 0
    if a.workers > 1:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(a.workers) as ex:
            total = sum(ex.map(one, drugs))
    else:
        total = sum(one(dr) for dr in drugs)
    print(f"[pd_summary] {total} summary(ies) written across {len(drugs)} drug(s) "
          f"by {who['model']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
