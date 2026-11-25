"""LLM reading of DrugBank's ADME prose → the body sites each paragraph STATES.

adme_sites.TEXT_SITES matches organ keywords, which cannot tell a site from a mention:
semaglutide's route_of_elimination says "A smaller amount of 3.2% was found to be exhaled.
Hepatic impairment does not appear to affect the clearance", which made the liver an excretion
site and missed the lungs. Here an LLM reads each paragraph once, picks the sites from the same
tissue list (so the anatomogram and tables keep their vocabulary) and gives the phrase that
states each one. Answers are cached in adme_sites.TEXT_SITES_LLM, keyed by (process,
paragraph); adme_sites.text_sites reads the cache, so the docs build stays offline and
deterministic, and a paragraph not yet read keeps the keyword match.

    python -m pharmacolib.adme_text_llm --drug semaglutide
    python -m pharmacolib.adme_text_llm --all --backend ollama --model glm-5.3-flash \\
        --ollama-url https://ollama.com --workers 4        # scripts/runs/adme-text-llm-cloud.sh
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import json
import re
import threading

from pharmacolib import adme_sites as adme
from pharmacolib import paths

_VERB = {"absorption": "absorbed or taken up", "metabolism": "metabolised",
         "excretion": "eliminated or excreted (including exhaled, secreted into milk or bile)"}

# v2: v1 named 'blood' for "reaches peak plasma concentration" (an exposure, not a site) and split
# faecal elimination between bile duct and small intestine at random. Bump on every prompt change:
# a cached answer from an older prompt is re-read by the next run (and used until then).
PROMPT_VERSION = 2

SYSTEM = """You read ONE paragraph of DrugBank's {field} text for the drug {drug}.
List the body sites where the paragraph says {drug} (or its metabolites) is {verb}.
Choose each site ONLY from this list: {tissues}.
Map the paragraph's words to the list:
- urine / renal → kidney; exhaled / expired air / breath → lung; breast milk → mammary gland;
- faeces / stool / bile / biliary → bile duct, EXCEPT when the paragraph says the faecal drug is
  unabsorbed oral drug → small intestine;
- an oral (or gastrointestinal) dose being absorbed → small intestine; a topical, dermal or
  transdermal dose → skin; an intramuscular injection → skeletal muscle;
- first-pass / hepatic metabolism, liver enzymes (CYP…) → liver;
- metabolism by plasma or blood esterases, cholinesterases or red blood cells → blood.
A plasma or blood CONCENTRATION, Cmax, Tmax, AUC, half-life or bioavailability is an exposure,
NOT a site: never list blood (or any site) for it.
Do NOT list a site that is only MENTIONED: an organ impairment or disease that does or does not
change the drug's clearance ("hepatic impairment does not affect clearance"), a route that is
negligible or absent ("negligible fecal excretion", "minimal systemic absorption"), animal data,
a patient population, a comparison with another drug, the indication, or a study design.
If the paragraph states no site, return an empty list.
For each site give "quote": the shortest verbatim phrase (at most 25 words) of the paragraph
that states it."""

SCHEMA = {
    "type": "object",
    "properties": {"sites": {"type": "array", "items": {
        "type": "object",
        "properties": {"tissue": {"type": "string", "enum": sorted(adme.TEXT_TISSUES)},
                       "quote": {"type": "string"}},
        "required": ["tissue", "quote"]}}},
    "required": ["sites"],
}

_FIELD_LABEL = {"absorption": "Absorption", "metabolism": "Metabolism",
                "route_of_elimination": "Route of elimination"}
_lock = threading.Lock()


def _flat(s: str) -> str:
    return re.sub(r"\s+", " ", str(s or "")).strip()


def ask(drug: str, field: str, text: str, *, make_backend_fn) -> dict | None:
    """One call → {"sites": [{tissue, quote}]} with each quote checked against the paragraph
    (a quote not found verbatim is dropped, the site kept). None when the call fails."""
    process = adme._TEXT_FIELD_PROCESS[field]
    system = SYSTEM.format(field=_FIELD_LABEL[field], drug=drug, verb=_VERB[process],
                           tissues=", ".join(sorted(adme.TEXT_TISSUES)))
    try:
        raw = make_backend_fn().complete_json(system, f"PARAGRAPH:\n{text[:6000]}", SCHEMA)
        d = json.loads(raw[raw.find("{"):raw.rfind("}") + 1])
    except Exception as e:
        print(f"[adme-text]   {drug}/{field}: LLM call failed ({type(e).__name__})", flush=True)
        return None
    flat = _flat(text).lower()
    sites, seen = [], set()
    for x in d.get("sites") or []:
        t = str((x or {}).get("tissue") or "").strip().lower()
        if t not in adme.TEXT_TISSUES or t in seen:
            continue
        seen.add(t)
        q = _flat((x or {}).get("quote"))
        # the quote is checked here and NOT kept: it is DrugBank's wording, and this cache is
        # committed (data/adme/text_sites_llm.json) and the site is published — only whether
        # the paragraph states the site verbatim survives
        sites.append({"tissue": t, "stated": bool(q and q.lower() in flat)})
    return {"sites": sites}


def paragraphs(dirs=None) -> list[tuple[str, str, str]]:
    """[(drug name, field, text)] for every non-empty ADME paragraph of the KB's drugs (or of
    *dirs*), from the DrugBank harvest cache."""
    h = adme.harvest_drugbank()
    want = None
    if dirs is not None:
        want = {str((paths.load_manifest(d) or {}).get("drugbank_id") or "") for d in dirs}
    out = []
    for did, rec in sorted(h.items()):
        if want is not None and did not in want:
            continue
        for field in adme._TEXT_FIELD_PROCESS:
            t = (rec.get("text") or {}).get(field) or ""
            if t.strip():
                out.append((rec.get("name") or did, field, t))
    return out


def run(items, *, make_backend_fn, written_by: dict, force: bool = False, workers: int = 1,
        limit: int | None = None) -> int:
    cache = dict(adme.text_sites_llm_cache(reload=True))
    todo = []
    for drug, field, text in items:
        k = adme.text_key(text, adme._TEXT_FIELD_PROCESS[field])
        if force or k not in cache or cache[k].get("prompt") != PROMPT_VERSION:
            todo.append((k, drug, field, text))
    if limit:
        todo = todo[:limit]
    print(f"[adme-text] {len(todo)} paragraph(s) to read ({len(items) - len(todo)} cached) "
          f"with {written_by.get('model')}", flush=True)
    done = 0

    def save():
        adme.TEXT_SITES_LLM.parent.mkdir(parents=True, exist_ok=True)
        tmp = adme.TEXT_SITES_LLM.with_suffix(".tmp")
        tmp.write_text(json.dumps(cache, ensure_ascii=False, sort_keys=True, indent=0) + "\n",
                       encoding="utf-8")
        tmp.replace(adme.TEXT_SITES_LLM)

    def one(job):
        nonlocal done
        k, drug, field, text = job
        got = ask(drug, field, text, make_backend_fn=make_backend_fn)
        if got is None:
            return
        got.update({"drug": drug, "field": field, "written_by": written_by,
                    "prompt": PROMPT_VERSION})
        with _lock:
            cache[k] = got
            done += 1
            if done % 50 == 0:
                save()
                print(f"[adme-text] {done}/{len(todo)}", flush=True)

    if workers > 1:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(workers) as ex:
            list(ex.map(one, todo))
    else:
        for j in todo:
            one(j)
    save()
    adme.text_sites_llm_cache(reload=True)
    print(f"[adme-text] {done} paragraph(s) read → {adme.TEXT_SITES_LLM}", flush=True)
    return done


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug")
    g.add_argument("--source", help="a curated panel or 'all' (KB drugs)")
    g.add_argument("--all", action="store_true", help="every drug in the DrugBank harvest cache")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model", default="qwen3.8:27b-mtp-q8_0")
    ap.add_argument("--ollama-url", default=ollama_host())
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--force", action="store_true", help="re-read cached paragraphs")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--show", action="store_true", help="print keyword vs LLM sites, no calls")
    a = ap.parse_args()
    if a.drug:
        d = paths.find_drug_dir("drug_" + re.sub(r"[^a-z0-9]+", "_", a.drug.lower()).strip("_"))
        items = paragraphs([d] if d else [])
    elif a.source:
        items = paragraphs([d for d in paths.resolve_source_dirs(a.source) if d])
    else:
        items = paragraphs()
    if a.show:
        for drug, field, text in items:
            p = adme._TEXT_FIELD_PROCESS[field]
            kw = sorted({x["tissue"] for x in adme.text_sites_regex(text, p)})
            hit = adme.text_sites_llm_cache().get(adme.text_key(text, p))
            llm = sorted({x["tissue"] for x in (hit or {}).get("sites") or []}) if hit else "—"
            print(f"{drug:<28} {field:<20} keywords={kw}  llm={llm}")
        return 0
    from pharmacolib.pk.agent import make_backend
    from pharmacolib.pk.review_text import written_by_label
    who = written_by_label(a.backend, a.model, a.ollama_url)
    run(items, make_backend_fn=lambda: make_backend(a.backend, a.model, a.ollama_url),
        written_by=who, force=a.force, workers=a.workers, limit=a.limit)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
