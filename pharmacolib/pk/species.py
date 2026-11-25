"""The species a paper's PK / PD / PGx data were measured in.

    python -m pharmacolib.pk.species --source ddd        # counts per species
    python -m pharmacolib.pk.species --drug amoxicillin  # per paper

WHY. The KB is built for human medicines, but the literature a drug pulls in is not only
human: amoxicillin's popPK includes "Pharmacokinetics of Amoxicillin in the Cat", quinidine's
a Thoroughbred racehorse model, and about half of the PD records are rat/mouse or in-vitro
work. The model and its simulation stay useful — a veterinary popPK model is still a
popPK model — but a reader must see at a glance that it does not describe people.

WHERE THE ANSWER COMES FROM — an LLM reading the paper, in order:
  1. papers/_species.yaml — this module's own pass (`--backfill`): one small call per paper
     on its title + abstract, answering {species, p_nonhuman, evidence}. The evidence must be
     a phrase copied from that text (checked), p_nonhuman is the model's probability that
     the data are not from people. Run by run-group.sh / run-panel.sh after the reviewer for
     every paper behind a record that has no LLM answer yet.
  2. the popPK relevance screen (pk.screen, _pk_relevance.yaml) — the same call that scores
     relevance also answers species and p_nonhuman, so a screened paper costs nothing more.
  3. the popPK screen's own `species` field (scholarv2, _screenv2.yaml).
  4. only when no LLM has answered: the deterministic rules in classify() on title and
     abstract, stamped source='rules'. They are also kept beside every LLM answer as an
     independent second opinion ('rules' in the result), so a disagreement is visible.
Species is a property of the study, not of the domain: a paper's PD and PGx records inherit
it. A guideline-derived PGx record (CPIC/DPWG, no paper) is human.

Known limits of the text rules: a paper about a fish- or hamster-derived MATERIAL (fish
protein hydrolysate, CHO cells) reads as that animal, and 'human + animal' mixes real
translational studies with papers that only name an animal source.
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import collections
import re
from pathlib import Path

import yaml

HUMAN = "human"
MIXED = "human + animal"
IN_VITRO = "in vitro"
UNKNOWN = "unknown"

# (label, pattern) — first match wins on a tie
_ANIMALS = [(a, re.compile(r, re.I)) for a, r in (
    ("rat", r"\brats?\b|sprague[- ]dawley|\bwistar\b"),
    ("mouse", r"\bmice\b|\bmouse\b|\bmurine\b"),
    ("dog", r"\bdogs?\b|\bbeagles?\b|\bcanines?\b|\bpupp(?:y|ies)\b"),
    ("cat", r"\bcats?\b|\bfelines?\b|\bkittens?\b"),
    ("horse", r"\bhorses?\b|\bracehorses?\b|\bequines?\b|\bfoals?\b|\bmares?\b|\bpon(?:y|ies)\b|\bdonkeys?\b"),
    ("cattle", r"\bcattle\b|\bcows?\b|\bcalf\b|\bcalves\b|\bbovine\b|\bheifers?\b|\bsteers?\b|\bbuffalo(?:es)?\b"),
    ("sheep", r"\bsheep\b|\bovine\b|\blambs?\b|\bewes?\b"),
    ("goat", r"\bgoats?\b|\bcaprine\b"),
    ("pig", r"\bpigs?\b|\bswine\b|\bporcine\b|\bpiglets?\b|\bminipigs?\b"),
    ("rabbit", r"\brabbits?\b"),
    ("monkey", r"\bmonkeys?\b|\bmacaques?\b|\bcynomolgus\b|\brhesus\b|\bbaboons?\b|\bmarmosets?\b|non-?human primates?"),
    ("guinea pig", r"\bguinea[- ]pigs?\b"),
    ("bird", r"\bchickens?\b|\bbroilers?\b|\bpoultry\b|\bhens?\b|\bturkeys?\b|\bducks?\b|\bpigeons?\b|\bparrots?\b|\bbirds?\b|\bavian\b|\bquails?\b"),
    ("fish", r"\bfish\b|\bsalmon\b|\btrout\b|\btilapia\b|\bcatfish\b|\bzebrafish\b|\bcarp\b"),
    ("camelid", r"\bcamels?\b|\balpacas?\b|\bllamas?\b|\bdromedar\w*"),
    ("reptile", r"\bturtles?\b|\btortoises?\b|\blizards?\b|\bsnakes?\b|\biguanas?\b|\breptil\w*"),
    ("other animal", r"\bhamsters?\b|\bferrets?\b|\bgerbils?\b|\belephants?\b|\bdeer\b|\bkoalas?\b|\bdolphins?\b|\bwhales?\b|\bpenguins?\b|\bfrogs?\b|\brodents?\b|\bmink\b"),
)]
_HUMAN = re.compile(
    r"\bpatients?\b|\bvolunteers?\b|\bhealthy (?:subjects|adults|participants|men|women|males|females)\b|"
    r"\bhumans?\b|\bchildren\b|\binfants?\b|\bneonates?\b|\bnewborns?\b|\badolescents?\b|\bpaediatric|"
    r"\bpediatric|\bpregnan|\bwomen\b|\bmen\b|\belderly\b|\bparticipants?\b|\bsubjects\b|"
    r"\bclinical (?:trial|study)\b|\bpopulation pharmacokinetic|\bphase (?:i|ii|iii|1|2|3)\b|"
    r"\bpersons?\b|\bindividuals\b", re.I)
_IN_VITRO = re.compile(r"\bin vitro\b|\bmicrosom|\bhepatocytes\b|\bcell lines?\b|\bcultured cells\b", re.I)


OTHER_ANIMAL = "other animal"
OTHER_ORGANISM = "other organism"


def normalise(answer: str | None) -> str | None:
    """A screen's free species answer ('Sprague-Dawley rats', 'healthy volunteers',
    'canine', 'human + animal', 'other organism (E. coli)') → a label, or None when it says
    nothing ('unknown', 'not stated'). The organism an 'other …' answer names is kept only in
    the stored raw answer; the label stays one of a closed set."""
    s = str(answer or "").strip().lower()
    if not s or s in ("unknown", "none", "n/a", "not stated", "not reported", "other"):
        return None
    if s.startswith(OTHER_ORGANISM) or re.match(r"(?:bacteri|fung|plant|yeast|micro)", s):
        return OTHER_ORGANISM
    humanish = re.search(r"\bhuman|\bpatients?\b|\bvolunteers?\b|\bpeople\b|\bman\b|"
                         r"\bwomen\b|\badults?\b|\bchildren\b", s)
    animal = next((a for a, r in _ANIMALS if r.search(s)), None)
    if humanish:
        # 'human + animal', 'humans and rats' — both reported
        return MIXED if (animal or re.search(r"\banimals?\b|\bboth\b", s)) else HUMAN
    if re.search(r"in vitro|cells?\b|microsom", s):
        return IN_VITRO
    if s.startswith(OTHER_ANIMAL):
        return animal if animal and animal != OTHER_ANIMAL else OTHER_ANIMAL
    return animal or OTHER_ANIMAL


def classify(title: str, abstract: str) -> str:
    """Species from a paper's title and abstract (see the module docstring)."""
    t, a = title or "", abstract or ""
    in_title = [n for n, r in _ANIMALS if r.search(t)]
    if in_title:
        return in_title[0] if not _HUMAN.search(t) else MIXED
    hits = collections.Counter({n: len(r.findall(a)) for n, r in _ANIMALS})
    hits = +hits
    h = 3 * len(_HUMAN.findall(t)) + len(_HUMAN.findall(a))
    if hits:
        top, k = hits.most_common(1)[0]
        if not h or k > h:
            return top
        return HUMAN if h >= 2 * k else MIXED
    if h:
        return HUMAN
    if _IN_VITRO.search(t + " " + a):
        return IN_VITRO
    return UNKNOWN


def is_human(label: str | None) -> bool:
    return label in (HUMAN, UNKNOWN, None, "")


OUTPUT = "_species.yaml"
SYSTEM = (
    "You read the TITLE and ABSTRACT of one scientific paper and say in which species its "
    "pharmacokinetic, pharmacodynamic or pharmacogenomic data were measured. Veterinary and "
    "preclinical studies are common (cats, dogs, horses, cattle, goats, rats, mice) — do not "
    "assume human. species is one of: human, rat, mouse, dog, cat, horse, cattle, sheep, goat, "
    "pig, rabbit, monkey, bird, fish, other animal (name it), other organism (bacteria, "
    "fungi, plants — name it), in vitro (cells, tissue, microsomes only), human + animal "
    "(the paper reports both human and animal data), unknown (the text does not say). "
    "p_nonhuman is your probability 0.0-1.0 that the data are NOT from human subjects. "
    "evidence is the SHORT phrase copied verbatim from the text that decided it (e.g. "
    "'in six healthy cats'), or '' when nothing does. JSON only.")
SCHEMA = {"type": "object",
          "properties": {"species": {"type": "string"}, "p_nonhuman": {"type": "number"},
                         "evidence": {"type": "string"}},
          "required": ["species", "p_nonhuman", "evidence"]}


def _read_yaml(f: Path) -> dict:
    try:
        return (yaml.load(f.read_text(encoding="utf-8"), Loader=yaml.CSafeLoader) or {}) \
            if f.is_file() else {}
    except (OSError, yaml.YAMLError):
        return {}


def _title_abstract(pdir: Path, base: str) -> tuple[str, str]:
    for key in (base, re.sub(r"_\d+$", "", base)):
        md = _read_yaml(pdir / f"{key}_metadata.yaml")
        if md:
            title, abstract = str(md.get("title") or ""), str(md.get("abstract") or "")
            if not abstract and (pdir / f"{base}_abstract.txt").is_file():
                abstract = (pdir / f"{base}_abstract.txt").read_text(encoding="utf-8",
                                                                     errors="replace")
            return title, abstract
    return "", ""


def ask(title: str, abstract: str, *, make_backend_fn) -> dict | None:
    """One LLM call → {species, p_nonhuman, evidence, evidence_found}. None when there is
    nothing to read or the call fails."""
    import json
    if not (title or abstract).strip():
        return None
    try:
        raw = make_backend_fn().complete_json(
            SYSTEM, f"TITLE: {title}\n\nABSTRACT: {abstract[:4000]}", SCHEMA)
        d = json.loads(raw[raw.find("{"):raw.rfind("}") + 1])
    except Exception as e:
        print(f"[species]   LLM call failed ({type(e).__name__})", flush=True)
        return None
    lab = normalise(d.get("species")) or UNKNOWN
    try:
        p = max(0.0, min(1.0, float(d.get("p_nonhuman"))))
    except (TypeError, ValueError):
        p = None
    ev = str(d.get("evidence") or "").strip()
    found = bool(ev) and re.sub(r"\s+", " ", ev.lower()) in re.sub(
        r"\s+", " ", (title + " " + abstract).lower())
    return {"species": lab, "answer": str(d.get("species") or "")[:80], "p_nonhuman": p,
            "evidence": ev[:200], "evidence_found": found}


class PaperSpecies:
    """Per-drug lookup {stem: {'species', 'source', 'p_nonhuman'?, 'rules'}}; reads the
    caches once per drug directory."""

    def __init__(self, drug_dir: Path):
        self.dir = Path(drug_dir)
        self._files: dict = {}
        self._cache: dict = {}

    def _f(self, name: str) -> dict:
        if name not in self._files:
            self._files[name] = _read_yaml(self.dir / "papers" / name)
        return self._files[name]

    def of(self, stem: str | None, *, guideline: bool = False) -> dict:
        if guideline:
            return {"species": HUMAN, "source": "guideline"}
        base = re.sub(r"::.*$", "", str(stem or ""))
        if base in self._cache:
            return self._cache[base]
        title, abstract = _title_abstract(self.dir / "papers", base)
        rules = classify(title, abstract)
        got = None
        keys = (base, re.sub(r"_\d+$", "", base))
        for fname, field, source in ((OUTPUT, "species", "llm"),
                                     ("_pk_relevance.yaml", "species", "relevance screen"),
                                     ("_screenv2.yaml", "species", "popPK screen")):
            for key in keys:
                e = self._f(fname).get(key)
                lab = (normalise(e.get("answer") or e.get(field))
                       if isinstance(e, dict) else None)
                if lab:
                    got = {"species": lab, "source": source,
                           **({"p_nonhuman": e["p_nonhuman"]}
                              if isinstance(e.get("p_nonhuman"), (int, float)) else {}),
                           **({"model": (e.get("written_by") or {}).get("model")}
                              if e.get("written_by") else {})}
                    break
            if got:
                break
        if got is None:
            got = {"species": rules, "source": "rules"}
        got["rules"] = rules
        self._cache[base] = got
        return got


_STATS: dict = {}


def species_stats(refresh: bool = False) -> dict:
    """{species: {'popPK': n, 'PD': n, 'PGx': n}} over every ACCEPTED record in the KB
    (popPK/PD 'extracted', PGx 'extracted' or 'guideline_estimate'), each counted by its
    paper's species. Computed once per process (the docs ledger asks twice)."""
    if _STATS and not refresh:
        return _STATS["v"]
    from pharmacolib import paths
    out: dict = collections.defaultdict(lambda: {"popPK": 0, "PD": 0, "PGx": 0})
    for d in paths.iter_drug_dirs():
        p = d / "papers"
        files = [(dom, p / fn) for dom, fn in (("popPK", "_validatev2.yaml"),
                                              ("PD", "_interpretpd.yaml"),
                                              ("PGx", "_interpretpgx.yaml"))]
        if not any(f.is_file() for _, f in files):
            continue
        ps = PaperSpecies(d)
        for dom, f in files:
            for k, r in _read_yaml(f).items():
                if not isinstance(r, dict):
                    continue
                st = ((r.get("scholar_validation") or {}).get("provisional_status")
                      if dom == "popPK" else r.get("status"))
                if st not in ("extracted", "guideline_estimate"):
                    continue
                g = r.get("source") == "guideline_derived" or st == "guideline_estimate"
                out[ps.of(r.get("stem") or k, guideline=g)["species"]][dom] += 1
    _STATS["v"] = dict(out)
    return _STATS["v"]


def backfill_drug(drug_dir: Path, *, make_backend_fn, written_by: dict,
                  all_papers: bool = False, force: bool = False,
                  reask: str | None = None) -> int:
    """Ask the LLM for every paper behind a record (or every paper with --all) that has no
    LLM species answer yet. Merge-safe: re-reads the file before writing."""
    from datetime import datetime, timezone
    pdir = Path(drug_dir) / "papers"
    if all_papers:
        stems = {f.name[:-len("_metadata.yaml")] for f in pdir.glob("*_metadata.yaml")}
    else:
        stems = set()
        for fn in ("_validatev2.yaml", "_interpretpd.yaml", "_interpretpgx.yaml"):
            for k, r in _read_yaml(pdir / fn).items():
                if isinstance(r, dict) and not (r.get("source") == "guideline_derived"
                                                or r.get("status") == "guideline_estimate"):
                    stems.add(re.sub(r"::.*$", "", str(r.get("stem") or k)))
    have = PaperSpecies(drug_dir)
    new: dict = {}
    own = _read_yaml(pdir / OUTPUT)
    for stem in sorted(stems):
        if reask:
            # re-ask only this pass's own answers whose stored label matches (a label fix
            # that needs the raw answer, which older entries did not keep)
            e = own.get(stem)
            if not (isinstance(e, dict) and not e.get("answer")
                    and re.search(reask, str(e.get("species") or ""))):
                continue
        elif not force and have.of(stem)["source"] != "rules":
            continue
        title, abstract = _title_abstract(pdir, stem)
        got = ask(title, abstract, make_backend_fn=make_backend_fn)
        if got:
            new[stem] = {**got, "written_by": written_by,
                         "written_at": datetime.now(timezone.utc).isoformat(timespec="seconds")}
            print(f"[species] {Path(drug_dir).name[5:]}/{stem}: {got['species']} "
                  f"(p_nonhuman={got['p_nonhuman']}) {got['evidence']!r}", flush=True)
    if new:
        out = _read_yaml(pdir / OUTPUT)
        out.update(new)
        (pdir / OUTPUT).write_text(yaml.safe_dump(out, sort_keys=True, allow_unicode=True,
                                                  width=120), encoding="utf-8")
    return len(new)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug")
    g.add_argument("--source")
    ap.add_argument("--backfill", action="store_true",
                    help="ask the LLM for papers behind records that have no LLM answer")
    ap.add_argument("--all-papers", action="store_true", help="with --backfill: every paper")
    ap.add_argument("--force", action="store_true", help="with --backfill: re-ask all")
    ap.add_argument("--reask", metavar="REGEX",
                    help="with --backfill: re-ask only own answers whose stored label matches "
                         "and that carry no raw answer (e.g. '^human$|^other animal')")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model", default="qwen3.8:27b-mtp-q8_0")
    ap.add_argument("--ollama-url", default=ollama_host())
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args()
    from pharmacolib import paths
    dirs = ([paths.find_drug_dir("drug_" + re.sub(r"[^a-z0-9]+", "_", a.drug.lower()).strip("_"))]
            if a.drug else paths.resolve_source_dirs(a.source))
    dirs = [d for d in dirs if d]
    if a.backfill:
        from pharmacolib.pk.agent import make_backend
        from pharmacolib.pk.review_text import written_by_label
        who = written_by_label(a.backend, a.model, a.ollama_url)
        make = lambda: make_backend(a.backend, a.model, a.ollama_url)  # noqa: E731

        def one(d):
            try:
                return backfill_drug(d, make_backend_fn=make, written_by=who,
                                     all_papers=a.all_papers, force=a.force, reask=a.reask)
            except Exception as e:
                print(f"[species] {d.name}: FAILED {type(e).__name__}: {e}", flush=True)
                return 0
        if a.workers > 1:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(a.workers) as ex:
                n = sum(ex.map(one, dirs))
        else:
            n = sum(one(d) for d in dirs)
        print(f"[species] {n} paper(s) answered by {who['model']} across {len(dirs)} drug(s)")
        return 0
    count, disagree = collections.Counter(), 0
    for d in dirs:
        ps = PaperSpecies(d)
        stems = {f.name[:-len("_metadata.yaml")] for f in (d / "papers").glob("*_metadata.yaml")}
        for s in sorted(stems):
            r = ps.of(s)
            count[(r["species"], r["source"])] += 1
            off = r["source"] != "rules" and r["rules"] != r["species"]
            disagree += off
            if a.drug:
                p = f" p_nonhuman={r['p_nonhuman']}" if "p_nonhuman" in r else ""
                print(f"{s:40s} {r['species']:16s} ({r['source']}{p})"
                      + (f"  [rules: {r['rules']}]" if off else ""))
    for (k, src), n in count.most_common():
        print(f"{n:6d}  {k:18s} {src}")
    print(f"LLM and rules disagree on {disagree} paper(s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
