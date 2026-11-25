"""The doses a paper's patients actually received — read by the LLM from the paper's prose.

    python -m pharmacolib.pk.doses --drug tolvaptan          # stamp cached records
    python -m pharmacolib.pk.doses --source ddd --force

WHY

Every model was simulated at a default 100 mg (10 mg IV): the dose is not a model parameter, so
no parameter table carries it — but almost every paper states it in its Methods ("patients
received 75 mg once daily", "single oral doses of 15, 30 and 60 mg", "5 mg/kg infused over
1 h"). A curve at 100 mg of a drug given at 2 mg is not the paper's curve, and the simulator
cannot offer the doses the model was fitted to.

WHAT

One LLM call per paper, from the paragraphs that mention a dose, stamps every record of the
paper with

    doses: {values: [15, 30, 60], unit: "mg", kind: "discrete" | "range",
            values_mg: [15.0, 30.0, 60.0], route: "oral",
            regimen: "single" | "multiple", interval_h: 24 | null, evidence: "..."}

values as printed; values_mg per 70 kg for a weight-based dose (mg/kg) and scaled for µg / g.
The engineer takes the paper's dose — the lowest of several — as the model's default; the web
simulator offers exactly the listed doses (kind 'discrete'), a slider between the two ends
(kind 'range'), else the usual 0.1–4× slider around the default. No dose in the
paper → no `doses`, and default_dose() falls back to the drug's WHO ATC defined daily dose for
the route (sources/atc.yaml: oral 'O', parenteral 'P'), and only then to the library's
100 mg oral / 10 mg IV.
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import json
import re
import sys

_DOSE_WORDS = re.compile(r"\b(?:dose[sd]?|dosing|administ\w*|received|given|infus\w*|inject\w*|"
                         r"tablet|capsule|once daily|twice daily|b\.?i\.?d|q\.?d|q\d+h|loading|"
                         r"maintenance|regimen)\b", re.I)
_AMOUNT = re.compile(r"\d\s*(?:mg|µg|μg|ug|mcg|g|mmol|IU|units?)\b", re.I)
_TO_MG = {"mg": 1.0, "g": 1000.0, "µg": 1e-3, "μg": 1e-3, "ug": 1e-3, "mcg": 1e-3}
WEIGHT_KG = 70.0

_SYSTEM = (
    "You read the methods of a pharmacokinetic study and report the doses its subjects "
    "received — the doses the population PK model was fitted to. Give the distinct dose "
    "amounts of the parent drug per administration (a loading dose and a maintenance dose "
    "are two values; a dose-escalation study lists each level), the unit as printed (mg, "
    "µg, g, mg/kg, mg/m2, IU …), the route (oral, iv, sc, im, inhaled, transdermal, other), "
    "regimen 'single' or 'multiple', the dosing interval in hours if multiple, and the "
    "sentence you took them from. kind: 'discrete' when the paper lists the doses given, "
    "'range' when it gives only the ends of a range ('0.15–12 mg' -> values [0.15, 12]). "
    "If the population is named, report the doses of THAT "
    "population. If the paper states no dose, return an empty values list. JSON only.")
_SCHEMA = {
    "type": "object",
    "properties": {"values": {"type": "array", "items": {"type": "number"}},
                   "unit": {"type": "string"},
                   "route": {"type": "string"},
                   "regimen": {"type": "string", "enum": ["single", "multiple", "unknown"]},
                   "interval_h": {"type": ["number", "null"]},
                   "kind": {"type": "string", "enum": ["discrete", "range"]},
                   "evidence": {"type": "string"}},
    "required": ["values", "unit", "kind", "route", "regimen", "interval_h", "evidence"],
}


def _excerpts(text: str, limit: int = 5000) -> str:
    paras = [x.strip() for x in re.split(r"\n\s*\n|(?<=\.)\s{2,}", text or "") if x.strip()]
    scored = []
    for i, p in enumerate(paras):
        s = len(_DOSE_WORDS.findall(p)) + 2 * len(_AMOUNT.findall(p))
        if s >= 3:
            scored.append((-s, i, p[:1000]))
    picked, used = [], 0
    for _, i, p in sorted(scored):
        if used + len(p) <= limit:
            picked.append((i, p))
            used += len(p)
    return "\n\n".join(p for _, p in sorted(picked))


def to_mg(value: float, unit: str, weight_kg: float = WEIGHT_KG) -> float | None:
    """mg for a printed dose; a per-kg dose is for a *weight_kg* adult; None for a unit that
    is not a mass (IU, mmol, mg/m2 without a body surface)."""
    u = str(unit or "").strip().lower().replace(" ", "")
    per_kg = u.endswith("/kg")
    base = u[:-3] if per_kg else u
    f = _TO_MG.get(base)
    if f is None:
        return None
    return float(value) * f * (weight_kg if per_kg else 1.0)


def extract(paper_text: str, *, population: str = "", make_backend_fn) -> dict | None:
    """The paper's doses, or None (no backend, no dose prose, or no dose stated)."""
    if make_backend_fn is None:
        return None
    ex = _excerpts(paper_text)
    if not ex:
        return None
    user = (f"POPULATION OF THIS MODEL: {population or 'as in the paper'}\n\n"
            f"PAPER TEXT (excerpts):\n{ex}")
    try:
        raw = make_backend_fn().complete_json(_SYSTEM, user, _SCHEMA)
        a = json.loads(raw[raw.find("{"):raw.rfind("}") + 1])
    except Exception:
        return None
    vals = []
    for v in a.get("values") or []:
        try:
            v = float(v)
        except (TypeError, ValueError):
            continue
        if v > 0 and v not in vals:
            vals.append(v)
    if not vals:
        return None
    unit = str(a.get("unit") or "mg").strip()
    mg = [to_mg(v, unit) for v in vals]
    kind = a.get("kind") if a.get("kind") in ("discrete", "range") else "discrete"
    if len(vals) != 2:
        kind = "discrete"                             # a range has exactly two ends
    out = {"values": sorted(vals), "unit": unit, "kind": kind,
           "values_mg": sorted(round(x, 6) for x in mg if x) if all(mg) else [],
           "route": str(a.get("route") or "").lower(),
           "regimen": a.get("regimen") or "unknown",
           "interval_h": a.get("interval_h"),
           "evidence": str(a.get("evidence") or "")[:300]}
    return out


def default_mg(record: dict) -> float | None:
    """The dose a model of this record simulates by default: the paper's, the lowest of
    several. None when the paper gave none in mass units."""
    mg = ((record.get("doses") or {}).get("values_mg")) or []
    return float(min(mg)) if mg else None


_ATC_UNIT_MG = {"mg": 1.0, "g": 1000.0, "mcg": 1e-3, "ug": 1e-3, "µg": 1e-3}


def atc_ddd_mg(drug: str, *, parenteral: bool) -> tuple[float, str] | None:
    """(mg, 'WHO ATC DDD 30 mg oral (C03XA01)') — the drug's defined daily dose for the route,
    the smallest when several ATC codes carry one; None without a mass-unit DDD for it. DDD
    is the WHO's assumed average maintenance dose per day for the main indication in adults:
    an approved-range dose, not the paper's, used only when the paper gave none."""
    import yaml
    from pharmacolib import paths
    d = paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", str(drug).lower()).strip("_"))
    f = d / "sources" / "atc.yaml" if d else None
    if not f or not f.is_file():
        return None
    try:
        rows = yaml.safe_load(f.read_text(encoding="utf-8")) or []
    except (OSError, yaml.YAMLError):
        return None
    want = "P" if parenteral else "O"
    best = None
    rows = rows if isinstance(rows, list) else [rows]
    for r in rows:
        if str(r.get("adm_r") or "").strip() != want:
            continue
        k = _ATC_UNIT_MG.get(str(r.get("uom") or "").strip().lower())
        try:
            mg = float(r.get("ddd")) * k if k else None
        except (TypeError, ValueError):
            mg = None
        if mg and mg > 0 and (best is None or mg < best[0]):
            best = (mg, f"WHO ATC DDD {mg:g} mg {'parenteral' if parenteral else 'oral'} "
                        f"({r.get('atc_code')})")
    return best


def default_dose(record: dict, drug: str, *, iv: bool) -> tuple[float, str]:
    """(mg, source) the model simulates by default: the paper's dose (the lowest of several),
    a dose-power reference in the record ('(Dose/30)' → 30 mg), the WHO ATC DDD for the route,
    else the library's 100 mg oral / 10 mg IV."""
    mg = default_mg(record)
    if mg:
        return mg, "paper"
    ba = (record or {}).get("bioavailability") or {}
    m = re.search(r"dose\s*/\s*(\d+(?:\.\d+)?)", str(ba.get("value_expression") or ""), re.I)
    # A reference dose is printed in the paper's dose unit, which the expression does not say:
    # prednisolone Bouazza_2025 '(Dose/80000)' is 80 mg in µg, and read as mg it simulated
    # 80 g. Above 5 g it is not a plausible single dose in mg, so it is not used.
    if m and float(m.group(1)) <= 5000:
        return float(m.group(1)), "paper (dose-power reference)"
    atc = atc_ddd_mg(drug, parenteral=iv) if drug else None
    if atc:
        return atc
    return (10.0, "library default") if iv else (100.0, "library default")


# ── backfill CLI ─────────────────────────────────────────────────────────────────────────

def backfill(drug: str, *, make_backend_fn, force: bool = False) -> int:
    import yaml
    from pharmacolib.pk import metabolite_topology
    from pharmacolib.pk import scholarv2 as v2
    pdir = v2.papers_dir(drug)
    f = pdir / v2.INTERPRET_FILE
    if not f.is_file():
        return 0
    cache = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    by_stem: dict[str, dict | None] = {}
    found: dict[str, dict] = {}
    n = 0
    for key, rec in cache.items():
        if not isinstance(rec, dict) or not rec.get("parameters"):
            continue
        if rec.get("doses") and not force:
            continue
        stem = key.split("::", 1)[0]
        pop = str(rec.get("population") or "")
        k2 = f"{stem}|{pop}"
        if k2 not in by_stem:
            text = metabolite_topology.paper_text(pdir.parent / "extracted", stem)
            if not text:
                ab = pdir / f"{stem}_abstract.txt"
                text = ab.read_text(encoding="utf-8", errors="replace") if ab.is_file() else ""
            by_stem[k2] = extract(text, population=pop, make_backend_fn=make_backend_fn)
        d = by_stem[k2]
        if d:
            found[key] = d
        print(f"[doses] {drug}/{key}: "
              + (f"{d['values']} {d['unit']} {d['route']} {d['regimen']}" if d else "none stated"),
              flush=True)
    if not found:
        return 0
    # Re-read just before writing and set ONLY `doses`: a group run may have rewritten this
    # cache during the LLM calls above, and writing the copy read at the start would drop it.
    fresh = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    for key, d in found.items():
        if isinstance(fresh.get(key), dict):
            fresh[key]["doses"] = d
            n += 1
    f.write_text(yaml.safe_dump(fresh, sort_keys=False, allow_unicode=True, width=120),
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
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--reverse", action="store_true",
                    help="walk the drugs from the end — a second copy on another host splits "
                         "a pass; each skips records the other has already stamped")
    args = ap.parse_args()
    from pharmacolib import paths
    from pharmacolib.pk import scholarv2 as v2
    drugs = args.drug or [p.name[len("drug_"):] for p in paths.resolve_source_dirs(args.source)
                           if (p / "papers" / v2.INTERPRET_FILE).is_file()]
    if args.reverse:
        drugs = drugs[::-1]
    make = lambda: v2.make_backend(args.backend, args.model, args.ollama_url)  # noqa: E731
    total = 0
    for d in drugs:
        try:
            total += backfill(d, make_backend_fn=make, force=args.force)
        except Exception as e:                      # one drug's bad cache must not stop a pass
            print(f"[doses] {d}: FAILED {type(e).__name__}: {e}", flush=True)
    print(f"[doses] {total} record(s) stamped across {len(drugs)} drug(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
