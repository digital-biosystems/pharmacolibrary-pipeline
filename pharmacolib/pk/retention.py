"""
retention.py — a retention function read off an interpret record.

ICRP biokinetic models, whole-body counting and tissue depuration studies report disposition as

    R(t) = Σ A_i · exp(-λ_i t),        λ_i = ln2 / T_b,i

— pools with fractions and biological half-times, and no volume or clearance at all. A
compartmental template cannot be filled from that (every Pharmacolibrary compartment derives
C = M/V), so these records failed C0c and the engineer quarantined them on the library's stand-in
clearance. Pharmacolibrary's Pharmacokinetic.Models.TK_Retention builds exactly this form.

One reading, three consumers:
  * interpret sets topology 'retention' (`applies`);
  * validate asks whether every pool can be filled (`fit` → complete / missing);
  * the engineer fills TK_Retention from the same `fit`.

Cached interpret records keep the topology they were written with, so validate and the engineer
call `effective_topology`, which re-derives 'retention' from the numbers without a model call.
No module-level import of scholarv2 — it imports this one.
"""
from __future__ import annotations

import math
import re
from decimal import Decimal, InvalidOperation

LN2 = math.log(2)

# Phase i of a poly-exponential: its macro-rate, its phase half-life, its coefficient.
PHASES = (
    {"rate": "Q67", "half_life": "Q59", "coef": "Q415"},    # λ1 / t½α / A1 — the fast phase
    {"rate": "Q68", "half_life": "Q60", "coef": "Q416"},    # λ2 / t½β / A2
    {"rate": "Q418", "half_life": "Q89", "coef": "Q417"},   # λ3 / t½γ / A3
)
# One pool: kel or the terminal half-life, A = 1.
SINGLE = {"rate": "Q47", "half_life": "Q57"}

COEF_IDS = frozenset(p["coef"] for p in PHASES)
# a phase's half-life → the rate constant of the same phase
_RATE_OF_HALF_LIFE = {p["half_life"]: p["rate"] for p in PHASES} | {SINGLE["half_life"]: SINGLE["rate"]}
RATE_IDS = frozenset([p["rate"] for p in PHASES] + [SINGLE["rate"]])
HALF_LIFE_IDS = frozenset([p["half_life"] for p in PHASES] + [SINGLE["half_life"]])
KINETIC_IDS = RATE_IDS | HALF_LIFE_IDS

TOPOLOGY = "retention"

# A coefficient carries the unit its paper printed: a fraction, a percentage, or the measured
# quantity itself (Bq/g, mg/L). These say "a share of the intake".
_FRACTION_UNITS = {"", "1", "-", "fraction", "dimensionless", "unitless"}
_PERCENT_UNITS = {"%", "percent", "% of intake", "%id", "% id", "% of dose", "% dose"}

# A rate whose unit was INFERRED (implicit_units: "the popPK convention") can be off by a whole
# time unit. Jo_2024 (cesium-137, muscle) printed λ1 2.33 and λ2 0.11 with no unit; they were
# read as 1/h, while the same table's half-life is 0.30 d — ln2/0.30 d = 2.31/d, so the rates are
# per DAY and the model would have been 24× too fast. The half-life printed its unit, so it wins.
_TIME_UNIT_S = {"s": 1.0, "min": 60.0, "h": 3600.0, "d": 86400.0, "wk": 604800.0,
                "y": 365.25 * 86400.0}
_CONSISTENT = 0.03          # λ·t½ within 3 % of ln2 — before the printed precision is added


def _printed_rel_precision(value) -> float:
    """Half a unit in the last printed digit, relative: '0.11' → 0.005/0.11 = 4.5 %."""
    try:
        d = Decimal(str(value).replace("\u2212", "-").strip())
    except (InvalidOperation, ValueError):
        return 0.0
    if not d.is_finite() or d == 0:
        return 0.0
    return float(Decimal(5).scaleb(d.as_tuple().exponent - 1) / abs(d))


def ln2_tolerance(rate_value, half_life_value) -> float:
    """How far λ·t½ may sit from ln2 for this pair: 3 %, plus what the two printed values'
    rounding allows. Jo_2024 printed λ2 0.11 beside Tb2 6.54 d: ln2/6.54 = 0.106, printed to two
    figures as 0.11, so their product is 3.8 % off ln2 — rounding, not a different unit. Capped
    at 25 %: the nearest time units are 7× apart, so no cap below that can confuse them."""
    return min(0.25, _CONSISTENT + _printed_rel_precision(rate_value)
               + _printed_rel_precision(half_life_value))


def _num(x):
    try:
        v = float(str(x).replace("−", "-").strip())
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _own(p: dict, stem: str) -> bool:
    """A value this paper reported — not an orphan covariate placeholder, not another
    paper's review value."""
    if not isinstance(p, dict) or "orphan_covariate_effect" in p:
        return False
    if p.get("link_method") == "review_gapfill":
        origin = str(p.get("origin_stem") or "").split("::", 1)[0]
        if not origin or origin != str(stem or "").split("::", 1)[0]:
            return False
    return _num(p.get("value")) is not None


def _first(params: list, pid: str, stem: str) -> dict | None:
    return next((p for p in params if p.get("parameter_id") == pid and _own(p, stem)), None)


def _inferred(p: dict) -> bool:
    return str(p.get("unit_source") or "").startswith("inferred")


def _unit(p: dict) -> str:
    """The unit as PRINTED first: pint reads 'Bq/g-dry' as Bq/(d·g·ry), and two coefficients of
    one table share their printed unit whatever the canonical form made of it."""
    return str(p.get("unit_verbatim") or p.get("unit_canonical") or "").strip()


def _norm_unit(u: str) -> str:
    return re.sub(r"\s+", " ", str(u or "").strip().lower())


# ── routing ──────────────────────────────────────────────────────────────────────

def applies(params: list, *, stem: str = "", toxin: bool = False,
            has_volume: bool = False, has_clearance: bool = False) -> bool:
    """Is this record a retention function rather than a compartmental model?

    Never when the paper gave a volume or a clearance: then the compartmental template is
    fillable and is the better model. Otherwise the record needs an elimination rate or a
    half-life, and either the paper's own phase coefficients (A1, A2 … — a retention or
    depuration fit, whatever the substance) or a toxicological record, where a biological
    half-life with no volume IS the reported toxicokinetics.
    """
    if has_volume or has_clearance:
        return False
    params = params or []
    kinetic = any(_first(params, pid, stem) for pid in KINETIC_IDS)
    if not kinetic:
        return False
    coef = any(_first(params, pid, stem) for pid in COEF_IDS)
    return coef or bool(toxin)


def effective_topology(model: dict, *, toxin: bool = False, has_volume: bool = False,
                       has_clearance: bool = False) -> str:
    """The record's topology, with a cached '1C' that is really a retention function read as
    'retention'. Interpret writes 'retention' itself from now on; this keeps a record cached
    before that from being judged and built as a compartmental model it cannot fill."""
    topo = str((model or {}).get("topology_template") or "")
    if topo == TOPOLOGY:
        return topo
    if topo in ("", "1C") and applies(model.get("parameters") or [],
                                      stem=str(model.get("stem") or ""), toxin=toxin,
                                      has_volume=has_volume, has_clearance=has_clearance):
        return TOPOLOGY
    return topo


# ── the fit ──────────────────────────────────────────────────────────────────────

def _rate_unit_correction(rates: list[dict], half_lives: list[dict]) -> dict | None:
    """The factor that makes rates of INFERRED unit agree with half-lives of PRINTED unit.

    Applied only when the record as read is inconsistent (no λ·t½ pair within ln2_tolerance) and
    one whole time-unit factor makes at least one pair consistent — the factor that fixes the
    most pairs wins, a tie is left alone.

    A half-life is compared with the rate of ITS OWN PHASE (t½α with λ1, t½β with λ2 …). Only a
    half-life whose phase has no rate pairs with any rate: one linked as terminal can be the fast
    phase's (Jo_2024's cached 'Tb1 (day)' was linked t½z and is λ1's). Pairing everything with
    everything was tried and is wrong: a two-figure λ2 read per hour times the fast phase's t½
    in days landed 13 % from ln2, inside the rounding allowance, and the record was declared
    consistent as read.
    """
    r_inf = [r for r in rates if _inferred(r) and (_num(r.get("value_si")) or 0) > 0]
    t_exp = [t for t in half_lives if not _inferred(t) and (_num(t.get("value_si")) or 0) > 0]
    if not r_inf or not t_exp:
        return None

    def _partners(t: dict) -> list[dict]:
        rid = _RATE_OF_HALF_LIFE.get(t.get("parameter_id"))
        own = [r for r in r_inf if r.get("parameter_id") == rid]
        return own or r_inf

    def _hits(c: float) -> int:
        n = 0
        for t in t_exp:
            ts = _num(t["value_si"])
            if any(abs(LN2 / (_num(r["value_si"]) * c * ts) - 1.0)
                   <= ln2_tolerance(r.get("value"), t.get("value")) for r in _partners(t)):
                n += 1
        return n

    if _hits(1.0):
        return None                      # already consistent as read
    best: list[tuple[int, float, str, str]] = []
    for a, sa in _TIME_UNIT_S.items():   # read as 1/a, truly 1/b → SI rate × sa/sb
        for b, sb in _TIME_UNIT_S.items():
            if a == b:
                continue
            h = _hits(sa / sb)
            if h:
                best.append((h, sa / sb, a, b))
    if not best:
        return None
    best.sort(key=lambda x: -x[0])
    if len(best) > 1 and best[1][0] == best[0][0] and abs(best[1][1] - best[0][1]) > 1e-12:
        return None                      # two factors explain it equally — do not guess
    h, factor, a, b = best[0]
    return {"factor": factor, "read_as": f"1/{a}", "corrected_to": f"1/{b}",
            "consistent_half_lives": h,
            "evidence": [f"{t.get('label_verbatim') or t.get('name')} = {t.get('value')} "
                         f"{_unit(t)}" for t in t_exp][:3]}


def _fractions(coefs: list[dict]) -> tuple[list[float] | None, str, str]:
    """(fractions, basis, problem) from the phase coefficients, in phase order."""
    vals = [_num(c.get("value")) for c in coefs]
    if any(v is None or v < 0 for v in vals):
        return None, "", "a phase coefficient is not a non-negative number"
    units = [_norm_unit(_unit(c)) for c in coefs]
    total = sum(vals)
    if total <= 0:
        return None, "", "the phase coefficients sum to zero"
    if all(u in _FRACTION_UNITS | _PERCENT_UNITS for u in units):
        fr = [v / 100.0 if u in _PERCENT_UNITS else v for v, u in zip(vals, units)]
        s = sum(fr)
        if all(u in _FRACTION_UNITS for u in units) and abs(s - 100.0) <= 3.0:
            return [v / s for v in vals], "percentages of the intake (printed without a unit)", ""
        if s <= 1.02:
            if s > 1.0:
                return [v / s for v in fr], "fractions of the intake (rounding renormalised)", ""
            return fr, "fractions of the intake", ""
        return [v / s for v in fr], "relative magnitudes, normalised to their sum", ""
    if len(set(units)) == 1:
        return ([v / total for v in vals],
                f"coefficients in {_unit(coefs[0])} normalised to their sum — the pools describe "
                f"the measured curve's shape, C(t)/C(0), not a share of the intake", "")
    return None, "", f"the phase coefficients carry different units ({', '.join(sorted(set(units)))})"


def fit(record: dict) -> dict:
    """Everything TK_Retention needs from *record*, and what is missing.

    {n_pool, A, Tb_s, lambda_per_s, complete, missing, basis, notes, rate_unit_correction, inputs}
    """
    params = (record or {}).get("parameters") or []
    stem = str((record or {}).get("stem") or "")
    phases = []
    for ph in PHASES:
        r, t, c = (_first(params, ph["rate"], stem), _first(params, ph["half_life"], stem),
                   _first(params, ph["coef"], stem))
        if r or t or c:
            phases.append({"rate": r, "half_life": t, "coef": c, "ids": ph})
    single = None
    if not phases:
        r, t = _first(params, SINGLE["rate"], stem), _first(params, SINGLE["half_life"], stem)
        if r or t:
            single = {"rate": r, "half_life": t, "coef": None, "ids": SINGLE}
    notes: list[str] = []
    all_rates = [p for p in params if p.get("parameter_id") in RATE_IDS and _own(p, stem)]
    all_hl = [p for p in params if p.get("parameter_id") in HALF_LIFE_IDS and _own(p, stem)]
    corr = _rate_unit_correction(all_rates, all_hl)
    if corr:
        notes.append(f"rate constants read as {corr['read_as']} (unit inferred) are "
                     f"{corr['corrected_to']}: only then do they agree with the half-life the "
                     f"paper printed ({'; '.join(corr['evidence'])})")

    def _lam(ph: dict) -> tuple[float | None, str]:
        """The phase's rate: from λ or from its half-life, whichever the paper printed more
        precisely. Jo_2024 muscle printed λ2 0.11 (two figures, ±4.5 %) and Tb2 6.54 d (±0.08 %);
        taking λ2 made the slow pool 6.30 d."""
        cands = []
        r = ph.get("rate")
        if r is not None:
            v = _num(r.get("value_si"))
            if v and v > 0:
                if corr and _inferred(r):
                    v *= corr["factor"]
                cands.append((_printed_rel_precision(r.get("value")), 0, v,
                              f"{r.get('label_verbatim') or r.get('name')} ({r.get('parameter_id')})"))
        t = ph.get("half_life")
        if t is not None:
            v = _num(t.get("value_si"))
            if v and v > 0:
                cands.append((_printed_rel_precision(t.get("value")), 1, LN2 / v,
                              f"ln2 / {t.get('label_verbatim') or t.get('name')} "
                              f"({t.get('parameter_id')})"))
        if not cands:
            return None, ""
        _, _, lam, src = min(cands)          # the more precise; a tie keeps the rate
        return lam, src

    missing: list[str] = []
    inputs: list[dict] = []
    use = phases if phases else ([single] if single else [])
    # Only the terminal phase reported (λ2 or t½β, no fast phase, no coefficients): one pool.
    if len(use) == 1 and use[0]["coef"] is None:
        A: list[float] | None = [1.0]
        basis = "one pool, A = 1"
        if phases and use[0]["ids"] is not PHASES[0]:
            notes.append("only a later phase was reported — the earlier, faster phase is not "
                         "modelled")
    elif use:
        coefs = [ph["coef"] for ph in use]
        for i, c in enumerate(coefs, start=1):
            if c is None:
                missing.append(f"A{i}")
        if missing:
            A, basis = None, ""
        else:
            A, basis, problem = _fractions(coefs)
            if A is None:
                missing.append(f"A ({problem})")
    else:
        A, basis = None, ""
        missing.append("an elimination rate or a half-life")
    lams: list[float | None] = []
    for i, ph in enumerate(use, start=1):
        lam, src = _lam(ph)
        lams.append(lam)
        if lam is None:
            missing.append(f"λ{i} or its half-life")
        inputs.append({"pool": i, "lambda_source": src,
                       "coefficient": (ph["coef"] or {}).get("value") if ph.get("coef") else None,
                       "coefficient_unit": _unit(ph["coef"]) if ph.get("coef") else None})
    complete = bool(use) and not missing and A is not None and all(lams)
    return {
        "n_pool": len(use),
        "A": A,
        "lambda_per_s": lams,
        "Tb_s": [LN2 / x if x else None for x in lams],
        "complete": complete,
        "missing": missing,
        "basis": basis,
        "notes": notes,
        "rate_unit_correction": corr,
        "inputs": inputs,
    }
