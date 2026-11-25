#!/usr/bin/env python3
"""
pk/eval_truth.py — score popPK extraction against the hand-curated ground truth
(_truth_pk.yaml) as a classification: false positives, false negatives, accuracy, precision
(+ recall / F1), per drug and aggregated over a drug set.

Only runs on drugs that HAVE a _truth_pk.yaml (curate it with evaluation.truth --scaffold first).

Each parameter is keyed by its ontology Q-code and scored PER PAPER against a fixed parameter
universe U = every Q-code that appears in that drug's ground truth (so True Negatives are
well-defined). Value agreement reuses evaluation.truth (SI-normalised fold-error within tolerance).

Per paper, for each q in U:
  TP  q in truth AND extracted with a matching value
  FN  q in truth but NOT extracted, or extracted with the WRONG value
  FP  q NOT in truth but extracted            (spurious — incl. every param of an `expected: none` paper)
  TN  q NOT in truth and NOT extracted

The truth must therefore be COMPLETE per paper: a parameter the paper really reports but the
curator omitted scores FP. Fix such a row by adding it to _truth_pk.yaml (pharmacolib/evaluation/
add_curate.py), not by relaxing the scoring.

  precision = TP/(TP+FP)   recall = TP/(TP+FN)   accuracy = (TP+TN)/(TP+TN+FP+FN)   F1 = 2PR/(P+R)

A `_truth_pk.yaml` entry with `expected: none` is a NEGATIVE example (no popPK params for this
drug in that paper); its truth set is empty, so any extracted param counts as a false positive.

Ground truth + the interpret cache are read from the regression test KB (data/truth) by
default — the curated home of `_truth_pk.yaml`. Use --kb-root to point elsewhere, or --no-test-kb to
score the real/active KB ($PHARMACOLIB_KB_ROOT).

Usage:
  python -m pharmacolib.evaluation.score_pk                       # every curated drug (test KB)
  python -m pharmacolib.evaluation.score_pk --drug amoxicillin --by-paper
  python -m pharmacolib.evaluation.score_pk --no-test-kb --source ddd   # score the real KB
  python -m pharmacolib.evaluation.score_pk --kb-root benchmark/ollama/kb --csv scores.csv
  # score a benchmark run's own extraction against the curated truth (which lives elsewhere):
  python -m pharmacolib.evaluation.score_pk --kb-root benchmark/{tag}/kb \
      --truth-root data/truth --json benchmark/{tag}/regression.json
"""
from __future__ import annotations

import argparse
import csv as _csv
import json
import os
import re
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.evaluation import truth as ct
# Ground truth lives in the regression test KB (data/truth), resolved through
# PHARMACOLIB_KB_ROOT. eval_truth defaults to that KB so `python -m ...eval_truth` scores the
# curated set out of the box; --no-test-kb / --kb-root point it elsewhere.
TEST_KB = paths.regression_kb_root()       # frozen caches; the curated truth is in paths.REGRESSION_TRUTH_ROOT


def _load(pdir: Path, name: str) -> dict:
    p = pdir / name
    if not p.is_file():
        return {}
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}


EQVAR_ID = "Q900"          # generic equation-variable rows — keyed by symbol, not Q-code alone

# Column labels that denote the POPULATION/TYPICAL estimate of a parameter table — the column a
# bare truth key means when the pipeline split a paper by table column instead of by population.
# Precision and variability columns (R.S.E., I.I.V., shrinkage, median, unit) are deliberately
# absent: they are not the model.
_TYPICAL_LABELS = (
    "typical value", "typical values", "typical", "population value", "population estimate",
    "population", "final model estimate", "final estimate", "parameter estimate",
    "parameter estimates", "estimate", "estimates",
)


def _pkey(p: dict, home: str | None = None):
    """Scoring key. Q900 equation-variable rows are keyed by (Q900, symbol) so many of them never
    collide onto one Q-code; every other parameter is keyed by (parameter_id, '').

    With *home* (the record's own compound, lower-cased) a parameter tagged with a DIFFERENT
    compound — a metabolite's CL or V in a parent–metabolite record — gets '@<compound>'
    appended, so it is scored as its own parameter instead of overwriting the parent's."""
    pid = p.get("parameter_id")
    comp = str(p.get("compound") or "").strip().lower() if home is not None else ""
    tag = f"@{comp}" if comp and comp != home else ""
    if pid == EQVAR_ID:
        return (pid, str(p.get("symbol") or p.get("label_verbatim") or "").strip() + tag)
    return (pid, tag)


def _klabel(key) -> str:
    return f"{key[0]}:{key[1]}" if key[1] else str(key[0])


def _norm_eq(s) -> str:
    return re.sub(r"\s+", "", str(s or "")).replace("**", "^").lower()


def _params_map(rec: dict, *, by_compound: bool = False) -> dict:
    """{(parameter_id, symbol): param} for every SCORED param: a scalar (value present), an
    equation-defined structural param (value_kind=='equation', value is null), or a Q900
    equation-variable row. Skips NIL/orphan/not_reported rows.

    *by_compound* keys a parameter of another compound than the record's own (measured_compound
    for an extraction, the block's `compound` for a truth) separately — see _pkey. PK scoring
    turns it on; the PD scorer, which shares this function, does not."""
    home = (str(rec.get("measured_compound") or rec.get("compound") or "").strip().lower()
            if by_compound else None)
    out = {}
    for p in (rec.get("parameters") or []):
        pid = p.get("parameter_id")
        if not pid or "orphan_covariate_effect" in p:
            continue
        # a pharmacogenetic coefficient is scored once, by the PGx scorer (scholarv2
        # _mark_pgx_covariates); counting it here too made it a PK false positive
        if p.get("domain") == "pgx":
            continue
        has_val = p.get("value") not in (None, "", "NIL", "nil")
        if not has_val and p.get("value_kind") != "equation":
            continue
        out[_pkey(p, home)] = p
    return out


def _truth_params(block: dict) -> dict:
    """{(parameter_id, symbol): rec} for a truth paper; empty for an `expected: none` entry."""
    if str((block or {}).get("expected", "params")).lower() == "none":
        return {}
    return _params_map({"parameters": (block or {}).get("params", []),
                        "compound": (block or {}).get("compound")}, by_compound=True)


# One quantity, two codings. A record whose MEASURED compound is the drug's own metabolite
# (allopurinol dosed, only oxypurinol measured) is coded metabolite-only — CLm/F, Vm/F — when its
# transcription carries no formation rate, and as a PK_3M parent–metabolite record — the parent's
# codes tagged with the metabolite — when it does (Kfm read: the record gains a formation edge).
# The truth uses the first (allopurinol Wen_2023: Q351/Q367 beside kfm Q305), so a run that read
# the Kfm row scored as wrong values. Scored as the metabolite-only codes — but only for a truth
# paper that itself uses the metabolite-only code and not the parent's, so a paper whose truth
# keeps Q22/Q61 is scored exactly as before. Interpret has coded these itself since 27c8738
# (scholarv2._metabolite_apparent_codes); the remap keeps earlier runs comparable, including
# the size-normalised Q375/Q376 (Wright_2017's CL/Foxy per 70 kg FFM): each source code lists
# its candidates, the first the truth paper uses wins.
_METABOLITE_ONLY_CODES = {"Q22": ("Q351", "Q375"), "Q27": ("Q351", "Q375"),
                          "Q354": ("Q375",), "Q355": ("Q375",),
                          "Q61": ("Q367", "Q376"), "Q76": ("Q367", "Q376"),
                          "Q352": ("Q376",), "Q353": ("Q376",)}


def fm_scheme_view(rec: dict) -> dict:
    """The record as scored when an fm_scheme says how its fm rows combine (pk.fm_scheme).

    Jung_2024 reports fm1 = 0.125 and fm2 = 0.96; interpret tags them to H4 and the carboxylic
    acid, but they are the model's symbols — fm2 is the fraction metabolised, fm1 H4's share of
    it — and fm_scheme states each metabolite's fraction (H4 0.120, carboxylic acid 0.84). Scored
    as the truth codes them: each fm row becomes a Q900 row keyed by its symbol, and each
    metabolite gets a Q45 row with the fraction the scheme evaluates to. A record without a
    scheme, or whose scheme does not evaluate, is returned unchanged."""
    from pharmacolib.pk import fm_scheme
    sc = rec.get("fm_scheme") or {}
    got = fm_scheme.fractions(rec, {}) if sc.get("fractions") else None
    if not got:
        return rec
    mets = {str(m).strip().lower() for m in got}
    rows = []
    for p in rec.get("parameters") or []:
        if (p.get("parameter_id") == "Q45"
                and str(p.get("compound") or "").strip().lower() in mets):
            sym = fm_scheme._symbol(p.get("label_verbatim"), 0)
            p = {**p, "parameter_id": EQVAR_ID, "symbol": sym, "compound": None}
        rows.append(p)
    for m, v in got.items():
        rows.append({"parameter_id": "Q45", "compound": m, "value": f"{v:.6g}",
                     "value_kind": "scalar", "label_verbatim": f"fm {m} (fm_scheme)",
                     "value_expression": (sc.get("fractions") or {}).get(m)})
    return {**rec, "parameters": rows}


def _extract_params(interp: dict, stem: str, truth_ids: set | None = None) -> dict:
    """{(parameter_id, symbol): param} of the scored extracted params for a paper.

    *truth_ids* (the paper's truth parameter_ids) enables the metabolite-only remap above."""
    rec = fm_scheme_view(interp.get(stem) or {})
    home = str(rec.get("measured_compound") or "").strip().lower()
    mets = {str(m.get("name") or "").strip().lower() for m in (rec.get("metabolites") or [])
            if isinstance(m, dict)}
    remap = {}
    for src, dsts in _METABOLITE_ONLY_CODES.items():
        dst = next((d for d in dsts if truth_ids and d in truth_ids), None)
        if dst and src not in truth_ids:
            remap[src] = dst
    if home and home in mets and remap:
        rows = []
        for p in rec.get("parameters") or []:
            comp = str(p.get("compound") or "").strip().lower()
            if (not comp or comp == home) and p.get("parameter_id") in remap:
                p = {**p, "parameter_id": remap[p["parameter_id"]]}
            rows.append(p)
        rec = {**rec, "parameters": rows}
    return _params_map(rec, by_compound=True)


def _label_score(a: str, b: str) -> float:
    """Lenient similarity of two population/subgroup labels (mirrors add_curate._match_score):
    exact→1, containment→0.9, shared number→0.8, shared token→~0.7, else difflib ratio."""
    import difflib
    na, nb = re.sub(r"[^a-z0-9]+", "", a.lower()), re.sub(r"[^a-z0-9]+", "", b.lower())
    if not na or not nb:
        return 0.0
    if na == nb:
        return 1.0
    if na in nb or nb in na:
        return 0.9
    if {n for n in re.findall(r"\d+", a)} & {n for n in re.findall(r"\d+", b)}:
        return 0.8
    ta, tb = set(re.findall(r"[a-z0-9]+", a.lower())), set(re.findall(r"[a-z0-9]+", b.lower()))
    if ta & tb:
        return 0.7 + 0.2 * len(ta & tb) / max(len(ta | tb), 1)
    return difflib.SequenceMatcher(None, na, nb).ratio()


def _align_keys(truth: dict, interp: dict, *, threshold: float = 0.5) -> dict:
    """{truth_key: interpret_key} for the per-population models of a split paper.

    The curator writes '{paper}::SAEM' while the pipeline emits '{paper}::saem_estimates' (the
    paper's own column label, which changes as the table parser improves). Scoring those as two
    unrelated papers turns every parameter into a false negative, so a truth key with no exact
    match is aligned to the best-scoring extraction key of the SAME paper — the same lenient
    matching add_curate uses when it writes the truth. Ambiguity resolves by score; each
    extraction key is claimed once."""
    out = {k: k for k in truth if k in interp}
    claimed = set(out.values())
    pending = [k for k in truth if k not in out]
    cands = []
    for tk in pending:
        stem, _, tlabel = tk.partition("::")
        if not tlabel:
            # A BARE truth key against a paper the pipeline split by MODEL STAGE (base/full/final
            # of one population): the curator wrote 'the paper's model', which means the one a
            # consumer would use — final, else full, else base.
            for stage in ("final", "full", "base"):
                ik = f"{stem}::{stage}"
                if ik in interp and ik not in claimed:
                    out[tk] = ik
                    claimed.add(ik)
                    break
            else:
                # Still nothing: the paper was split by TABLE COLUMN, not by population or stage
                # — a parameter table whose columns are 'Typical value | R.S.E. | I.I.V.' (or the
                # per-subject columns of an NCA table) yields one pseudo-model per column. Only
                # the typical-value column carries the model; the rest are precision, variability
                # or per-subject readings. A bare truth key means 'the paper's model', so bind it
                # to that column. Without this the whole paper scores zero against a correctly
                # curated truth, which reads as a model failure rather than a split artefact.
                best_k, best_s = None, 0.0
                for ik in interp:
                    if not ik.startswith(f"{stem}::") or ik in claimed:
                        continue
                    ilabel = ik.split("::", 1)[1]
                    s = max((_label_score(ilabel, v) for v in _TYPICAL_LABELS), default=0.0)
                    if s > best_s:
                        best_k, best_s = ik, s
                # Deliberately strict: 'typical value'/'typical_value' scores 1.0 while 'median',
                # 'unit' and 'cat 1' fall far below, so a column split binds and a genuine
                # population split (which belongs in the truth key) still does not.
                if best_k and best_s >= 0.9:
                    out[tk] = best_k
                    claimed.add(best_k)
            continue
        for ik, model in interp.items():
            if not ik.startswith(f"{stem}::") or ik in claimed:
                continue
            ilabel = ik.split("::", 1)[1]
            s = max(_label_score(tlabel, ilabel),
                    _label_score(tlabel, str((model or {}).get("population") or "")))
            if s >= threshold:
                cands.append((s, tk, ik))
    for s, tk, ik in sorted(cands, key=lambda c: -c[0]):
        if tk in out or ik in claimed:
            continue
        out[tk] = ik
        claimed.add(ik)
    # The mirror of the bare-truth rule above: the curator split the paper by MODEL STAGE
    # ('::base' / '::full' / '::final') and the extraction emitted ONE bare record — the one a
    # consumer would use, i.e. the final model. Bind the truth's final/full record to it, so a
    # correct final-model extraction is not scored as two missing papers (the base stays FN,
    # which is the real gap). Only when the bare key is still unclaimed.
    for tk in [k for k in truth if k not in out]:
        stem, _, tlabel = tk.partition("::")
        if tlabel in ("final", "full") and stem in interp and stem not in claimed:
            out[tk] = stem
            claimed.add(stem)
    return out


def _align_eqvars(t: dict, e: dict, *, threshold: float = 0.7) -> dict:
    """Re-key extracted Q900 rows onto the truth's symbols where they clearly correspond.

    A Q900 row's identity is the paper's own wording, and the curator writes it by hand: the
    truth says 'theta_bodyweight' where extraction slugs the label to 'body_weight', and
    'theta_age_65_74' vs 'age_65_74_years'. Those are the same covariate. Match the leftovers
    on a lenient symbol score (after dropping a theta/beta prefix) so the scoring measures the
    VALUE, not whether the curator guessed the slug. Exact matches are never disturbed.

    The threshold is deliberately high: at 0.55 two covariate rows that merely shared the
    parameter tokens ('theta_cl_f_weight_power' vs a CL/F CHF shift) paired up and reported a
    value mismatch that was really a naming mismatch."""
    t_left = [k for k in t if k[0] == EQVAR_ID and k not in e]
    e_left = [k for k in e if k[0] == EQVAR_ID and k not in t]
    if not t_left or not e_left:
        return e
    def _strip(sym: str) -> str:
        return re.sub(r"^(?:theta|thet|beta|th|b|\u03b8|\u03b2)[_ -]*", "", str(sym or "").lower())
    cands = sorted(((_label_score(_strip(tk[1]), _strip(ek[1])), tk, ek)
                    for tk in t_left for ek in e_left), key=lambda c: -c[0])
    out, used_t, used_e = dict(e), set(), set()
    for s, tk, ek in cands:
        if s < threshold or tk in used_t or ek in used_e:
            continue
        used_t.add(tk); used_e.add(ek)
        out[tk] = out.pop(ek)
    return out


def _kv_agree(e: dict | None, t: dict, tol: float) -> dict:
    """value_kind-aware agreement. Equation-defined params compare on the NORMALISED equation
    string (never the null value); scalar and Q900 params fall back to compare_truth._agree
    (SI fold-error). A scalar-vs-equation representation clash is a kind_mismatch (counts as FN)."""
    if t.get("value_kind") == "equation" or (e or {}).get("value_kind") == "equation":
        if e is None:
            return {"agreement": "missing_in_extraction", "extracted": None,
                    "truth": t.get("equation")}
        te, ee = _norm_eq(t.get("equation")), _norm_eq(e.get("equation"))
        if te and ee:
            return {"agreement": "match" if te == ee else "equation_mismatch",
                    "extracted": e.get("equation"), "truth": t.get("equation")}
        return {"agreement": "kind_mismatch",
                "extracted": e.get("value") if e.get("value") is not None else e.get("equation"),
                "truth": t.get("equation")}
    return _literal_agree(e, t, tol)


def _canon_unit(u) -> str:
    """Canonical STRING form of a unit — 'ml/h', 'mL h-1' and 'mL/h' collapse; 'mL/h' and 'uL/h'
    stay distinct. Uses the vendored normaliser the pipeline already aggregates on; falls back to
    a whitespace/case fold when it cannot parse the unit."""
    s = str(u or "").strip()
    if not s:
        return ""
    try:
        norm = v2._unit_normaliser()
        c = norm(v2._prenormalize_unit(s)) if norm else ""
    except Exception:
        c = ""
    if c and not v2._bad_canonical(c):
        return re.sub(r"\s+", "", str(c)).lower()
    return re.sub(r"[\s·]+", "", s).lower().replace("μ", "u").replace("µ", "u")


_SUP_DIGITS = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻", "0123456789+-")


def _to_number(v) -> tuple[float | None, str]:
    """Parse a reported value into (float, cleaned numeric string).

    Handles what real tables print around the digits: unicode minus/dashes, a leading '+',
    scientific notation written as '4.84e-5' or '2.3 × 10⁻⁵', thin/regular spaces inside the
    number, thousands separators, and a decimal COMMA ('0,48'). The cleaned string is returned
    alongside so significant-figure comparison still sees the printed precision.
    """
    s = str(v if v is not None else "").strip()
    if not s:
        return None, ""
    s = s.replace("\u2212", "-").replace("–", "-").replace("−", "-")
    s = s.translate(_SUP_DIGITS)
    s = re.sub(r"[\s\u00a0\u2009]", "", s)
    s = re.sub(r"[×x]10\^?([+-]?\d+)", r"e\1", s, flags=re.IGNORECASE)   # 2.3×10-5 → 2.3e-5
    # thousands separators only when every comma group is exactly 3 digits; a lone '0,48' is a
    # decimal comma (European papers) and must not silently become 48.
    if re.fullmatch(r"[+-]?\d{1,3}(,\d{3})+(\.\d+)?", s):
        s = s.replace(",", "")
    elif re.fullmatch(r"[+-]?\d+,\d+", s):
        s = s.replace(",", ".")
    s = s.lstrip("+")
    m = re.match(r"^[+-]?\d*\.?\d+(?:[eE][+-]?\d+)?", s)
    if not m:
        return None, s
    try:
        return float(m.group(0)), m.group(0)
    except ValueError:
        return None, s


def _literal_agree(e: dict | None, t: dict, tol: float) -> dict:
    """LITERAL agreement — the regression scores TRANSCRIPTION FIDELITY, not unit algebra.

    The extracted value must be the number the paper printed and the unit must be the unit it
    printed: 0.6 vs 0.6 with mL/h vs mL/h matches; 0.6 mL/h vs 0.6 uL/h does NOT (a wrong unit is
    a wrong extraction), and neither does 0.0006 L/h — magnitude-equivalent under SI conversion,
    but not what the paper reported. Units are compared as canonical STRINGS (no conversion), and
    a unit missing on either side is not a conflict (the value + Q-code carry the identity).

    *tol* stays honoured as a relative tolerance so a re-formatted number (0.0480 vs 0.048) or a
    rounded restatement still matches; it is a fraction, not a fold-error."""
    if e is None:
        return {"agreement": "missing_in_extraction", "extracted": None, "truth": t.get("value")}
    base = {"extracted": e.get("value"), "extracted_unit": e.get("unit_verbatim"),
            "truth": t.get("value"), "truth_unit": t.get("unit")}
    tu, eu = _canon_unit(t.get("unit")), _canon_unit(e.get("unit_verbatim")
                                                     or e.get("unit_canonical"))
    same_unit = (not tu or not eu) or tu == eu
    ev, _ = _to_number(e.get("value"))
    tv, _ = _to_number(t.get("value"))
    if ev is None or tv is None:
        same_val = str(e.get("value") or "").strip() == str(t.get("value") or "").strip()
        return {**base, "agreement": "match" if (same_val and same_unit) else
                ("unit_mismatch" if same_val else "value_missing")}
    # Plain relative epsilon on the parsed numbers. Deliberately NOT significant-figure
    # rounding (v2._numeric_agreement): collapsing to the FEWER sig-figs makes '0.6' and '0.62'
    # compare equal, a 3% error passed as exact. Formatting differences ('16.0' vs '16',
    # '0.0480' vs '0.048', '4.84e-5' vs '0.0000484') already give rel == 0 after parsing.
    rel = abs(ev - tv) / max(abs(tv), 1e-30)
    if not same_unit:
        return {**base, "agreement": "unit_mismatch", "rel_error": round(rel, 6)}
    return {**base, "agreement": "match" if rel <= tol else "value_mismatch",
            "rel_error": round(rel, 6)}


def eval_drug(drug: str, *, tolerance: float = 1e-3, require_validated: bool = False,
              _only: set | None = None, _skip: set | None = None) -> dict:
    """Confusion counts + the per-paper/per-parameter classification for one drug. {} if no truth.

    A truth paper whose full text is missing from the paper folder (closed-source, not shipped)
    is scored apart: the counts and rates above leave it out, and `internal` carries its own
    counts (`evaluation.truth.internal_stems`). `_only`/`_skip` select papers for that split.

    *require_validated*: also treat a record validate never scored as unusable (see below)."""
    pdir = paths.find_drug_dir(drug) / "papers"
    truth = ct._load_file(ct.truth_path(drug))
    if not truth:
        return {}
    if _only is None and _skip is None:
        internal = ct.internal_stems(pdir, truth)
        res = eval_drug(drug, tolerance=tolerance, require_validated=require_validated, _skip=internal)
        if internal:
            res["internal"] = {"reason": "full text of the paper is missing",
                               "stems": sorted(internal),
                               **{k: v for k, v in eval_drug(
                                   drug, tolerance=tolerance, require_validated=require_validated,
                                   _only=internal).items() if k not in ("drug", "rows")}}
        return res
    truth_all = truth
    truth = {k: v for k, v in truth_all.items()
             if (_only is None or str(k).partition("::")[0] in _only)
             and (_skip is None or str(k).partition("::")[0] not in _skip)}
    interp = _load(pdir, v2.INTERPRET_FILE)
    # A paper the pipeline REJECTED (validate provisional_status == 'rejected', e.g. no disposition
    # core → not popPK) is non-extracted: its interpret params are not part of the accepted output,
    # so eval must treat them as absent. Otherwise an expected:none negative would be scored FP for
    # residue the pipeline already threw away.
    validated = _load(pdir, v2.VALIDATE_FILE)
    # An explicitly 'rejected' record is never scorable — the pipeline threw it away.
    #
    # *require_validated* additionally treats a record with NO validate entry as unusable. That
    # matters when comparing benchmark tags: one tag validated 2 of its 15 metformin records and
    # collected true positives for the other 13, while a tag that validated all 18 was penalised
    # for the 9 its own gate refused — a ranking artifact, not extraction quality.
    #
    # It is OFF by default because a missing entry does not always mean "never checked": in the
    # curated regression KB the validate caches predate interpret's population split (validate
    # has 'Carlsson_2018', interpret has 'Carlsson_2018::base' and '::full'), and treating those
    # as unusable would rewrite curated baselines over a cache-shape difference.
    # evaluation.score_benchmark turns it on, since that is where tags are compared.
    unusable = {s for s, v in validated.items()
                if ((v or {}).get("scholar_validation", {}) or {}).get("provisional_status")
                == "rejected"}
    if require_validated and validated:
        unusable |= {k for k in interp if k not in validated}
    rejected = unusable
    universe = set()                            # keys = (parameter_id, symbol)
    for blk in truth_all.values():
        universe |= set(_truth_params(blk))
    keymap = _align_keys(truth, interp)          # truth key → the extraction key it scores against
    tp = fp = fn = tn = 0
    rows = []                                   # per (paper, key) classification
    for stem in sorted(truth):
        t = _truth_params(truth[stem])
        ekey = keymap.get(stem, stem)
        e = {} if ekey in rejected else _extract_params(interp, ekey, {k[0] for k in t})
        e = _align_eqvars(t, e)
        negative = str((truth[stem] or {}).get("expected", "")).lower() == "none"
        # a negative paper (expected: none) with nothing extracted is a CORRECT REJECTION → TN
        if negative and not e:
            tn += 1
            rows.append((stem, "—", "TN", None, None, None))
            continue
        # universe for this paper = drug universe ∪ any spurious extracted keys (so FP counted)
        codes = set(universe) | set(e)
        for q in sorted(codes):
            in_t, in_e = q in t, q in e
            lbl = _klabel(q)
            if in_t and in_e:
                verdict = _kv_agree(e[q], t[q], tolerance)
                ok = verdict.get("agreement") == "match"
                cls = "TP" if ok else "FN"       # wrong value/equation = failed to extract the truth
                if ok:
                    tp += 1
                else:
                    fn += 1
                rows.append((stem, lbl, cls, verdict.get("extracted"), verdict.get("truth"),
                             verdict.get("fold_error")))
            elif in_t and not in_e:
                fn += 1
                rows.append((stem, lbl, "FN", None,
                             t[q].get("value") if t[q].get("value") is not None
                             else t[q].get("equation"), None))
            elif in_e and not in_t:
                fp += 1
                rows.append((stem, lbl, "FP", e[q].get("value"), None, None))
            else:
                tn += 1                          # in universe, correctly absent
    prec = tp / (tp + fp) if (tp + fp) else None
    rec = tp / (tp + fn) if (tp + fn) else None
    total = tp + tn + fp + fn
    acc = (tp + tn) / total if total else None
    f1 = (2 * prec * rec / (prec + rec)) if (prec and rec) else None
    structure = _structure_scores(truth, interp, keymap, rejected)
    return {"drug": drug, "papers": len(truth), "universe": len(universe),
            **({"structure": structure} if structure["fields"] else {}),
            "TP": tp, "FP": fp, "FN": fn, "TN": tn,
            "precision": prec, "recall": rec, "accuracy": acc, "f1": f1, "rows": rows}


def _structure_scores(truth: dict, interp: dict, keymap: dict, rejected: set) -> dict:
    """The parent–metabolite STRUCTURE a truth block pins (`structure:` — template, and per
    metabolite its site and compartment count), against interpret's template_fit/metabolites.

    A separate scorecard, never pooled into accuracy: a model can carry every parameter and
    still be built on the wrong template (or the right one for the wrong reason), and a
    parameter-rich paper must not hide that — the same rule the PD/PGx classification column
    follows. {fields, hits, rows: [(stem, field, expected, extracted, ok)]}."""
    rows = []
    for stem, blk in sorted(truth.items()):
        want = (blk or {}).get("structure")
        if not want:
            continue
        ekey = keymap.get(stem, stem)
        rec = {} if ekey in rejected else (interp.get(ekey) or {})
        got_t = (rec.get("template_fit") or {}).get("template")
        if "template" in want:
            rows.append((stem, "template", want["template"], got_t, want["template"] == got_t))
        got_m = {str(m.get("name") or "").lower(): m for m in rec.get("metabolites") or []}
        for m in want.get("metabolites") or []:
            name = str(m.get("name") or "")
            g = got_m.get(name.lower()) or {}
            for f in ("formed_from", "site", "n_cmt"):
                if f in m:
                    ok = str(g.get(f, "")).lower() == str(m[f]).lower()
                    rows.append((stem, f"{name}.{f}", m[f], g.get(f), ok))
    return {"fields": len(rows), "hits": sum(1 for r in rows if r[4]), "rows": rows}


def _fmt(x) -> str:
    return f"{x:.3f}" if isinstance(x, float) else "—"


def aggregate(results: list[dict]) -> dict:
    """Pooled confusion counts + derived rates over per-drug eval_drug() results."""
    agg = {k: sum(r[k] for r in results) for k in ("TP", "FP", "FN", "TN")}
    tp, fp, fn, tn = agg["TP"], agg["FP"], agg["FN"], agg["TN"]
    prec = tp / (tp + fp) if (tp + fp) else None
    rec = tp / (tp + fn) if (tp + fn) else None
    total = tp + tn + fp + fn
    return {**agg, "papers": sum(r["papers"] for r in results), "drugs": len(results),
            "precision": prec, "recall": rec,
            "accuracy": (tp + tn) / total if total else None,
            "f1": (2 * prec * rec / (prec + rec)) if (prec and rec) else None}


def eval_set(drugs: list[str], *, tolerance: float, by_paper: bool,
             csv_path: str | None, require_validated: bool = False) -> dict:
    """Score *drugs*, print the table, and return {"drugs": [...], "total": {...}} ({} if no
    drug in the selection has curated truth)."""
    results = []
    for d in drugs:
        try:
            r = eval_drug(d, tolerance=tolerance, require_validated=require_validated)
        except FileNotFoundError:
            r = {}
        if r:
            results.append(r)
    if not results:
        print("[eval] no drug with a _truth_pk.yaml in the selection")
        return {}
    hdr = f"{'drug':16}{'papers':>7}{'TP':>5}{'FP':>5}{'FN':>5}{'TN':>5}" \
          f"{'prec':>8}{'recall':>8}{'acc':>8}{'F1':>8}"
    print(hdr); print("-" * len(hdr))
    for r in results:
        print(f"{r['drug']:16}{r['papers']:>7}{r['TP']:>5}{r['FP']:>5}{r['FN']:>5}{r['TN']:>5}"
              f"{_fmt(r['precision']):>8}{_fmt(r['recall']):>8}{_fmt(r['accuracy']):>8}"
              f"{_fmt(r['f1']):>8}")
    agg = aggregate(results)
    internal = ct.internal_summary(results)
    print("-" * len(hdr))
    print(f"{'TOTAL':16}{agg['papers']:>7}{agg['TP']:>5}{agg['FP']:>5}{agg['FN']:>5}{agg['TN']:>5}"
          f"{_fmt(agg['precision']):>8}{_fmt(agg['recall']):>8}{_fmt(agg['accuracy']):>8}"
          f"{_fmt(agg['f1']):>8}")
    print(f"\nfalse positives={agg['FP']}  false negatives={agg['FN']}  "
          f"accuracy={_fmt(agg['accuracy'])}  precision={_fmt(agg['precision'])}  "
          f"recall={_fmt(agg['recall'])}  F1={_fmt(agg['f1'])}")
    if internal:
        print(f"\n[internal] {internal['papers']} truth paper(s) without full text are left out of "
              f"the totals above ({', '.join(f'{d}: {len(v)}' for d, v in internal['drugs'].items())}); "
              f"their own counts TP={internal['TP']} FP={internal['FP']} FN={internal['FN']} "
              f"TN={internal['TN']} are tagged internal")
    if by_paper:
        print("\n=== per-paper / per-parameter ===")
        for r in results:
            for stem, q, cls, ext, tru, fold in r["rows"]:
                if cls in ("FP", "FN"):
                    extra = f" fold={fold}" if fold else ""
                    print(f"  {r['drug']:14} {stem:22} {q:5} {cls}  "
                          f"ext={ext} truth={tru}{extra}")
    if csv_path:
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            w = _csv.writer(f)
            w.writerow(["drug", "paper", "parameter_id", "class", "extracted", "truth", "fold_error"])
            for r in results:
                for row in r["rows"]:
                    w.writerow([r["drug"], *row])
        print(f"\n[eval] per-parameter rows → {csv_path}")
    # 'rows' is the per-parameter detail — useful in the printed report, far too bulky to hand
    # back to a caller that only persists scores, so drop it from the returned copy.
    return {"drugs": [{k: v for k, v in r.items() if k != "rows"} for r in results],
            "total": agg, **({"internal": internal} if internal else {})}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug")
    ap.add_argument("--source", default=None,
                    choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "pgx_only", "atc", "combinations"],
                    help="restrict to a source's drug set (default: every drug in the KB)")
    ap.add_argument("--kb-root", help="KB root to read truth + interpret from "
                    "(default: the regression test KB, data/truth)")
    ap.add_argument("--no-test-kb", action="store_true",
                    help="use the real/active KB (or $PHARMACOLIB_KB_ROOT) instead of the test KB")
    ap.add_argument("--truth-root", help="KB root to read _truth_pk.yaml from, when the truth does "
                    "NOT live beside the extraction being scored (default with --kb-root: the "
                    "regression test KB, which is the curated home of the truth)")
    ap.add_argument("--tolerance", type=float, default=1e-3,
                    help="relative epsilon for a value match (default 1e-3; significant-figure "
                         "equality already counts as exact)")
    ap.add_argument("--require-validated", action="store_true",
                    help="treat a record validate never scored as unusable, not as accepted "
                         "(use when comparing runs — see eval_drug's note)")
    ap.add_argument("--by-paper", action="store_true", help="list every FP/FN parameter")
    ap.add_argument("--csv", help="write per-parameter classification to CSV")
    ap.add_argument("--json", help="write the per-drug + aggregate scores to this JSON file")
    args = ap.parse_args()

    # Resolve the KB root (truth + interpret come from it): explicit --kb-root wins; otherwise the
    # regression test KB by default, unless --no-test-kb (then honour the existing env / real KB).
    if args.kb_root:
        os.environ["PHARMACOLIB_KB_ROOT"] = str(Path(args.kb_root).resolve())
    elif not args.no_test_kb and not os.environ.get("PHARMACOLIB_KB_ROOT"):
        if TEST_KB.is_dir():
            os.environ["PHARMACOLIB_KB_ROOT"] = str(TEST_KB)
        else:
            print(f"[eval] test KB not found at {TEST_KB} — run pharmacolib/evaluation/build_test_kb.py "
                  f"(or pass --no-test-kb)")
            return
    # Truth root: explicit --truth-root wins. Otherwise, scoring an extraction in some OTHER root
    # (--kb-root, e.g. a benchmark overlay) means the truth is not beside it — the curated copy
    # lives in the test KB — so default there rather than silently scoring nothing.
    if args.truth_root:
        os.environ[ct.TRUTH_ROOT_ENV] = str(Path(args.truth_root).resolve())
    elif args.kb_root and not os.environ.get(ct.TRUTH_ROOT_ENV):
        if Path(args.kb_root).resolve() != paths.REGRESSION_TRUTH_ROOT.resolve():
            os.environ[ct.TRUTH_ROOT_ENV] = str(paths.REGRESSION_TRUTH_ROOT)
    print(f"[eval] KB root: {paths.kb_root()}")
    if os.environ.get(ct.TRUTH_ROOT_ENV):
        print(f"[eval] truth root: {os.environ[ct.TRUTH_ROOT_ENV]}")

    if args.drug:
        drugs = [args.drug]
    elif args.source:
        drugs = [d.name[len("drug_"):] for d in paths.resolve_source_dirs(args.source)]
    else:                                       # every drug present in the KB (the curated set)
        drugs = [d.name[len("drug_"):] for d in paths.iter_drug_dirs()]
    summary = eval_set(drugs, tolerance=args.tolerance, by_paper=args.by_paper, csv_path=args.csv,
                       require_validated=args.require_validated)
    if args.json:
        Path(args.json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.json).write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(f"[eval] scores → {args.json}")


if __name__ == "__main__":
    main()
