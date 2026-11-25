"""A PGx truth's equation, evaluated with the reference value and θ, gives the phenotype values
the PK truth curates (_truth_pk.yaml {stem}::{phenotype}).

Each pharmacogenetic number is curated once: the coefficient θ and the paper's equation in
_truth_pgx.yaml, the reference-phenotype model and any phenotype-specific values the paper
prints in _truth_pk.yaml. This test ties the two together, so a mistyped θ, a wrong equation or
a mis-copied Table value fails here instead of silently scoring against the wrong number.
"""
import re
from pathlib import Path

import pytest
import yaml

from pharmacolib import paths
from pharmacolib.export.fmu import eval_modelica
from pharmacolib.evaluation.score_pgx import truth_effects

KB = paths.TRUTH_ROOT / "drugs"
FUNCS = {"logit", "invlogit", "exp", "log", "sqrt", "max", "min", "abs"}


def _symbol_value(block: dict, symbol: str):
    for p in (block or {}).get("params") or []:
        if p.get("symbol") == symbol or p.get("name") == symbol:
            return float(p["value"])
    return None


def _cases():
    for pgx in sorted(KB.glob("*/papers/_truth_pgx.yaml")):
        pk_file = pgx.with_name("_truth_pk.yaml")
        pk = yaml.safe_load(pk_file.read_text(encoding="utf-8")) if pk_file.is_file() else {}
        for key, block in (yaml.safe_load(pgx.read_text(encoding="utf-8")) or {}).items():
            stem = key.partition("::")[0]
            ref = str((block or {}).get("reference_category") or "")
            for eff in truth_effects(block or {}):
                lhs, _, rhs = str(eff.get("equation") or "").partition("=")
                sym = eff.get("target_symbol")
                names = set(re.findall(r"[A-Za-z_]\w*", rhs)) - FUNCS
                if not sym or not rhs or not names <= {"TV", "theta"}:
                    continue                 # an equation in other covariates: nothing to check
                tv = _symbol_value(pk.get(f"{stem}::{ref}") or pk.get(stem), sym)
                for ph, th in eff["theta"].items():
                    want = _symbol_value(pk.get(f"{stem}::{ph}"), sym)
                    if want is not None:
                        yield pytest.param(lhs.strip(), rhs, tv, float(th), want,
                                           id=f"{pgx.parts[-3]}:{key}:{sym}:{ph}")


@pytest.mark.parametrize("lhs,rhs,tv,theta,want", list(_cases()))
def test_equation_reproduces_the_curated_phenotype_value(lhs, rhs, tv, theta, want):
    assert tv is not None, "reference value of the target is not in _truth_pk.yaml"
    got = eval_modelica(rhs, {"TV": tv, "theta": theta})
    # the PK truth carries the paper's printed values (3 decimals)
    assert got is not None and abs(got - want) <= 0.0015, (lhs, got, want)


def test_every_effect_names_its_target_and_equation_side():
    for pgx in KB.glob("*/papers/_truth_pgx.yaml"):
        for key, block in (yaml.safe_load(pgx.read_text(encoding="utf-8")) or {}).items():
            for eff in truth_effects(block or {}):
                eq = eff.get("equation")
                if eq:
                    assert "=" in eq, (key, eq)
                    assert eff.get("target_parameter_id") or eff.get("target_symbol"), key


def test_cases_exist():
    # Jung_2024: fm1 and fm2 for EM/IM/PM
    assert len(list(_cases())) == 6
