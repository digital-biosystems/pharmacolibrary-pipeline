"""PK v3 (pk.scholarpk_v3): the reading's rows → transcribe records, the fm tagging and the
fm combination read with the parameters, and the metabolite peripheral-volume renumbering."""
from pharmacolib.pk import compound_rows, fm_scheme
from pharmacolib.pk import scholarpk_v3 as v3

_SCREEN = {"dose_compound": "clopidogrel", "compounds": [
    {"name": "clopidogrel", "role": "parent", "dosed": "yes"},
    {"name": "clopidogrel H4", "role": "metabolite"},
    {"name": "clopidogrel carboxylic acid", "role": "metabolite"}]}
_TEXT = "Table 2 CLc (L/h) 9257.28 fm1 0.125 fm2 0.960 fm1~IM -0.450 V m1 (L) 51.45"


def _row(label, value, *, col="Population mean", comp="", kind="structural", pid=""):
    return {"table": "Table 2", "label": label, "column": col, "value": value, "unit": "",
            "uncertainty": "", "compound": comp, "kind": kind, "on_parameter": "",
            "parameter_id": pid, "quote": ""}


def _answer(rows, fractions=()):
    return {"rows": rows, "equations": [{"lhs": "fmH4", "rhs": "fm1∙fm2"}],
            "fm_combination": {"fractions": [{"metabolite": m, "expression": e}
                                             for m, e in fractions],
                               "rest": "1-fm2", "evidence": ""}}


def test_rows_become_transcribe_records_checked_against_the_paper():
    out = _answer([_row("CLc (L/h)", "9257.28", pid="Q22"),
                   _row("V m1 (L)", "51.45", comp="clopidogrel H4"),
                   _row("CLc (L/h)", "0.343", col="Standard deviation", kind="variability"),
                   _row("ka", "99.9")])                       # not in the paper → dropped
    tr = v3.to_transcribe("Jung_2024", out, None, _TEXT + " 0.343", _SCREEN)
    labels = {r["label_verbatim"]: r for r in tr["records"]}
    assert labels["CLc (L/h) — Population mean"]["compound"] == ""         # parent untagged
    assert labels["CLc (L/h) — Population mean"]["reader_parameter_id"] == "Q22"
    assert labels["V m1 (L) — Population mean"]["compound"] == "clopidogrel H4"
    assert labels["CLc (L/h) — Standard deviation"]["section_role"] == "iiv"
    assert not any(r["label_verbatim"].startswith("ka") for r in tr["records"])
    assert any("99.9" in n for n in tr["extraction_notes"])


def test_numbered_fm_symbols_are_tagged_in_metabolite_order_with_their_covariates():
    out = _answer([_row("fm1", "0.125", pid="Q45"), _row("fm2", "0.960", pid="Q45"),
                   _row("fm1~IM", "-0.450", kind="covariate", pid="Q900")],
                  fractions=[("clopidogrel H4", "fm1*fm2"),
                             ("clopidogrel carboxylic acid", "1-fm1*fm2")])
    tr = v3.to_transcribe("Jung_2024", out, None, _TEXT, _SCREEN)
    # the fm equation is the fm_combination's job, not a model equation
    assert not any(r.get("role_hint") == "model_equation" for r in tr["records"])
    comp = {r["label_verbatim"].split(" — ")[0]: r["compound"] for r in tr["records"]}
    assert comp == {"fm1": "clopidogrel H4", "fm2": "clopidogrel carboxylic acid",
                    "fm1~IM": "clopidogrel H4"}


def test_fm_combination_with_lost_parentheses_is_repaired_by_the_rest():
    rec = {"metabolites": [{"name": "H4"}, {"name": "CA"}], "parameters": [
        {"parameter_id": "Q45", "compound": "H4", "label_verbatim": "fm1", "value": "0.125"},
        {"parameter_id": "Q45", "compound": "CA", "label_verbatim": "fm2", "value": "0.960"}]}
    fl = fm_scheme.stamp(rec, {"fractions": {"H4": "fm1∙fm2", "CA": "1−fm1∙fm2"},
                               "rest": "1−fm2", "evidence": ""})
    assert fl and rec["fm_scheme"]["fractions"]["CA"] == "(1-fm1)*fm2"
    got = fm_scheme.fractions(rec, {})
    assert round(got["H4"], 3) == 0.12 and round(got["CA"], 3) == 0.84


def test_a_metabolites_only_peripheral_volume_is_its_first():
    ps = [{"parameter_id": "Q63", "compound": "CA", "label_verbatim": "V m2"},
          {"parameter_id": "Q77", "compound": "CA", "label_verbatim": "V p2"}]
    compound_rows.normalise_metabolite_volumes(ps, ["CA"])
    assert [p["parameter_id"] for p in ps] == ["Q63", "Q64"]


def test_per_kg_per_hour_product_after_the_slash_is_a_clearance_unit():
    from pharmacolib.pk import scholarv2 as v2
    assert v2._prenormalize_unit("L/kg·h") == "l/kg/h"            # Dubbelboer_2025
    assert v2._prenormalize_unit("mL/min·kg") == "ml/min/kg"
    assert v2._prenormalize_unit("µg/ml*hr") == "ug/ml*hr"         # an AUC stays a product
