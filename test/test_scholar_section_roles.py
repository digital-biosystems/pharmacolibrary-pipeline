import json

from pharmacolib.pk import scholarv2 as sv


def _model():
    return {"iiv": [], "iov": [], "residual_error": [], "covariance": []}


def test_bsv_section_header_routes_child_estimates_to_iiv():
    rows = [
        ["Between-subject variability (%CV)", ""],
        ["CL/F", "31.4"],
        ["V/F", "25.2"],
        ["Typical value", ""],
        ["CL/F", "8.14"],
    ]
    records, _ = sv._rows_to_records(rows, ["Parameter", "Value"], "T2", [], "structural")

    model = _model()
    structural, flags = sv._route_section_statistics(records, model)

    assert [r["value"] for r in model["iiv"]] == ["31.4", "25.2"]
    assert [r["target"] for r in model["iiv"]] == ["CL/F", "V/F"]
    assert [r["value"] for r in structural] == ["8.14"]
    assert len(flags) == 2


def test_bsv_column_header_is_attached_only_to_its_child_column():
    rows = [["CL/F", "31.4", "8.14"]]
    records, _ = sv._rows_to_records(
        rows, ["Parameter", "Between-subject variability (%CV)", "Final estimate"],
        "T2", [], "structural")

    model = _model()
    structural, _ = sv._route_section_statistics(records, model)

    assert [r["value"] for r in model["iiv"]] == ["31.4"]
    assert [r["value"] for r in structural] == ["8.14"]


def test_llm_region_records_inherit_explicit_variability_section_context():
    class Backend:
        def complete_json(self, system, prompt, schema):
            return json.dumps({"records": [{"label_verbatim": "CL/F", "value": 31.4,
                                             "value_expression": None, "unit_verbatim": "%"}]})

    records, notes = sv._llm_region_records(
        "Between-subject variability (%CV)\nCL/F = 31.4", "structural", "amoxicillin",
        "paper:table-section", Backend)

    assert not notes
    assert records[0]["section_role"] == "iiv"
    assert records[0]["section_context"] == "Between-subject variability (%CV)"


def test_shrinkage_stays_a_diagnostic_not_a_parameter_column():
    assert sv._is_diag_col("Shrinkage (%)")
    assert sv._is_diag_col("η-shrinkage")
    assert not sv._is_diag_col("Final model (RSE %)")
