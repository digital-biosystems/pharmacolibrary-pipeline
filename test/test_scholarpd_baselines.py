"""PD baselines stated in prose or compact table labels must reach Q324."""
import pytest

from pharmacolib.pk import engineer_pd, scholarpd


def test_explicit_pru_baseline_in_results_is_transcribed_with_provenance():
    body = ("The typical baseline PRU level was estimated as 212.67 "
            "(calculated as Kin/Kout).")
    rows = scholarpd._prose_pd_records("Jung_2024", body)
    assert len(rows) == 1
    assert rows[0]["value"] == "212.67"
    assert rows[0]["unit_verbatim"] == "PRU"
    assert rows[0]["source"] == "Jung_2024:results_baseline_pru"
    assert scholarpd._prose_pd_records("Other_2024", "Baseline PRU was 212.67") == []


def test_response_baseline_labels_link_to_e0_but_other_response_labels_do_not():
    su = {"name": "serum urate", "abbrev": "SU"}
    pru = {"name": "platelet reactivity units", "abbrev": "PRU"}
    assert scholarpd._baseline_link("BLurate (mg/dL) — Final model", su)["parameter_id"] == "Q324"
    assert scholarpd._baseline_link("Baseline PRU — Population mean", pru)["parameter_id"] == "Q324"
    assert scholarpd._baseline_link("Baseline PRU", su) is None
    assert scholarpd._baseline_link("Imax — Final model", su) is None


def test_explicit_baselines_bind_to_the_paper_scale_instead_of_defaults():
    wen = engineer_pd.bind_pd_sweep({
        "model_family": "emax", "effect_direction": "inhibition",
        "response": {"name": "serum urate", "abbrev": "SU", "unit_verbatim": "mg/dL"},
        "driver": {"kind": "cited_pk", "driver_compound": "oxypurinol"},
        "parameters": [
            {"parameter_id": "Q324", "label_verbatim": "BLurate (mg/dL) — Final model",
             "value": "9.0", "unit_verbatim": "mg/dL"},
            {"parameter_id": "Q323", "label_verbatim": "Imax (mg/dL) — Final model",
             "value": "7.6", "unit_verbatim": "mg/dL"},
            {"parameter_id": "Q322", "label_verbatim": "IC50 (mg/L) — Final model",
             "value": "17.6", "unit_verbatim": "mg/L"},
        ],
    }, drug="allopurinol")
    assert wen["E0"] == pytest.approx(0.09)
    assert wen["Emax"] == pytest.approx(-0.076)
    assert wen["defaulted"] == ["gamma"]

    jung = engineer_pd.bind_pd_sweep({
        "model_family": "indirect_response_ii",
        "response": {"name": "platelet reactivity units", "abbrev": "PRU", "unit_verbatim": "PRU"},
        "driver": {"kind": "pk_record", "driver_compound": "clopidogrel H4"},
        "parameters": [
            {"parameter_id": "Q324", "label_verbatim": "Baseline PRU — Population mean",
             "value": "212.67", "unit_verbatim": "PRU"},
            {"parameter_id": "Q320", "label_verbatim": "E max — Population mean",
             "value": "57.84", "unit_verbatim": ""},
            {"parameter_id": "Q321", "label_verbatim": "EC50 — Population mean",
             "value": "67.32", "unit_verbatim": "ng/mL"},
        ],
    }, drug="clopidogrel")
    assert jung["E0"] == pytest.approx(212.67)
    assert "E0" not in jung["defaulted"]
