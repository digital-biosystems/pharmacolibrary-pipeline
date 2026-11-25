"""engineer_pd.infer_family: a PD record whose family was left unknown gets one from its
parameter signature (flagged); events/grades and unitless potencies are left alone."""
from pharmacolib.pk import engineer_pd as E


def _p(pid, value, unit="", label=None):
    return {"parameter_id": pid, "value": str(value), "unit_verbatim": unit,
            "label_verbatim": (label or pid) + " — Population mean"}


JUNG = {"model_family": "unknown", "effect_direction": "unknown", "status": "extracted",
        "response": {"abbrev": "PRU", "type": "continuous"},
        "driver": {"kind": "pk_record", "driver_compound": "clopidogrel H4"},
        "parameters": [_p("Q327", 1.225), _p("Q328", 0.006, "h-1"), _p("Q320", 57.84),
                       _p("Q321", 67.32, "ng/mL"), _p("Q325", 1.851),
                       _p("Q324", 212.67, "PRU", "Baseline PRU")]}


def test_turnover_with_a_stimulation_term_is_type_iv():
    fam, why = E.infer_family(JUNG)
    assert fam == "indirect_response_iv" and "57.84" in why
    b = E.bind_pd_sweep(JUNG, drug=None)
    assert b["family"] == "indirect_response_iv" and b["mechanism"] == "IV"
    assert b["E0"] == 212.67 and any(f.startswith("family_inferred") for f in b["flags"])


def test_inhibition_fraction_and_plain_emax():
    rec = {**JUNG, "parameters": [_p("Q327", 1), _p("Q328", 0.1), _p("Q323", 0.8, label="Imax"),
                                  _p("Q322", 5, "mg/L")]}
    assert E.infer_family(rec)[0] == "indirect_response_i"
    rec = {**JUNG, "parameters": [_p("Q320", 54), _p("Q321", 79.6, "ng/mL")]}
    assert E.infer_family(rec)[0] == "emax"
    rec["parameters"].append(_p("Q325", 2))
    assert E.infer_family(rec)[0] == "sigmoid_emax"


def test_events_and_unitless_potency_are_not_inferred():
    rec = {**JUNG, "response": {"type": "time_to_event"}}
    assert E.infer_family(rec) == (None, "")
    rec = {**JUNG, "parameters": [_p("Q320", 0.4), _p("Q321", 0.9, "")]}
    assert E.infer_family(rec) == (None, "")
