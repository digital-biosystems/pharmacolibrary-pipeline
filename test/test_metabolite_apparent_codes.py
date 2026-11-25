"""Apparent (fm-divided) metabolite codes, incl. the normalised Q375 CLm,norm/F / Q376 Vm,norm/F:
linking, the interpret re-code, the template fit and the engineer's disposition sets."""
from pharmacolib.pk import engineer_agent as ea
from pharmacolib.pk import metabolite_topology as mt
from pharmacolib.pk import scholarpgx as pgx
from pharmacolib.pk import scholarv2 as sv

# allopurinol dosed, only oxypurinol measured (Wright_2017, Wen_2023)
_SCREEN = {"dose_compound": "allopurinol", "primary_analyte": "oxypurinol"}
_METS = {"oxypurinol"}


def _p(pid, unit="", compound="oxypurinol", value="1"):
    return {"parameter_id": pid, "parameter_name": pid, "name": pid, "compound": compound,
            "unit_verbatim": unit, "value": value}


def test_ontology_names_link_to_the_new_codes():
    assert sv.link_parameter("CLm,norm/F")["parameter_id"] == "Q375"
    assert sv.link_parameter("Vnorm/fm")["parameter_id"] == "Q376"
    assert sv.link_parameter("CL/fm")["parameter_id"] == "Q351"        # unnormalised unchanged
    o = sv._load_ontology()
    assert {"Q375", "Q376"} <= o["apparent"]


def test_metabolite_only_cl_and_v_become_apparent_and_normalised_by_unit():
    # Wright_2017: 'θCL (L/h/70 kg FFM/CLcr 6 L/h)' linked as CL; 'θV (L/70 kg TBW)' as V
    ps = [_p("Q22", "L/h/70 kg"), _p("Q61", "L/70 kg TBW"), _p("Q356", "L/h"), _p("Q49", "h-1")]
    flags = sv._metabolite_apparent_codes(ps, _SCREEN, "oxypurinol", _METS)
    assert [p["parameter_id"] for p in ps] == ["Q375", "Q376", "Q356", "Q49"]
    assert ps[0]["parameter_name"] == "CLm,norm/F" and len(flags) == 2


def test_a_formation_rate_alone_does_not_make_fm_identifiable():
    # Wen_2023: CL/fm and V/fm beside Kfm, the combined absorption-and-formation rate
    ps = [_p("Q351", "L/h"), _p("Q367", "L"), _p("Q305", "1/h")]
    sv._metabolite_apparent_codes(ps, _SCREEN, "oxypurinol", _METS)
    assert [p["parameter_id"] for p in ps] == ["Q351", "Q367", "Q305"]
    # a normalised link stays in the normalised family
    ps = [_p("Q355", "L/h"), _p("Q353", "L")]
    sv._metabolite_apparent_codes(ps, _SCREEN, "oxypurinol", _METS)
    assert [p["parameter_id"] for p in ps] == ["Q375", "Q376"]


def test_with_fm_stated_the_metabolite_keeps_its_own_codes():
    # Jung_2024-like: explicit fm → the metabolite's CL/V are its own (normalised → Q354/Q352)
    screen = {"dose_compound": "clopidogrel", "primary_analyte": "clopidogrel"}
    ps = [_p("Q63", "L", "clopidogrel"), _p("Q22", "L/h", "clopidogrel"), _p("Q45", "", "clopidogrel"),
          _p("Q351", "L/h", "H4"), _p("Q376", "L/70 kg", "H4")]
    sv._metabolite_apparent_codes(ps, screen, "clopidogrel", {"H4"})
    assert [p["parameter_id"] for p in ps] == ["Q63", "Q22", "Q45", "Q22", "Q352"]


def test_parent_measured_without_fm_leaves_the_links_alone():
    # dabrafenib-like: parent and metabolite measured, no fm/formation — nothing to decide
    screen = {"dose_compound": "D", "primary_analyte": "D"}
    ps = [_p("Q27", "L/h", "D"), _p("Q76", "L", "D"), _p("Q27", "L/h", "M"), _p("Q351", "L/h", "M")]
    sv._metabolite_apparent_codes(ps, screen, "D", {"M"})
    assert [p["parameter_id"] for p in ps] == ["Q27", "Q76", "Q27", "Q351"]


def test_metabolite_only_record_fits_no_parent_metabolite_template():
    params = [_p("Q375"), _p("Q376"), _p("Q305")]
    ms = mt.describe(["oxypurinol"], "allopurinol", [], params, mt.CENTRAL, "")
    assert ms[0]["n_cmt"] == 1                                   # Q376 is a central volume
    fit = mt.fit_template(ms, "allopurinol", [], params)
    assert fit["template"] is None and "only the metabolite" in fit["reason"]
    assert mt._CL_IDS >= {"Q351", "Q375"}


def test_engineer_builds_the_measured_metabolite_from_the_normalised_codes():
    rec = {"measured_compound": "oxypurinol",
           "parameters": [_p("Q27", "L/h", "oxypurinol", "9"), _p("Q375", "L/h/70 kg"),
                          _p("Q376", "L/70 kg"), _p("Q305", "1/h")]}
    assert ea._measures_metabolite(rec)
    cl_t, v_t, in_t = ea._disposition_ids(rec)
    ps = rec["parameters"]
    assert ea._first_by_tiers(ps, cl_t)["parameter_id"] == "Q375"   # before a parent CL/F
    assert ea._first_by_tiers(ps, v_t)["parameter_id"] == "Q376"
    assert ea._first_by_tiers(ps, in_t)["parameter_id"] == "Q305"


def test_metabolite_apparent_codes_are_legal_pgx_targets():
    # Wen_2023 SLC22A12 acts on CL/fm: a transport mechanism on Q351 is not a contradiction
    assert {"Q351", "Q375"} <= pgx._MECH_LEGAL_IDS["transport"]
    assert pgx._PARAM_FAMILY["Q375"] == "CL" and pgx._PARAM_FAMILY["Q376"] == "V"
    assert {"Q367", "Q376"} <= sv._ALL_VOL_IDS and "Q375" in sv._ELIM_IDS


def test_a_per_size_label_marks_the_value_normalised_when_the_unit_lost_it():
    p = _p("Q61", "L")
    p["label_verbatim"] = "θ V (L/70 kg TBW)"
    sv._metabolite_apparent_codes([p], _SCREEN, "oxypurinol", _METS)
    assert p["parameter_id"] == "Q376"
