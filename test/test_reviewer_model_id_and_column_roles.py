"""Offline tests for two defects behind the docs' "extracted, yet no model" pages.

#1 — the reviewer derived its record uid and model id from the record's population TEXT
     ('Sy_2015::tuberculosis patients', 'Admiraal_2023::review reference') while the engineer
     and the docs page derive both from the INTERPRET KEY ('{paper}::reference'). The reviewer
     then looked for Dulaglutide_Admiraal2023_review_reference.mo, never found the model the
     engineer had written as Dulaglutide_Admiraal2023_reference.mo, and 627 shipped models were
     judged 'not_modelled' — with the same page linking their bundles and running their FMU.
     A model the engineer quarantined in _needs_review/ was equally invisible (431 more).
#2 — interpret accepted a backend column-role verdict of 'rse' for a COMPOSITE header
     ('Mean value (RSE %)') that the deterministic _is_rse_col guard rejects, sinking every
     point estimate into the RSE slot; every row then read "value-less", was dropped, and the
     record was rebuilt from one prose number (Sy_2015: CL/F=8.14, V/F=48.9, Ktr=0.617 lost;
     345 such values across 79 papers). 'Population mean (%CV)' and 'Final model (RSE %)'
     failed the regex path the same way, and a Symbol-font minus ('Ϫ0.19') failed the cell
     parser outright.
"""
from pathlib import Path

import yaml

from pharmacolib.pk import reviewer_agent as ra
from pharmacolib.pk import scholarv2 as sv
from pharmacolib.pk.model_id import pk_model_id


# ── #1: reviewer keys on the interpret key, like the engineer ─────────────────────────────

_MO = "model M\n  extends Pharmacokinetic.Models.PK_1C_enteral(Cl=1, Vd=1, ka=1);\nend M;\n"


def _record(population: str) -> dict:
    return {"stem": "Admiraal_2023", "population": population, "topology_template": "1C",
            "measured_compound": "dulaglutide", "parameterization": "apparent",
            "parameters": [], "covariate_definitions": {}}


def _kb(tmp_path: Path, interp: dict, mo_names: list[str], quarantined: list[str] = ()):
    """A drug directory with interpret/validate caches and the engineer's models/ tree."""
    pdir = tmp_path / "papers"
    pdir.mkdir()
    (pdir / "_interpretv2.yaml").write_text(yaml.safe_dump(interp))
    (pdir / "_validatev2.yaml").write_text(yaml.safe_dump({
        k: {"scholar_validation": {"provisional_status": "extracted",
                                   "route_to": "engineer_replication"}} for k in interp}))
    models = tmp_path / "models" / "modelica"
    (models / "_needs_review").mkdir(parents=True)
    for n in mo_names:
        (models / f"{n}.mo").write_text(_MO)
    for n in quarantined:
        (models / "_needs_review" / f"{n}.mo").write_text(_MO)
        (models / "_needs_review" / f"{n}.deviation.json").write_text(
            '{"deviations": [{"kind": "defaulted_parameters", "detail": ["Cl", "Vd"]}]}')
    return pdir


def _review(tmp_path: Path, monkeypatch) -> dict:
    monkeypatch.setattr(ra.paths, "find_drug_dir", lambda slug: tmp_path)
    return ra.reviewer_agent_review("dulaglutide", backend="", force=True)


def test_reviewer_finds_the_model_under_the_engineers_id(tmp_path, monkeypatch):
    # bare interpret key + population text 'review reference' — the dulaglutide shape
    eng_id = pk_model_id("dulaglutide", "Admiraal_2023", "reference")
    assert eng_id == "Dulaglutide_Admiraal2023_reference"
    _kb(tmp_path, {"Admiraal_2023": _record("review reference")}, [eng_id])
    out = _review(tmp_path, monkeypatch)
    assert list(out) == ["Admiraal_2023::reference"]          # not '::review reference'
    rv = out["Admiraal_2023::reference"]["review"]
    assert rv["artifacts"]["model"] == f"{eng_id}.mo"
    assert rv["final_status"] != "not_modelled"
    assert "model_not_built" not in rv["blocking_reasons"]


def test_reviewer_uid_follows_a_split_interpret_key_without_a_third_segment(tmp_path, monkeypatch):
    eng_id = pk_model_id("dulaglutide", "Admiraal_2023", "hv")
    _kb(tmp_path, {"Admiraal_2023::hv": _record("healthy volunteers")}, [eng_id])
    out = _review(tmp_path, monkeypatch)
    assert list(out) == ["Admiraal_2023::hv"]
    assert out["Admiraal_2023::hv"]["review"]["artifacts"]["model"] == f"{eng_id}.mo"


def test_reviewer_reads_a_quarantined_model_and_names_the_defaulted_parameters(tmp_path, monkeypatch):
    eng_id = pk_model_id("dulaglutide", "Admiraal_2023", "reference")
    _kb(tmp_path, {"Admiraal_2023": _record("review reference")}, [], quarantined=[eng_id])
    rv = _review(tmp_path, monkeypatch)["Admiraal_2023::reference"]["review"]
    assert rv["final_status"] == "model_quarantined"
    assert rv["blocking_reasons"] == ["model_quarantined: Cl, Vd left at base-class defaults"]
    assert rv["route_to"] == "scholar"                    # the number is missing upstream
    assert rv["artifacts"]["model"] == f"_needs_review/{eng_id}.mo"
    g = rv["reviewer_guidance"]
    assert g["summary"].startswith("No value for dulaglutide's clearance and volume")
    assert "owner" not in g and "actions" not in g
    assert "_transcribev2" not in g["summary"] + g["detail"]


def test_reviewer_still_says_not_modelled_when_nothing_was_built(tmp_path, monkeypatch):
    _kb(tmp_path, {"Admiraal_2023": _record("review reference")}, [])
    rv = _review(tmp_path, monkeypatch)["Admiraal_2023::reference"]["review"]
    assert rv["final_status"] == "not_modelled"
    assert rv["blocking_reasons"] == ["model_not_built"]


def test_reviewer_prunes_population_text_keys_from_an_older_run(tmp_path, monkeypatch):
    eng_id = pk_model_id("dulaglutide", "Admiraal_2023", "reference")
    pdir = _kb(tmp_path, {"Admiraal_2023": _record("review reference")}, [eng_id])
    stale = {"Admiraal_2023::review reference": {"review": {"final_status": "not_modelled",
                                                            "checks": [], "scores": {}}}}
    (pdir / ra.REVIEW_FILE).write_text(yaml.safe_dump(stale))
    _review(tmp_path, monkeypatch)
    on_disk = yaml.safe_load((pdir / ra.REVIEW_FILE).read_text())
    assert list(on_disk) == ["Admiraal_2023::reference"]


def test_a_named_unit_gap_is_said_without_pipeline_names():
    rec = {"stem": "x", "topology_template": "1C", "provenance": {"source": "table"},
           "parameters": [{"name": "CL/F", "parameter_id": "Q27", "value": 25,
                           "value_si": None, "unit_verbatim": "%"}]}
    g = ra._guidance(rec, [], {}, "not_modelled", "engineer", ["model_not_built"], [], None,
                     drug="x")
    assert g["suspected_gap"]["component"] == "scholar"
    assert g["summary"] == "No model has been built from this record yet."
    assert "A reported unit could not be converted (CL/F)" in g["detail"]
    assert "engineer" not in g["detail"] and "scholar" not in g["detail"]


# ── #2: a composite estimate header keeps its values ──────────────────────────────────────

_HDR = "Mean value (RSE %) b in"


def _rows() -> list[dict]:
    def row(label, value, unc, src):
        return {"compound": "para-aminosalicylic acid", "is_covariate_term": False,
                "label_verbatim": f"{label} — {_HDR}", "parent_parameter_verbatim": None,
                "role_hint": "structural", "source": src, "uncertainty_label_verbatim": "()",
                "uncertainty_value": unc, "unit_verbatim": "", "value": value,
                "value_expression": None}
    return [row("CL/F, liters/h", "8.14", "11.3", "tab_2:row3:col1"),
            row("Apparent V/F, liters", "48.9", "6.9", "tab_2:row4:col1"),
            row("K tr , h Ϫ1", "0.617", "10.2", "tab_2:row5:col1")]


class _RseSayingBackend:
    """Answers 'rse' for every column-role question (what qwen did on Sy_2015), nothing else."""
    calls: list = []

    def complete(self, system, user):
        self.calls.append(system[:40])
        if "Classify each parameter-table COLUMN" in system:
            return f"{_HDR} = rse\n"
        return ""


_SCREEN = {"primary_analyte": "para-aminosalicylic acid", "dose_compound": "para-aminosalicylic acid",
           "population": "tuberculosis patients", "compounds": [
               {"name": "para-aminosalicylic acid", "role": "parent", "dosed": "yes",
                "measured": "yes", "has_parameters": "yes"}]}
_LOCATE = {"final_model_source": {"kind": "table", "id": "tab_2", "confidence": "high"},
           "per_compound_sources": [{"compound": "para-aminosalicylic acid",
                                     "parameter_table": "tab_2"}]}


def _interpret(tmp_path: Path, backend):
    (tmp_path / "extracted").mkdir(exist_ok=True)
    return sv.interpret_paper("Sy_2015", _rows(), _SCREEN, _LOCATE,
                              extracted_dir=tmp_path / "extracted",
                              make_backend_fn=(lambda: backend) if backend else None)


def _values(model: dict) -> dict:
    return {p["parameter_id"]: (p.get("value"), p.get("rse_percent"))
            for p in model["parameters"]}


def test_backend_rse_verdict_on_a_composite_estimate_header_is_overruled(tmp_path):
    with_llm = _interpret(tmp_path, _RseSayingBackend())
    without = _interpret(tmp_path, None)
    assert not [f for f in with_llm["interpretation_flags"] if "dropped value-less row" in f]
    v = _values(with_llm)
    assert v["Q27"] == ("8.14", "11.3")             # CL/F: point value kept, RSE beside it
    assert v == _values(without)                    # the backend can no longer make it worse
    assert any("kept as the estimate" in f for f in with_llm["interpretation_flags"])


def test_regex_path_keeps_population_mean_and_final_model_columns():
    for col in ("Population mean (%CV)", "Final model (RSE %)", "Base model (RSE%)",
                "Mean (RSE%)", "Estimate (CV%)"):
        assert not sv._is_rse_col(col), col
    for col in ("RSE (%)", "%CV", "SE", "Standard error of the mean",
                "Final bootstrap median (rse%)"):
        assert sv._is_rse_col(col), col


def test_symbol_font_minus_parses_as_a_negative_number():
    assert sv._parse_numeric_cell("Ϫ0.19 (56.3)")["value"] == "-0.19"
    assert sv._parse_numeric_cell("Ϫ92.633")["value"] == "-92.633"


def test_comma_separated_trailing_unit_is_captured_from_the_label():
    assert sv._unit_from_label("CL/F, liters/h") == "liters/h"
    assert sv._unit_from_label("Apparent V/F, liters") == "liters"
    assert sv._unit_from_label("K tr , h Ϫ1") == "h Ϫ1"
    assert sv._unit_from_label("No. of transit compartments") == ""
    assert sv._unit_from_label("Efavirenz on CL/F b") == ""
    assert sv._unit_normaliser()(sv._prenormalize_unit("h Ϫ1")) == \
        sv._unit_normaliser()(sv._prenormalize_unit("h-1"))


def test_same_named_pk_twin_wins_over_a_pd_code_in_a_poppk_record(tmp_path):
    onto = sv._load_ontology()
    assert sv._pk_twin_of("Q338", onto) == "Q306"        # ktr: transduction → transit
    assert sv._pk_twin_of("Q306", onto) is None
    model = _interpret(tmp_path, None)
    ids = {p["parameter_id"] for p in model["parameters"]}
    assert "Q306" in ids and "Q338" not in ids
    ktr = next(p for p in model["parameters"] if p["parameter_id"] == "Q306")
    assert ktr["value"] == "0.617" and ktr["unit_verbatim"] == "h Ϫ1"


def test_a_unit_cell_that_is_really_the_row_label_is_reduced_to_its_unit():
    assert sv._clean_unit("CL/F, liters/h") == "liters/h"       # de_2014's transcribe cache
    assert sv._clean_unit("V/F, liters") == "liters"
    for u in ("L/h", "mg·h/L", "ng/mL", "L/h/70 kg", "µg/mL", "h⁻¹", "1/h"):
        assert sv._clean_unit(u) == u, u
    assert sv._clean_unit("%CV") == ""


# ── engineer: apparent parameters mean extravascular dosing ───────────────────────────────

def _apparent_record(extra: list[dict] = ()) -> dict:
    return {"stem": "Sy_2015", "population": "reference", "topology_template": "1C",
            "measured_compound": "pas", "parameterization": "apparent",
            "parameters": [
                {"parameter_id": "Q27", "name": "CL/F", "value": 8.14, "value_si": 2.26e-6,
                 "unit_verbatim": "L/h", "compound": "pas"},
                {"parameter_id": "Q76", "name": "V/F", "value": 48.9, "value_si": 0.0489,
                 "unit_verbatim": "L", "compound": "pas"},
            ] + list(extra), "covariate_definitions": {}}


def test_apparent_record_without_ka_gets_the_enteral_template():
    from pharmacolib.pk import engineer_agent as ea
    rec = _apparent_record()
    a = ea.absorption_input(rec)
    assert a["enteral"] and a["ka_si"] is None and "apparent" in a["reason"]
    mo, defaulted = ea._render_mammillary(
        ea.ModelArtifacts(drug="pas", stem="Sy_2015", population="reference", record=rec),
        model_name="M")
    assert "PK_1C_enteral(" in mo and "PK_1C(" not in mo
    assert "ka" in defaulted                         # the default is declared, not hidden
    assert "F = 1" in mo                             # apparent invariant kept


def test_transit_chain_folds_to_first_order_ka_with_the_same_mean_absorption_time():
    from pharmacolib.pk import engineer_agent as ea
    rec = _apparent_record([
        {"parameter_id": "Q306", "name": "ktr", "value": 0.617, "value_si": 0.617 / 3600,
         "unit_verbatim": "1/h", "compound": "pas"},
        {"parameter_id": "Q311", "name": "n_transit", "value": "3", "value_si": None,
         "unit_verbatim": "", "compound": "pas"}])
    a = ea.absorption_input(rec)
    assert a["enteral"] and abs(a["ka_si"] - 0.617 / 3600 / 4) < 1e-12
    assert "ktr/(n+1)" in a["approximated"]
    mo, defaulted = ea._render_mammillary(
        ea.ModelArtifacts(drug="pas", stem="Sy_2015", population="reference", record=rec),
        model_name="M")
    assert "PK_1C_enteral(" in mo and "ka" not in defaulted
    dev = ea.deviation_report(
        ea.ModelArtifacts(drug="pas", stem="Sy_2015", population="reference", record=rec), defaulted)
    assert "absorption_approximation" in {d["kind"] for d in dev["deviations"]}
    # a plain apparent record names the depot decision itself
    dev2 = ea.deviation_report(
        ea.ModelArtifacts(drug="pas", stem="Sy_2015", population="reference",
                          record=_apparent_record()), ["ka"])
    assert any(d["kind"] == "input_model" and "apparent" in d["detail"]
               for d in dev2["deviations"])


def test_mechanistic_record_without_input_stays_iv():
    from pharmacolib.pk import engineer_agent as ea
    rec = _apparent_record()
    rec["parameterization"] = "mechanistic"
    rec["parameters"][0].update(parameter_id="Q22", name="CL")
    rec["parameters"][1].update(parameter_id="Q61", name="V")
    assert not ea.absorption_input(rec)["enteral"]
    mo, _ = ea._render_mammillary(
        ea.ModelArtifacts(drug="pas", stem="Sy_2015", population="reference", record=rec),
        model_name="M")
    assert "PK_1C(" in mo


def test_matlab_struct_agrees_with_the_modelica_depot_decision():
    from pharmacolib.export.matlab import pk_params_from_record
    p = pk_params_from_record(_apparent_record())
    assert p["route"] == "oral" and p["F"] == 1.0 and p["ka"] == 0.5


def test_a_convention_default_is_a_quantified_deviation():
    from pharmacolib.pk import engineer_agent as ea
    dev = ea.deviation_report(
        ea.ModelArtifacts(drug="pas", stem="Sy_2015", population="reference",
                          record=_apparent_record()), ["Tlag"])
    d = next(x for x in dev["deviations"] if x["kind"] == "defaulted_parameters")
    assert d["detail"] == ["Tlag"] and "0 s" in d["values"]["Tlag"]
    verdicts = ra._deterministic_adjudicate(dev["deviations"])
    assert all(v["quantified"] for v in verdicts if v["deviation_id"] == "defaulted_parameters")
