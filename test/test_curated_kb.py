"""A hand-authored exemplar (export.curated) lives in the KB like every other model: its formats
in models/{curated,sbml,cellml,matlab/…}/, packaged by pk.bundle with its README beside them;
its PGx scenario gets SBML, CellML and MATLAB merged from the curated emitters; no prune drops
its payloads."""
import json
import zipfile

import pytest
import yaml

from pharmacolib.export import curated as C
from pharmacolib.export import fmu as F
from pharmacolib.export import pgx_formats as PF
from pharmacolib.pk import bundle as B

MID = "Drug_Smith2020"
SPEC = {
    "model_id": MID, "modelica_class": MID, "model_file": f"{MID}.mo",
    "population": "adults", "source_checked": "Smith 2020", "parameterization": "apparent",
    "curated_by": "A Person", "curated_at": "2026-01-01",
    "structure": {"moieties": [
        {"name": "drug", "role": "parent", "compartments": 2,
         "detail": [{"id": "hepatic", "volume_L": 10}, {"id": "central", "volume_L": 20}],
         "transfers": [{"between": ["hepatic", "central"], "clearance_L_h": 30, "symbol": "Qc"}],
         "elimination": [{"from": "hepatic", "clearance_resolved_L_h": 5, "symbol": "CLh"}]},
        {"name": "metabolite", "role": "metabolite", "compartments": 1,
         "detail": [{"id": "central_M", "volume_L": 2}],
         "elimination": [{"from": "central_M", "clearance_L_h": 1, "symbol": "CLm"}]}],
        "conversions": [{"from": "hepatic", "to": "central_M", "clearance_resolved_L_h": 4,
                         "symbol": "Qhm"}]},
    "dosing": {"into": "hepatic", "admin_mass_kg": 0.0001, "bioavailability": 1},
    "absorption": {"ka_per_h": 2.0, "tlag_h": 0.25},
    "simulation": {"stop_time": 86400},
    "observables": [{"variable": "central.C", "label": "drug"},
                    {"variable": "central_M.C", "label": "metabolite"}],
}


@pytest.fixture
def kb(tmp_path, monkeypatch):
    d = tmp_path / "kb" / "drugs" / "drug_demo"
    (d / "papers").mkdir(parents=True)
    rec = {k: v for k, v in SPEC.items() if k not in ("model_file", "curated_by", "curated_at",
                                                      "source_checked")}
    rec.update(status="curated", stem="Smith_2020",
               provenance={k: SPEC[k] for k in ("model_file", "curated_by", "curated_at",
                                                "source_checked")})
    (d / "papers" / "_curatedv2.yaml").write_text(yaml.safe_dump({"Smith_2020::EM": rec}))
    monkeypatch.setattr(B.paths, "find_drug_dir", lambda _n: d)
    monkeypatch.setattr(C.paths, "find_drug_dir", lambda _n: d)
    mo = tmp_path / f"{MID}.mo"
    mo.write_text(f"model {MID} end {MID};\n")
    return d, mo


def _system():
    return C.build_system(SPEC, MID)


def test_exemplar_is_emitted_into_the_kb_and_packaged_with_its_readme(kb, tmp_path):
    d, mo = kb
    s = _system()
    mroot = d / "models"
    C.emit_kb("demo", SPEC, s, mroot, mo, fmu=False)
    (mroot / "matlab" / "ode" / "simulate_pk.m").write_text("% shared solver of other models\n")
    assert B.model_ids("demo") == [MID]                       # found through models/curated/
    res = B.bundle_record("demo", MID, docs_dir=tmp_path / "docs")
    assert set(res) == {"modelica", "sbml", "cellml", "matlab", "matlab_simbio"}
    for key, sub in (("modelica", "curated"), ("sbml", "sbml"), ("matlab", "matlab/ode")):
        with zipfile.ZipFile(res[key][1]) as z:
            text = z.read("README.md").decode()
            names = set(z.namelist())
        assert "hand-authored reference model" in text
        assert (mroot / sub / f"{MID}.README.md").read_text() == text
    with zipfile.ZipFile(res["matlab"][1]) as z:
        names = set(z.namelist())
    assert f"{MID}_rhs.m" in names and "simulate_pk.m" not in names   # its own RHS only
    assert C.emit_kb("demo", SPEC, s, mroot, mo, fmu=False) == {
        f: "unchanged" for f in C.emit_kb("demo", SPEC, s, mroot, mo, fmu=False)}


def test_cellml_is_valid_and_keeps_the_lag(kb):
    libcellml = pytest.importorskip("libcellml")
    text = C.emit_cellml(_system())
    m = libcellml.Parser().parseModel(text)
    v = libcellml.Validator()
    v.validateModel(m)
    a = libcellml.Analyser()
    a.analyseModel(m)
    assert v.issueCount() == 0 and a.issueCount() == 0
    assert "<geq/><ci>time</ci><ci>Tlag</ci>" in text


def test_pgx_overrides_map_to_the_flows():
    s = _system()
    v = C._with_pk3m(s, {"CL1": 9e-4, "q1_m11": 2e-4, "CLm1": 1e-6})
    assert dict((a, cl) for a, cl, _ in v.elim) == {"hepatic": 9e-4, "central_M": 1e-6}
    assert v.one_way[0][2] == 2e-4 and s.one_way[0][2] != 2e-4          # a copy
    with pytest.raises(ValueError):
        C._with_pk3m(s, {"Vd9": 1.0})


def test_curated_pgx_scenario_gets_merged_formats(kb):
    pytest.importorskip("libsbml")
    libcellml = pytest.importorskip("libcellml")
    d, mo = kb
    s, mroot = _system(), d / "models"
    name = f"{MID}_PGx_CYP2C19"
    (mroot / "fmu_params").mkdir(parents=True)
    (mroot / "fmu_params" / f"{name}_params.json").write_text(json.dumps({
        "model_id": name, "pgx": {"baseline_model": MID, "baseline_status": "curated",
                                  "gene": "CYP2C19", "phenotypes": {
                                      "Normal": {}, "Poor": {"CL1": 2.5e-6, "q1_m11": 1.1e-6}}}}))
    res = C.emit_pgx_kb("demo", s, SPEC, mroot)
    assert res[name] == {"sbml": "written", "cellml": "written", "matlab": "written"}
    cell = (mroot / "cellml" / f"{name}.cellml").read_text()
    m = libcellml.Parser().parseModel(cell)
    v = libcellml.Validator()
    v.validateModel(m)
    assert v.issueCount() == 0 and "e-0" not in cell.split("<math", 1)[1]
    assert 'id="metabolizer"' in (mroot / "sbml" / f"{name}.sbml").read_text()
    run = (mroot / "sbml" / f"run_{name}.py").read_text()
    assert "METABOLIZER" in run and "PHENOTYPES[METABOLIZER - 1]" in run
    assert f"function p = {name}_params(metabolizer)" in (
        mroot / "matlab" / "ode" / f"{name}_params.m").read_text()
    assert f"{name}_rhs" in (mroot / "matlab" / "ode" / f"run_{name}.m").read_text()


def test_payload_prune_keeps_curated_and_pgx_payloads(kb):
    d, _mo = kb
    fp = d / "models" / "fmu_params"
    fp.mkdir(parents=True)
    (d / "models" / "modelica" / "pgx").mkdir(parents=True)
    (d / "models" / "modelica" / "pgx" / f"{MID}_PGx_CYP2C19.mo").write_text("model X end X;\n")
    keep = [f"{MID}_params.json", f"{MID}_PGx_CYP2C19_params.json"]
    for n in keep + ["Drug_Gone2019_reference_params.json"]:
        (fp / n).write_text("{}")
    st = F.write_payloads("demo", d)
    assert st["stale_removed"] == 1
    assert sorted(p.name for p in fp.glob("*_params.json")) == sorted(keep)


def test_cellml_numbers_are_positional():
    assert PF._cn(2.0625e-05) == "0.000020625" and PF._cn(4) == "4"
    assert float(PF._cn(7.6179243091799101e-06)) == 7.6179243091799101e-06


def test_tilde_covariate_level_names_its_parent():
    # Jung_2024 'fm1~PM': unsplit it linked to the first clearance row, and the PM shift on
    # logit(fm1) became exp(-0.996) on the H4 clearance (a flatter, longer Poor H4 curve)
    from pharmacolib.pk.scholarv2 import _covariate_head, link_parameter
    assert _covariate_head("fm1~PM") == "fm1"
    assert _covariate_head("V_c/F-Weight power") == "V_c/F"
    assert link_parameter(_covariate_head("fm1~PM"))["parameter_id"] == "Q45"
