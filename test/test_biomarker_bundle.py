"""A biomarker Modelica bundle includes the emitted PK source it composes."""
import json
import zipfile

from pharmacolib.pk import bundle


def test_biomarker_bundle_contains_its_linked_pk_model(tmp_path, monkeypatch):
    drug_dir = tmp_path / "kb" / "drugs" / "drug_allopurinol"
    pd_dir = drug_dir / "models" / "modelica" / "pd"
    pk_dir = drug_dir / "models" / "modelica"
    pd_dir.mkdir(parents=True)
    (pk_dir / "Allopurinol_Hishe2023_reference.mo").write_text(
        "model Allopurinol_Hishe2023_reference end Allopurinol_Hishe2023_reference;\n")
    model_id = "Biomarker_IR_Aksenov_2018_sUA_2dad70"
    (pd_dir / f"{model_id}.mo").write_text(f"model {model_id} end {model_id};\n")
    report = {"kind": "biomarker_turnover", "record": "Aksenov_2018::sUA",
              "model": {"biomarker_kinetics": {"parameters": {"volume": {}}},
                        "drug_effects": [],
                        "driver": {"tier": "kb_driver", "driver_compound": "oxypurinol",
                                   "pk_model_id": "Allopurinol_Hishe2023_reference"}}}
    (pd_dir / f"{model_id}.biomarker.json").write_text(json.dumps(report))
    monkeypatch.setattr(bundle.paths, "find_drug_dir", lambda _drug: drug_dir)

    result = bundle.bundle_record("allopurinol", model_id, docs_dir=tmp_path / "docs")
    assert result["modelica"][0] == "written"
    archive = result["modelica"][1]
    with zipfile.ZipFile(archive) as zf:
        names = set(zf.namelist())
        assert f"{model_id}.mo" in names
        assert f"{model_id}.biomarker.json" in names
        assert "Allopurinol_Hishe2023_reference.mo" in names
