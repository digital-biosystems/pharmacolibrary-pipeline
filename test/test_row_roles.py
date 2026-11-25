"""row_roles: the LLM decides which molecule a parameter row belongs to and what it is (the
numbering of a parent–metabolite table is the paper's, not a convention), plus the paper's model
class and per-genotype parameters."""
import json

from pharmacolib.pk import compound_rows, row_roles

SCREEN = {"dose_compound": "dabrafenib", "primary_analyte": "dabrafenib",
          "compounds": [{"name": "dabrafenib", "role": "parent", "has_parameters": "yes"},
                        {"name": "hydroxy-dabrafenib", "role": "metabolite", "has_parameters": "yes"},
                        {"name": "trametinib", "role": "co-administered", "has_parameters": "yes"}]}


def R(label, value, unit="L", comp="trametinib", role="structural"):
    return {"label_verbatim": f"{label} — Final DAB/OHD Model", "value": value,
            "unit_verbatim": unit, "compound": comp, "role_hint": role, "source": "t2:r1:c1"}


class Backend:
    def __init__(self, answer):
        self.answer, self.user = answer, None

    def complete_json(self, system, user, schema):
        self.user = user
        return json.dumps(self.answer)


def _run(records, answer):
    b = Backend(answer)
    out, info = row_roles.assign(records, SCREEN, paper_text="", table_ctx="",
                                 make_backend_fn=lambda: b)
    return out, info, b


def test_numbered_metabolite_compartments_and_a_wrong_transcribe_tag():
    recs = [R("CL/F (L/h)", "19.3", "L/h"), R("V2/F (L)", "39.1"), R("V4/F (L)", "18.7"),
            R("CLm/F (L/h)", "23.2", "L/h"), R("V5/F (L)", "27.1")]
    out, info, b = _run(recs, {"model_class": "compartmental", "rows": [
        {"n": 1, "molecule": "dabrafenib", "role": "clearance", "group": "", "reference": False},
        {"n": 2, "molecule": "dabrafenib", "role": "central_volume", "group": "", "reference": False},
        {"n": 3, "molecule": "hydroxy-dabrafenib", "role": "central_volume", "group": "",
         "reference": False},
        {"n": 4, "molecule": "hydroxy-dabrafenib", "role": "clearance", "group": "",
         "reference": False},
        {"n": 5, "molecule": "hydroxy-dabrafenib", "role": "peripheral_volume", "group": "",
         "reference": False}]})
    by = {r["label_verbatim"].split(" — ")[0]: r for r in out}
    assert by["CL/F (L/h)"]["compound"] == "" and by["V2/F (L)"]["compound"] == ""   # parent
    assert by["V2/F (L)"]["label_link"] == "Vc/F" and by["V2/F (L)"]["label_link_first"]
    assert by["V4/F (L)"]["compound"] == "hydroxy-dabrafenib"
    assert by["V4/F (L)"]["label_link"] == "Vc/F"
    assert by["V5/F (L)"]["label_link"] == "Vp/F"
    assert info["model_class"] == "compartmental"
    assert "V4/F (L) = 18.7 L" in b.user               # the model sees value and unit
    # the deterministic tagger leaves an LLM decision alone
    again, _ = compound_rows.assign_row_compounds(out, SCREEN)
    assert [r["compound"] for r in again] == [r["compound"] for r in out]


def test_reference_genotype_group_is_the_typical_value():
    scr = {"dose_compound": "tramadol", "compounds": [
        {"name": "tramadol", "role": "parent", "has_parameters": "yes"},
        {"name": "O-desmethyltramadol", "role": "metabolite", "has_parameters": "yes"}]}
    recs = [{"label_verbatim": f"CLMO (OCT1-G{i}) — Point estimate", "value": v,
             "unit_verbatim": "L/h", "role_hint": "structural", "source": f"t:r{i}:c2"}
            for i, v in ((0, "20.1"), (1, "11.2"), (2, "6.3"))]
    b = Backend({"model_class": "compartmental", "rows": [
        {"n": i + 1, "molecule": "O-desmethyltramadol", "role": "clearance",
         "group": f"OCT1 G{i}", "reference": i == 0} for i in range(3)]})
    out, info = row_roles.assign(recs, scr, paper_text="", table_ctx="", make_backend_fn=lambda: b)
    assert out[0]["role_hint"] == "structural" and out[0]["label_link"] == "CL"
    assert out[0]["compound"] == "O-desmethyltramadol"
    assert [r["role_hint"] for r in out[1:]] == ["genotype_group", "genotype_group"]
    assert [g["reference"] for g in info["genotype_groups"]] == [True, False, False]


def test_no_single_reference_keeps_the_rows_as_printed():
    scr = {"dose_compound": "x", "compounds": [
        {"name": "x", "role": "parent", "has_parameters": "yes"},
        {"name": "m", "role": "metabolite", "has_parameters": "yes"}]}
    recs = [{"label_verbatim": f"CL ({g})", "value": "1", "unit_verbatim": "L/h",
             "role_hint": "structural"} for g in ("PM", "EM")]
    b = Backend({"model_class": "compartmental", "rows": [
        {"n": i + 1, "molecule": "x", "role": "clearance", "group": g, "reference": False}
        for i, g in enumerate(("PM", "EM"))]})
    out, info = row_roles.assign(recs, scr, paper_text="", table_ctx="", make_backend_fn=lambda: b)
    assert all(r["role_hint"] == "structural" for r in out)
    assert any("0 reference group" in f for f in info["flags"])


def test_no_metabolite_or_no_backend_is_a_no_op():
    recs = [R("CL/F", "1")]
    out, info = row_roles.assign(recs, {"compounds": [{"name": "a", "role": "parent"}]},
                                 paper_text="", table_ctx="", make_backend_fn=lambda: None)
    assert out is recs and info["model_class"] is None
    out, info = row_roles.assign(recs, SCREEN, paper_text="", table_ctx="", make_backend_fn=None)
    assert out is recs


def test_a_failed_call_keeps_the_deterministic_tags():
    class Boom:
        def complete_json(self, *a):
            raise TimeoutError
    recs = [R("V4/F (L)", "18.7")]
    out, info = row_roles.assign(recs, SCREEN, paper_text="", table_ctx="",
                                 make_backend_fn=lambda: Boom())
    assert out is recs and "LLM call failed" in info["flags"][0]


def test_a_section_naming_one_molecule_overrules_the_llm():
    # Jung_2024: the parent's 'Q p' sits under the 'Clopidogrel' section; the LLM put it on the
    # carboxylic acid, whose own 'Q m2' was then dropped as a duplicate.
    screen = {"dose_compound": "clopidogrel", "primary_analyte": "clopidogrel",
              "compounds": [{"name": "clopidogrel", "role": "parent", "has_parameters": "yes"},
                            {"name": "clopidogrel carboxylic acid", "role": "metabolite",
                             "has_parameters": "yes"}]}
    recs = [{**R("Q p (L/h)", "587.93", "L/h", comp=""), "table_section": "Clopidogrel"},
            {**R("Q m2 (L/h)", "4.476", "L/h", comp=""),
             "table_section": "Clopidogrel H4 and clopidogrel carboxylic acid"}]
    b = Backend({"model_class": "compartmental", "rows": [
        {"n": 1, "molecule": "clopidogrel carboxylic acid", "role": "intercompartmental_clearance",
         "group": "", "reference": False},
        {"n": 2, "molecule": "clopidogrel carboxylic acid", "role": "intercompartmental_clearance",
         "group": "", "reference": False}]})
    out, info = row_roles.assign(recs, screen, paper_text="", table_ctx="", make_backend_fn=lambda: b)
    assert [r["compound"] for r in out] == ["", "clopidogrel carboxylic acid"]
    assert any("table section" in f for f in info["flags"])
