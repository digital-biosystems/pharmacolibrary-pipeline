"""compound_rows: which molecule a transcribed parameter row describes.

Every label below is verbatim from a KB transcript; the comment names the paper."""
import pytest

from pharmacolib.pk import compound_rows as cr


def _resolve(label, others, metabs, unit=""):
    return cr.resolve_label(label, unit, others, metabs)


JUNG_O = ["clopidogrel", "PRU"]
JUNG_M = ["clopidogrel H4", "clopidogrel carboxylic acid"]


@pytest.mark.parametrize("label,expected,rule", [
    ("V m1 (L) — Population mean", "clopidogrel H4", "m_suffix"),
    ("CLm1 (L/h) — Population mean", "clopidogrel H4", "m_suffix"),
    ("Q m2 (L/h) — Population mean", "clopidogrel carboxylic acid", "m_suffix"),
    ("σ H4 — Population mean", "clopidogrel H4", "name"),
    ("σ carbo — Population mean", "clopidogrel carboxylic acid", "name"),   # prefix of the word
    ("σ clopidogrel — Population mean", "clopidogrel", "name"),             # the parent
    ("CLc (L/h) — Population mean", None, None),
    ("fm1 — Population mean", None, None),        # Jung's fm1 is a split of fm2, not 'fm to M1'
])
def test_jung_2024_labels(label, expected, rule):
    assert _resolve(label, JUNG_O, JUNG_M) == (expected, rule)


@pytest.mark.parametrize("label,others,metabs,expected", [
    # abbreviations, anchored at a word start of the name
    ("Vd DEA , L/kg (fixed)", ["amiodarone"], ["N-desethylamiodarone"], "N-desethylamiodarone"),
    ("CL AMD , L/h", ["amiodarone"], ["N-desethylamiodarone"], "amiodarone"),
    ("CL 5FUH2", ["5-fluorouracil"], ["5-fluorodihydrouracil"], "5-fluorodihydrouracil"),
    ("CL 5FU", ["5-fluorouracil"], ["5-fluorodihydrouracil"], None),   # 2 letters: not trusted
    # the SHORTER name that spells it wins — S-citalopram is a parent, not the metabolite
    ("CL(SCIT) (L/h)", ["escitalopram", "S-citalopram"], ["S-desmethylcitalopram"],
     "S-citalopram"),
    ("σ SDCIT(plasma) (%)", ["escitalopram", "S-citalopram"], ["S-desmethylcitalopram"],
     "S-desmethylcitalopram"),
    # metabolite index
    ("CL M1 /F (l h", ["omeprazole"], ["5-hydroxy-omeprazole", "omeprazole sulfone"],
     "5-hydroxy-omeprazole"),
    ("CL M2 /F", ["omeprazole"], ["5-hydroxy-omeprazole", "omeprazole sulfone"],
     "omeprazole sulfone"),
    ("Proportional error (M1)", ["tramadol"], ["O-desmethyltramadol"], "O-desmethyltramadol"),
    # unindexed m-suffix: only with exactly one metabolite
    ("Cl m (L/h)", ["daunorubicin"], ["daunorubicinol"], "daunorubicinol"),
    ("CLm/F (L/h)", ["acetylsalicylic_acid"], ["salicylic_acid"], "salicylic_acid"),
    # names, most specific wins
    ("RUV Doxorubicinol", ["doxorubicin"], ["doxorubicinol"], "doxorubicinol"),
    ("RUV Free doxorubicin", ["doxorubicin"], ["doxorubicinol"], "doxorubicin"),
    ("Tezacaftor-M1 — AUC", ["tezacaftor"], ["M1-tezacaftor"], "M1-tezacaftor"),
    ("Tezacaftor", ["tezacaftor"], ["M1-tezacaftor"], "tezacaftor"),
    ("Midazolam", ["clonidine", "midazolam"], ["1-OH midazolam"], "midazolam"),
    ("σ2MEGX — Estimate", ["lidocaine"], ["MEGX", "GX"], "MEGX"),
    ("Residual error DM-3411", ["brexpiprazole"], ["DM-3411", "DM-3412"], "DM-3411"),
])
def test_labels_across_the_kb(label, others, metabs, expected):
    assert _resolve(label, others, metabs)[0] == expected


@pytest.mark.parametrize("label,others,metabs", [
    ("SN38G", ["etirinotecan pegol"], ["SN38", "SN38-glucuronide"]),       # SN38G is not SN38
    ("Typical value forf-ara-a CL", ["fludarabine"], ["f-ara-ATP"]),        # 'ara' too generic
    ("Vm (mg/h)", ["phenytoin"], ["HPPH"]),                                 # Vmax, not a volume
    ("CL NR", ["amiodarone"], ["N-desethylamiodarone"]),                    # non-renal
    ("V1 [L]", ["doxorubicin"], ["doxorubicinol"]),                         # only the diagram knows
    ("CLm2 (L/h)", ["x"], ["only-one"]),                                    # index beyond the list
])
def test_left_untagged(label, others, metabs):
    unit = "mg/h" if label.startswith("Vm ") else ""
    assert _resolve(label, others, metabs, unit)[0] is None


@pytest.mark.parametrize("label,others,metabs", [
    ("Clearance from brexpiprazole to DM-3412 (CLM1)", ["brexpiprazole"], ["DM-3411", "DM-3412"]),
    ("CL HCQ_DesCQ", ["hydroxychloroquine"], ["desethylchloroquine", "didesethylchloroquine"]),
    ("CL OMZ-M2", ["omeprazole"], ["5-hydroxy-omeprazole", "omeprazole sulfone"]),
])
def test_a_label_naming_two_molecules_is_a_transfer(label, others, metabs):
    assert _resolve(label, others, metabs) == (None, "transfer")


def test_vm_with_a_volume_unit_is_the_metabolite_volume():
    assert _resolve("Vm (L)", ["x"], ["m"], unit="L")[0] == "m"


def _rec(label, row, compound="", unit=""):
    return {"label_verbatim": label, "value": "1", "compound": compound, "unit_verbatim": unit,
            "role_hint": "structural", "source": f"tbl-2:row{row}:col1"}


SCREEN = {"compounds": [
    {"name": "clopidogrel", "role": "parent", "has_parameters": "yes"},
    {"name": "clopidogrel H4", "role": "metabolite", "has_parameters": "yes"},
    {"name": "clopidogrel carboxylic acid", "role": "metabolite", "has_parameters": "yes"},
    {"name": "PRU", "role": "endogenous_biomarker", "has_parameters": "yes"},
]}


def test_assign_tags_metabolites_only_and_continues_a_metabolite_block():
    recs = [_rec("V p (L) — Population mean", 3), _rec("V m2 (L) — Population mean", 20),
            _rec("V p2 (L) — Population mean", 21), _rec("CLm1 (L/h) — Population mean", 19),
            _rec("σ clopidogrel — Population mean", 10)]
    out, flags = cr.assign_row_compounds(recs, SCREEN)
    got = {r["label_verbatim"].split(" — ")[0]: r["compound"] for r in out}
    assert got == {"V p (L)": "", "V m2 (L)": "clopidogrel carboxylic acid",
                   "V p2 (L)": "clopidogrel carboxylic acid", "CLm1 (L/h)": "clopidogrel H4",
                   "σ clopidogrel": ""}                      # the parent stays untagged
    assert flags and "continuation 1" in flags[0]


def test_continuation_needs_the_matching_index():
    recs = [_rec("V m1 (L)", 1), _rec("V p2 (L)", 2)]
    out, _ = cr.assign_row_compounds(recs, SCREEN)
    assert out[1]["compound"] == ""                  # p2 after metabolite 1 is not metabolite 1's


def test_assign_keeps_an_explicit_transcribe_tag_and_is_a_noop_without_metabolites():
    recs = [_rec("CLm1 (L/h)", 1, compound="oxypurinol")]
    assert cr.assign_row_compounds(recs, SCREEN)[0][0]["compound"] == "oxypurinol"
    single = {"compounds": [{"name": "x", "role": "parent", "has_parameters": "yes"}]}
    recs = [_rec("CLm (L/h)", 1)]
    out, flags = cr.assign_row_compounds(recs, single)
    assert out is recs and flags == []


def test_metabolite_with_a_peripheral_volume_has_a_central_v():
    params = [{"parameter_id": "Q61", "compound": "carbo", "label_verbatim": "V m2"},
              {"parameter_id": "Q64", "compound": "carbo", "label_verbatim": "V p2"},
              {"parameter_id": "Q61", "compound": "h4", "label_verbatim": "V m1"}]
    flags = cr.normalise_metabolite_volumes(params, ["h4", "carbo"])
    assert [p["parameter_id"] for p in params] == ["Q63", "Q64", "Q61"]   # h4 is 1-compartment
    assert len(flags) == 1


def test_pk_scorer_keys_a_metabolite_parameter_apart_from_the_parents():
    from pharmacolib.evaluation import score_pk as et
    rec = {"measured_compound": "clopidogrel", "parameters": [
        {"parameter_id": "Q22", "compound": "", "value": "9257.28"},
        {"parameter_id": "Q22", "compound": "clopidogrel H4", "value": "74.25"},
        {"parameter_id": "Q22", "compound": "Clopidogrel", "value": "1"}]}   # own compound = ''
    keys = set(et._params_map(rec, by_compound=True))
    assert keys == {("Q22", ""), ("Q22", "@clopidogrel h4")}
    assert set(et._params_map(rec)) == {("Q22", "")}          # the PD scorer's default is unchanged


@pytest.mark.parametrize("label,others,metabs,expected,rule", [
    ("Clearance from brexpiprazole to DM-3412 (CLM1)", ["brexpiprazole"], ["DM-3411", "DM-3412"],
     "DM-3412", "formation"),
    ("CL HCQ_DesCQ", ["hydroxychloroquine"],
     ["desethylhydroxychloroquine", "desethylchloroquine", "didesethylchloroquine"],
     "desethylchloroquine", "formation"),
    ("CL OMZ-M2", ["omeprazole"], ["5-hydroxy-omeprazole", "omeprazole sulfone"],
     "omeprazole sulfone", "formation"),
    ("Clearance from DM-3412 to brexpiprazole", ["brexpiprazole"], ["DM-3412"],
     "DM-3412", "back_conversion"),
])
def test_a_two_molecule_label_is_an_edge_of_the_metabolite(label, others, metabs, expected, rule):
    assert cr.resolve_label(label, "", others, metabs) == (None, "transfer")
    assert cr.resolve_transfer(label, others, metabs) == (expected, rule)
    assert cr.link_label(label, rule, others + metabs).endswith("clearance")


def test_a_one_compartment_metabolite_keeps_one_general_volume():
    params = [{"parameter_id": "Q63", "compound": "DM-3411", "label_verbatim": "V6"}]
    cr.normalise_metabolite_volumes(params, ["DM-3411"])
    assert params[0]["parameter_id"] == "Q61"


def test_a_ratio_naming_two_molecules_is_not_an_edge():
    # Grafeneder_2024: 'Cmax ratio CAM:CLO' named metabolite then parent → was tagged back-conversion
    assert cr.resolve_transfer("Cmax ratio CAM:CLO", ["clopidogrel"],
                               ["clopidogrel active metabolite"]) == (None, "transfer")


@pytest.mark.parametrize("label", ["Vm/F, L", "V m /F m", "Vm (L)", "Vm/F"])
def test_an_apparent_or_litre_vm_is_the_metabolite_volume(label):
    # desvenlafaxine Wang_2022 'Vm/F, L', duloxetine Ngo_2020 'V m /F m' — lost as untagged
    assert cr.resolve_label(label, "", ["venlafaxine"], ["ODV"]) == ("ODV", "m_suffix")


def test_a_bare_vm_with_a_rate_unit_is_still_vmax():
    assert cr.resolve_label("Vm", "mg/h", ["phenytoin"], ["HPPH"])[0] is None
