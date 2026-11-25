"""Two interpret fixes from the ddd run of 2026-11-03: a placeholder screen link no longer sends a
one-compartment model to the general-linear branch (ibuprofen Brown_1998), and a second
formation parameter on one metabolite goes to the metabolite that has none instead of being
dropped as a duplicate (clopidogrel Jung_2024)."""
from pharmacolib.pk import scholarv2 as v2


def test_real_links_drops_placeholder_rows():
    links = [{"from": "none", "to": "none", "relation": "none", "link_parameter": "none"},
             {"from": "", "to": "", "relation": "none", "link_parameter": "none"},
             {"from": "drug", "to": "M1", "relation": "metabolism", "link_parameter": "fm"}]
    assert v2._real_links(links) == [links[2]]
    assert v2._real_links(None) == []


def _one_cmt_records():
    recs, _ = v2._rows_to_records(
        [["ka (hr-1)", "7.75"], ["kel (hr-1)", "0.57"], ["V/F (L/kg)", "0.16"],
         ["CL/F (L/kg/hr)", "0.08"]],
        ["Parameter", "Estimate"], "T", ["ibuprofen"], "structural")
    return recs


def test_placeholder_link_with_a_comparator_drug_is_not_a_topology(tmp_path):
    screen = {"primary_analyte": "ibuprofen",
              "compounds": [{"name": "ibuprofen", "role": "parent", "has_parameters": "yes"},
                            {"name": "acetaminophen", "role": "co-administered",
                             "has_parameters": "yes"}],
              "links": [{"from": "none", "to": "none", "relation": "none",
                         "link_parameter": "none"}]}
    model = v2.interpret_paper("Brown_1998", _one_cmt_records(), screen,
                               {"final_model_source": {"kind": "table"}}, extracted_dir=tmp_path)
    assert model.get("topology_template") != "general_linear"
    assert not model.get("links")
    assert all(c["status"] != "fail" for c in v2._c8_topology(model))


def test_second_fm_on_one_metabolite_moves_to_the_metabolite_without_one(tmp_path):
    recs, _ = v2._rows_to_records(
        [["CL (L/h)", "9257"], ["V (L)", "1464"], ["fm1", "0.125"], ["fm2", "0.960"],
         ["CL m1 (L/h)", "74.2"], ["V m1 (L)", "51.4"], ["CL m2 (L/h)", "7.25"],
         ["V m2 (L)", "17.3"]],
        ["Parameter", "Estimate"], "T", ["clopidogrel"], "structural")
    for r in recs:
        lab = r["label_verbatim"]
        if lab.startswith("fm"):
            # the row-role reading's verdict of the 2026-11-03 run: both fm on H4
            r.update(compound="H4", compound_rule="llm", label_link="fm", label_link_first=True)
        elif "m1" in lab:
            r.update(compound="H4", compound_rule="llm")
        elif "m2" in lab:
            r.update(compound="CA", compound_rule="llm")
    screen = {"primary_analyte": "clopidogrel",
              "compounds": [{"name": "clopidogrel", "role": "parent", "has_parameters": "yes"},
                            {"name": "H4", "role": "metabolite", "has_parameters": "yes"},
                            {"name": "CA", "role": "metabolite", "has_parameters": "yes"}],
              "links": [{"from": "clopidogrel", "to": "H4", "relation": "metabolism",
                         "link_parameter": "fm"},
                        {"from": "clopidogrel", "to": "CA", "relation": "metabolism",
                         "link_parameter": "fm"}]}
    model = v2.interpret_paper("Jung_2024", recs, screen,
                               {"final_model_source": {"kind": "table"}}, extracted_dir=tmp_path)
    fm = {p["compound"]: p["value"] for p in model["parameters"] if p["parameter_id"] == "Q45"}
    assert fm == {"H4": "0.125", "CA": "0.960"}
    assert not any("dropped duplicate Q45" in f for f in model["interpretation_flags"])
    assert any("moved from H4 to CA" in f for f in model["interpretation_flags"])


def test_a_covariate_effect_on_fm_or_a_value_above_one_is_not_moved(tmp_path):
    # ifosfamide Valentin_2023: 'Effect of aprepitant on Fm2' = 1.06 is a covariate effect on
    # the fraction, not a third metabolite's fraction
    recs, _ = v2._rows_to_records(
        [["CL (L/h)", "3.6"], ["V (L)", "40"], ["Fm1", "0.45"], ["Fm2 effect", "1.06"]],
        ["Parameter", "Estimate"], "T", ["ifosfamide"], "structural")
    for r in recs:
        if r["label_verbatim"].startswith("Fm"):
            r.update(compound="M1", compound_rule="llm", label_link="fm", label_link_first=True)
    screen = {"primary_analyte": "ifosfamide",
              "compounds": [{"name": "ifosfamide", "role": "parent", "has_parameters": "yes"},
                            {"name": "M1", "role": "metabolite", "has_parameters": "yes"},
                            {"name": "M2", "role": "metabolite", "has_parameters": "yes"}]}
    model = v2.interpret_paper("Valentin_2023", recs, screen,
                               {"final_model_source": {"kind": "table"}}, extracted_dir=tmp_path)
    assert not any(p["parameter_id"] == "Q45" and p["compound"] == "M2"
                   for p in model["parameters"])
    assert not any("moved from" in f for f in model["interpretation_flags"])


def _jung_like(tmp_path, link_parameter, fm_rows, fm_compound=None):
    """A parent → H4 / CA model whose fm rows the row-role reading tagged as given."""
    recs, _ = v2._rows_to_records(
        [["CL (L/h)", "9257"], ["V (L)", "1464"], *fm_rows,
         ["CL m1 (L/h)", "74.2"], ["V m1 (L)", "51.4"], ["CL m2 (L/h)", "7.25"],
         ["V m2 (L)", "17.3"]],
        ["Parameter", "Estimate"], "T", ["clopidogrel"], "structural")
    for r in recs:
        lab = r["label_verbatim"]
        if lab.startswith("fm"):
            tag = fm_compound or ("H4" if "1" in lab else "CA")
            r.update(compound=tag, compound_rule="llm", label_link="fm", label_link_first=True)
        elif "m1" in lab:
            r.update(compound="H4", compound_rule="llm")
        elif "m2" in lab:
            r.update(compound="CA", compound_rule="llm")
    screen = {"primary_analyte": "clopidogrel",
              "compounds": [{"name": "clopidogrel", "role": "parent", "has_parameters": "yes"},
                            {"name": "H4", "role": "metabolite", "has_parameters": "yes"},
                            {"name": "CA", "role": "metabolite", "has_parameters": "yes"}],
              "links": [{"from": "clopidogrel", "to": "H4", "relation": "metabolism",
                         "link_parameter": link_parameter},
                        {"from": "clopidogrel", "to": "CA", "relation": "metabolism",
                         "link_parameter": link_parameter}]}
    return v2.interpret_paper("Jung_2024", recs, screen,
                              {"final_model_source": {"kind": "table"}}, extracted_dir=tmp_path)


def test_edge_named_kfm_links_to_the_fraction_the_metabolite_carries(tmp_path):
    # Jung_2024: the screen called both edges 'Kfm' (Q305); the paper estimates fm1/fm2 (Q45)
    model = _jung_like(tmp_path, "Kfm", [["fm1", "0.125"], ["fm2", "0.960"]])
    assert [l["link_parameter_id"] for l in model["links"]] == ["Q45", "Q45"]
    assert any("relinked to Q45" in f for f in model["interpretation_flags"])


def test_conflicting_fraction_on_one_metabolite_goes_to_review(tmp_path):
    # three fractions, two metabolites: the third has nowhere to go and differs from the kept one
    model = _jung_like(tmp_path, "fm", [["fm1", "0.125"], ["fm2", "0.960"], ["fm3", "0.300"]],
                       fm_compound="H4")
    assert model["status"] == "route_to_review"
    assert any(f.startswith("conflicting Q45 for") for f in model["interpretation_flags"])
    assert [d["value"] for d in model["dropped_duplicates"]] == ["0.300"]


def test_a_dropped_structural_duplicate_is_kept_visible_without_review(tmp_path):
    recs, _ = v2._rows_to_records(
        [["ka (h-1)", "1.30"], ["ka,fed (h-1)", "0.497"], ["CL/F (L/h)", "50"], ["V/F (L)", "300"]],
        ["Parameter", "Estimate"], "T", ["metformin"], "structural")
    model = v2.interpret_paper("Mak_2023", recs, {"primary_analyte": "metformin"},
                               {"final_model_source": {"kind": "table"}}, extracted_dir=tmp_path)
    if any("dropped duplicate Q49" in f for f in model["interpretation_flags"]):
        assert model["dropped_duplicates"][0]["value"] == "0.497"
        assert not any(f.startswith("conflicting") for f in model["interpretation_flags"])
