"""metabolite_topology: formation site from the paper's words, and the template a model fits."""
import pytest

from pharmacolib.pk import metabolite_topology as mt


@pytest.mark.parametrize("text,site", [
    # Jung_2024 — the model HAS a hepatic compartment
    ("To account for first-pass metabolism, a hepatic compartment was inserted between the "
     "depot and central compartments.", mt.HEPATIC),
    # Grafeneder_2024 — the sentence ends in citation numbers before the next one starts
    ("A liver compartment was included in the model to account for the first-pass metabolism "
     "of clopidogrel.28,29 To identify factors potentially causing differences, covariates "
     "were tested.", mt.HEPATIC),
    # Wang_2022 — first-pass formation, no hepatic compartment
    ("Concentrations of VEN and ODV were well described with a one-compartment model "
     "incorporating first-pass metabolism.", mt.PRESYSTEMIC),
    # Danielak_2017 — first-pass was TRIED, then dropped
    ("To adequately present the complex absorption and metabolite-formation process, several "
     "issues were tested: first-pass effect, absorption lag time.", mt.CENTRAL),
    ("Including first-pass formation of H4 did not improve the model fit.", mt.CENTRAL),
    # background, not the model
    ("Clopidogrel undergoes extensive first-pass metabolism in humans.", mt.CENTRAL),
    ("", mt.CENTRAL),
])
def test_formation_site(text, site):
    assert mt.formation_site(text)[0] == site


def test_a_hepatic_parameter_settles_the_site_without_text():
    assert mt.formation_site("", [{"parameter_id": "Q368"}])[0] == mt.HEPATIC


def test_paper_text_drops_the_reference_list(tmp_path):
    (tmp_path / "P_extracted.txt").write_text(
        "The model was one-compartment.\n\nReferences\n\n1. First-pass metabolism of X. "
        "A hepatic compartment model.\n")
    t = mt.paper_text(tmp_path, "P")
    assert "hepatic" not in t and mt.formation_site(t)[0] == mt.CENTRAL


def _p(pid, comp="", v="1"):
    return {"parameter_id": pid, "compound": comp, "value": v}


JUNG = [_p("Q63"), _p("Q64"), _p("Q22"), _p("Q45"),
        _p("Q61", "H4"), _p("Q22", "H4"),
        _p("Q63", "CA"), _p("Q64", "CA"), _p("Q22", "CA"), _p("Q30", "CA")]


def test_compartments_per_compound():
    assert mt.n_compartments(JUNG, None, {"H4", "CA"}) == 2
    assert mt.n_compartments(JUNG, "H4") == 1
    assert mt.n_compartments(JUNG, "CA") == 2
    assert mt.n_compartments([_p("Q63"), _p("Q64"), _p("Q77")], None) == 3


def _fit(metabs, params, site, links=(), parent="P"):
    ms = mt.describe(metabs, parent, list(links), params, site, "evidence")
    return ms, mt.fit_template(ms, parent, list(links), params)


def test_jung_2024_fits_pk_3m_3c():
    ms, fit = _fit(["H4", "CA"], JUNG, mt.HEPATIC)
    assert fit["pharmacolibrary"] == "PK_3M_3C"
    assert [(m["formed_from"], m["site"], m["n_cmt"]) for m in ms] == [
        ("P", "hepatic", 1), ("P", "hepatic", 2)]


def test_first_pass_formation_also_fits_pk_3m_3c():
    assert _fit(["M"], [_p("Q63"), _p("Q61", "M")], mt.PRESYSTEMIC)[1]["pharmacolibrary"] \
        == "PK_3M_3C"


def test_central_formation():
    # daunorubicin Drevin_2022: 3-compartment parent + 1 metabolite → PK_3M_9C
    params = [_p("Q63"), _p("Q64"), _p("Q77"), _p("Q61", "M")]
    assert _fit(["M"], params, mt.CENTRAL)[1]["pharmacolibrary"] == "PK_3M_9C"
    # 1C parent + 1C metabolite: PK_3M_9C too (PK_Parent_Metabolite is retired)
    assert _fit(["M"], [_p("Q61"), _p("Q61", "M")], mt.CENTRAL)[1]["pharmacolibrary"] \
        == "PK_3M_9C"


@pytest.mark.parametrize("metabs,links,site,why", [
    (["A", "B", "C"], [], mt.CENTRAL, "3 metabolites"),
    (["A", "B"], [{"from": "P", "to": "A"}, {"from": "A", "to": "B"}], mt.CENTRAL, "chain"),
    (["A"], [{"from": "P", "to": "A"}, {"from": "A", "to": "P"}], mt.CENTRAL, "back-conversion"),
])
def test_what_neither_template_holds(metabs, links, site, why):
    fit = _fit(metabs, [_p("Q61")], site, links)[1]
    assert fit["template"] is None and why in fit["reason"]


def test_back_conversion_of_m1_fits_the_hepatic_template():
    links = [{"from": "P", "to": "A"}, {"from": "A", "to": "P"}]
    assert _fit(["A"], [_p("Q61"), _p("Q61", "A")], mt.HEPATIC, links)[1]["template"] \
        == mt.TEMPLATE_HEPATIC


def test_completeness_names_what_the_engineer_would_default():
    ms, fit = _fit(["H4", "CA"], JUNG, mt.HEPATIC)
    assert mt.completeness({"parameters": JUNG, "metabolites": ms, "template_fit": fit}) == []
    thin = [_p("Q61"), _p("Q22")]
    ms, fit = _fit(["M"], thin, mt.CENTRAL)
    gaps = mt.completeness({"parameters": thin, "metabolites": ms, "template_fit": fit})
    assert gaps == ["M: no volume, no clearance/elimination",
                    "no formation parameter (fm, kfm or CLfm)"]
