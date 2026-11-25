"""Docs display fixes: value_si beside its SI unit at 4 significant figures, canonical units
as a reader writes them, empty cells instead of "not captured", columns empty in every row
dropped, one reader per model across backend spellings, toxin pages only for the toxin store
under the manifest's name, and an efflux transporter's process per tissue."""
from pathlib import Path

import yaml

from pharmacolib import adme_sites as adme
from pharmacolib.docs import build as B
from pharmacolib.docs import nav


def test_value_si_reads_with_its_si_unit_at_four_figures():
    p = {"value": 5.46, "unit_verbatim": "L/h", "unit_canonical": "[l] / [h]",
         "unit_dimension": "[length] ** 3 / [time]", "value_si": 0.0015166666666666666}
    assert B._num(p["value_si"]) == "0.001517"
    assert B._num(1.5166666666e-05) == "1.517e-05"
    assert B._num(3) == "3" and B._num(None) == "" and B._num("n/a") == "n/a"
    assert B._si_unit_of(p) == "m3/s"
    assert B._si_unit_of({**p, "value_si": None}) == ""


def test_canonical_unit_without_the_normalisers_brackets():
    assert B._unit_text("[l] / [h]") == "l/h"
    assert B._unit_text("[l] / [[h] · [kg]]") == "l/(h·kg)"
    assert B._unit_text("[1] / [h]") == "1/h"
    assert B._unit_text("L/h") == "L/h" and B._unit_text(None) == ""


def test_missing_value_is_an_empty_cell():
    assert B._cell(None) == "" and B._cell("  ") == ""
    assert B._iiv_text({}) == ""
    assert B._link_text({"link_method": "exact", "link_confidence": 0.95}) == "exact (0.95)"
    assert B._link_text({"link_method": "exact"}) == "exact"
    assert B._link_text({}) == ""


def test_columns_empty_in_every_row_are_dropped():
    t = B._md_table(["check", "ratio", "tol", "note"],
                    [["C1", "", "—", "x"], ["C3", "", "", ""]])
    assert t[0] == "| check | note |" and t[1] == "|---|---|"
    assert t[2] == "| C1 | x |"
    kept = B._md_table(["value", "unit"], [["1", ""]], keep=("unit",))
    assert kept[0] == "| value | unit |"
    legend = B._shown_legend([("check", "a"), ("ratio", "b")], t)
    assert legend == [("check", "a")]


def test_parameter_table_has_unit_si_and_no_placeholder():
    rows = B._param_table_md([{"parameter_id": "Q22", "name": "CL", "label_verbatim": "CL",
                               "value": 5.46, "unit_verbatim": "L/h",
                               "unit_dimension": "[length] ** 3 / [time]",
                               "value_si": 0.0015166666666666666, "link_method": "exact",
                               "link_confidence": 1.0, "category_id": "Q2"}])
    head, row = rows[0], rows[2]
    assert "| value_si | unit_si |" in head
    assert "0.001517 | m3/s" in row
    assert "not captured" not in "\n".join(rows)


def test_one_model_under_two_backend_spellings_is_one_reader():
    cc = {"readers": {
        "gpt-oss-120b": {"checked_at": "2026-10-10T10:21:04+00:00", "status_effect": "block"},
        "gpt-oss:120b": {"checked_at": "2026-10-05T02:15:48+00:00", "status_effect": "elevate"},
    }, "combined": {"verdict": "disputed", "n_agree": 1, "n_readers": 2}}
    readers = B._xc_readers(cc)
    assert [m for m, _ in readers] == ["gpt-oss-120b"]           # the newest reading
    comb = B._xc_combined(cc)                                     # recomputed over one reader
    assert comb == {"verdict": "disputed", "n_agree": 0, "n_readers": 1}
    assert "1/2" not in B._xc_badge(cc) and "0/1" not in B._xc_badge(cc)


def test_distinct_models_stay_two_readers():
    cc = {"readers": {"gpt-oss:120b": {"checked_at": "a", "status_effect": "elevate"},
                      "openai:gpt-6-luna": {"checked_at": "b", "status_effect": "elevate"}}}
    assert len(B._xc_readers(cc)) == 2
    assert "2/2" in B._xc_badge(cc)


def test_status_label_replaces_the_identifier():
    assert B._status_label("accepted_with_caveats") == "Reproduces with caveats"
    assert B._status_label("extracted") == "Not simulated"
    assert B._status_label("something_new") == "something_new"


def _drug_kb(tmp_path: Path) -> Path:
    d = tmp_path / "drugs" / "drug_metformin" / "papers"
    d.mkdir(parents=True)
    (d.parent / "manifest.yaml").write_text(yaml.safe_dump({"generic_name": "metformin"}),
                                            encoding="utf-8")
    return tmp_path


def test_toxin_mode_does_not_build_a_drug_under_a_toxin_name(tmp_path, monkeypatch):
    monkeypatch.setenv("PHARMACOLIB_TOXIN_MODE", "1")
    kb = _drug_kb(tmp_path)
    assert not B.Artifacts(kb, "metformin").exists
    res = B.build_docs("metformin", docs_dir=tmp_path / "site", kb_dir=kb)
    assert "error" in res["stats"]
    assert not (tmp_path / "site" / "drugs" / "toxin_metformin").exists()
    monkeypatch.delenv("PHARMACOLIB_TOXIN_MODE")
    assert B.Artifacts(kb, "metformin").exists


def test_misrouted_toxin_cards_are_purged(tmp_path):
    kb = _drug_kb(tmp_path)
    (kb / "toxins" / "toxin_lead").mkdir(parents=True)
    site = tmp_path / "site"
    for name in ("toxin_lead", "toxin_metformin"):
        (site / "drugs" / name).mkdir(parents=True)
        (site / "drugs" / name / "README.md").write_text("x", encoding="utf-8")
    assert B.purge_misrouted_toxin_pages(docs_dir=site, kb_dir=kb, dry_run=True) == ["toxin_metformin"]
    assert B.purge_misrouted_toxin_pages(docs_dir=site, kb_dir=kb) == ["toxin_metformin"]
    assert (site / "drugs" / "toxin_lead").is_dir()
    assert not (site / "drugs" / "toxin_metformin").exists()


def test_toxin_page_and_sidebar_use_the_manifest_name(tmp_path, monkeypatch):
    t = tmp_path / "toxins" / "toxin_112_trichloroethane"
    (t / "papers").mkdir(parents=True)
    (t / "manifest.yaml").write_text(yaml.safe_dump({"common_name": "1,1,2-Trichloroethane"}),
                                     encoding="utf-8")
    monkeypatch.setenv("PHARMACOLIB_TOXIN_MODE", "1")
    a = B.Artifacts(tmp_path, "112_trichloroethane")
    assert a.manifest["generic_name"] == "1,1,2-Trichloroethane"
    entries = {"toxin_112_trichloroethane": {"slug": "112_trichloroethane",
                                             "name": "1,1,2-Trichloroethane",
                                             "dir": "toxin_112_trichloroethane"}}
    lines = nav._toxin_section(entries, link_prefix="drugs")
    assert "[1,1,2-trichloroethane <sub>" in lines[1]   # the manifest's name, lower-cased


def test_efflux_transporter_process_follows_the_tissue():
    site = adme.ACTOR_SITES["ABCB1"]
    got = {t: adme.site_process(site, t) for t, _ in site["tissues"]}
    assert got["small intestine"] == "absorption"
    assert got["blood-brain barrier"] == got["placenta"] == got["testis"] == "distribution"
    assert got["kidney"] == got["liver"] == "excretion"
    assert adme.site_process(adme.ACTOR_SITES["ABCG2"], "mammary gland") == "distribution"
    # a transporter without by_tissue keeps its one process everywhere
    s = adme.ACTOR_SITES["SLC22A2"]
    assert adme.site_process(s, "kidney") == s["process"]
    assert adme.actor_process("ABCB1", "transporter", "substrate", "kidney") == "excretion"


def test_paper_reference_keeps_reference_scenario_cmax_only():
    rv = {"checks": [
        {"id": "T1_cmax", "scenario": "reference", "expected": 0.0012, "source": "A_2020:table"},
        {"id": "T1_cmax", "scenario": "renal", "expected": 0.005},
        {"id": "T1_auc", "scenario": "reference", "expected": 4994},
        {"id": "T1_cmax[M1]", "scenario": "reference", "expected": 0.0003},
        {"id": "T1_cmax", "scenario": "reference", "expected": None}]}
    ref = B._paper_reference(rv)
    assert ref == {"cmax": [{"value_si": 0.0012, "source": "A_2020:table"},
                            {"value_si": 0.0003, "source": "", "observable": "M1"}]}
    assert B._paper_reference({}) == {}


def test_sim_controls_drop_weight_when_the_paper_volume_is_absolute():
    payload = {"parameters": {"weight": 70, "Cl": 1e-4, "VdPerKg": 1e-3, "adminMass": 5e-4,
                              "adminCount": 1}, "stop_time": 86400}
    meta = {"vr": {k: i for i, k in enumerate(
        ["weight", "Cl", "VdPerKg", "adminMass", "adminCount", "adminPeriod"])},
            "parameters": {"adminPeriod": 28800}}
    keys = lambda cs: [c["key"] for c in cs]
    absolute = B.sim_controls_for(payload, meta, volume_per_kg=False)
    assert "weight" not in keys(absolute)
    assert "absolute volume" in next(c for c in absolute if c["key"] == "VdPerKg")["note"]
    per_kg = B.sim_controls_for(payload, meta, volume_per_kg=True)
    assert "weight" in keys(per_kg)
    assert not any(c.get("note") for c in per_kg)
    unknown = B.sim_controls_for(payload, meta)
    assert "Scales the volume" in next(c for c in unknown if c["key"] == "weight")["note"]
    assert next(c for c in unknown if c["key"] == "adminPeriod")["needs"] == "adminCount"


def test_volume_per_kg_reads_the_parent_volume_unit():
    r = lambda *ps: {"interpret": {"parameters": list(ps)}}
    v = lambda u, **kw: {"parameter_id": "Q61", "value": 1.2, "unit_verbatim": u, **kw}
    assert B._volume_per_kg(r(v("L/kg"))) is True
    assert B._volume_per_kg(r(v("L"))) is False
    assert B._volume_per_kg(r(v("L/kg", compound="M1"))) is None
    assert B._volume_per_kg(r()) is None


def test_curator_queue_lists_each_record_once_under_its_first_reason():
    from pharmacolib.docs import build_set
    entries = {"x": {"slug": "x", "name": "Xdrug", "dir": "drug_x", "details": [
        {"model_id": "M1", "label": "A_2020 · reference", "status": "needs_review",
         "internal": "route_to_review", "stale": True, "xc": "disputed"},
        {"model_id": "M2", "label": "B_2021 · reference", "status": "needs_review",
         "internal": "model_quarantined", "stale": False, "xc": "unchecked"},
        {"model_id": "M3", "label": "C_2022 · reference", "status": "reproduces",
         "internal": "replicated", "stale": False, "xc": "confirmed"},
        {"model_id": "M4", "label": "old entry"}]}}
    pages = build_set.review_pages(entries)
    assert set(pages) == {"review/README.md", "review/disputed.md", "review/quarantined.md",
                          "review.md"}
    assert pages["review/disputed.md"].count("drugs/drug_x/M1.md") == 1
    assert "## Disputed by a second reader (1)" in pages["review/disputed.md"]
    assert "/drugs/drug_x/M1.md" in pages["review/disputed.md"]   # root-path form
    assert "/drugs/drug_x/M2.md" in pages["review/quarantined.md"]
    assert "M3.md" not in "".join(pages.values())
    assert "M4.md" not in "".join(pages.values())
    assert "| Disputed by a second reader | 1 | [disputed](/review/disputed) |" \
        in pages["review/README.md"]
    assert "| Stale verdict | — | — |" in pages["review/README.md"]


def test_cite_box_names_the_paper_and_the_record():
    cit = {"matched": True, "doi": "10.1/abc", "authors": ["Smith J"], "title": "A model",
           "journal": "J Pharm", "year": 2020}
    text = "\n".join(B._cite_box("metformin", "D_Metformin_Smith2020_reference", cit))
    assert "https://doi.org/10.1/abc" in text
    assert "@misc{pharmacolibrary_DMetforminSmith2020reference," in text
    assert "drugs/drug_metformin/D_Metformin_Smith2020_reference" in text
    assert "not set yet" in text


def test_cite_box_links_the_record_page_not_the_model_id():
    # a PGx (or PD) page is not named by its model id: the link went to a page that does not
    # exist (clopidogrel pgx_Jung_2024_CYP2C19_Q45 serves Clopidogrel_Jung2024_reference_PGx_CYP2C19)
    text = "\n".join(B._cite_box("clopidogrel", "Clopidogrel_Jung2024_reference_PGx_CYP2C19",
                                 None, page="pgx_Jung_2024_CYP2C19_Q45"))
    assert "#/drugs/drug_clopidogrel/pgx_Jung_2024_CYP2C19_Q45>" in text
    assert "url    = {https://pharmacolibrary.github.io/#/drugs/drug_clopidogrel/pgx_Jung_2024_CYP2C19_Q45}" in text
    assert "model `Clopidogrel_Jung2024_reference_PGx_CYP2C19`" in text
    assert "#/drugs/drug_clopidogrel/Clopidogrel_Jung2024_reference_PGx_CYP2C19" not in text


def test_a_string_study_population_is_its_label():
    r = {"interpret": {"study_population": "healthy Korean volunteers"}, "screen": {}}
    assert B._population_of(r)[0] == "healthy Korean volunteers"
    assert B._is_healthy(r)
