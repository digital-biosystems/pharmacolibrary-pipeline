"""export.pharmacolibrary_models: where a model goes when the library has no package for its
entity, what happens to a package the exporter empties, and the index of what it wrote.

Before, a drug without a level-5 ATC package was skipped ('no ATC package in the library') —
toxins and drugs with a newer ATC code never reached the library — and a re-run that removed a
drug's last model left an empty package behind, still listed in its parent's package.order.
"""
import csv
import json

import yaml

from pharmacolib.export import pharmacolibrary_models as pm

MODEL = """model {mid}
  extends Pharmacolibrary.Pharmacokinetic.Models.PK_1C(
    MM = 0.3,
    Cl = 1e-06,
    Vd = 0.01);
  annotation (experiment(StartTime = 0, StopTime = 86400));
end {mid};
"""


def _pkg(d, within, icon="Icons.PackageDrugs", order=""):
    d.mkdir(parents=True, exist_ok=True)
    (d / "package.mo").write_text(f"within {within};\npackage {d.name}\n  extends {icon};\nend {d.name};\n")
    (d / "package.order").write_text(order)


def _lib(tmp_path):
    root = tmp_path / "lib"
    lib = root / "Pharmacolibrary"
    _pkg(lib, "", order="Drugs\nNonDrugs\n")
    _pkg(lib / "Drugs", "Pharmacolibrary", order="N_NervousSystem\nZ_Unclassified\n")
    _pkg(lib / "Drugs" / "N_NervousSystem", "Pharmacolibrary.Drugs", order="N02B_Analgesics\n")
    _pkg(lib / "Drugs" / "N_NervousSystem" / "N02B_Analgesics", "Pharmacolibrary.Drugs.N_NervousSystem",
         order="N02BA01_Aaa\nN02BZ01_Zzz\n")
    _pkg(lib / "Drugs" / "Z_Unclassified", "Pharmacolibrary.Drugs")
    _pkg(lib / "NonDrugs", "Pharmacolibrary", "Modelica.Icons.Package", "T_toxic_hazardous\n")
    _pkg(lib / "NonDrugs" / "T_toxic_hazardous", "Pharmacolibrary.NonDrugs", "Modelica.Icons.Package")
    return root


def _entity(tmp_path, dirname, manifest, mid, status="curated_candidate"):
    d = tmp_path / "kb" / dirname
    (d / "papers").mkdir(parents=True)
    (d / "models" / "modelica").mkdir(parents=True)
    (d / "manifest.yaml").write_text(yaml.safe_dump(manifest))
    (d / "papers" / "_reviewv2.yaml").write_text(yaml.safe_dump(
        {"Smith_2020::reference": {"review": {"final_status": status}}}))
    (d / "papers" / "Smith_2020_metadata.yaml").write_text(yaml.safe_dump(
        {"authors": "Smith J; Doe A", "year": 2020, "title": "T", "journal": "J", "doi": "10.1/x", "pmid": 42}))
    (d / "models" / "modelica" / f"{mid}.mo").write_text(MODEL.format(mid=mid))
    return d


def _run(d, root, **kw):
    lib = root / "Pharmacolibrary"
    return pm.export_drug(d, root, pm.l5_index(lib), {}, dry_run=kw.pop("dry_run", False),
                          l3s=pm.l3_index(lib), **kw)


def test_toxin_goes_to_nondrugs_and_an_emptied_package_is_removed(tmp_path, monkeypatch):
    monkeypatch.setenv("PHARMACOLIB_DOCS_DIR", str(tmp_path / "site"))
    root = _lib(tmp_path)
    tox = root / "Pharmacolibrary" / "NonDrugs" / "T_toxic_hazardous"
    d = _entity(tmp_path, "toxin_foo_acid", {"common_name": "Foo acid", "t3db_id": "T3D0001"},
                "FooAcid_Smith2020_reference")

    assert _run(d, root, dry_run=True)["created"] and not (tox / "FooAcid").exists()   # dry run writes nothing

    r = _run(d, root)
    assert r["primary"] == "Pharmacolibrary.NonDrugs.T_toxic_hazardous.FooAcid"
    assert (tox / "FooAcid" / "package.mo").read_text().startswith("within Pharmacolibrary.NonDrugs.T_toxic_hazardous;")
    assert (tox / "package.order").read_text().split() == ["FooAcid"]
    assert (tox / "FooAcid" / "package.order").read_text().split() == ["FooAcid", "FooAcid_Smith2020_reference"]
    text = (tox / "FooAcid" / "FooAcid_Smith2020_reference.mo").read_text()
    assert "Foo acid" in text and "ATC code" not in text and pm.MARK in text

    pm.write_index(root, r["index"], {d.name})
    with (root / "Pharmacolibrary" / pm.INDEX_REL).open() as fh:
        rows = {x["model"].split(".")[-1]: x for x in csv.DictReader(fh)}
    assert rows["FooAcid_Smith2020_reference"]["doi"] == "10.1/x"
    assert rows["FooAcid_Smith2020_reference"]["template"] == "PK_1C"
    assert rows["FooAcid"]["kind"] == "default"
    assert rows["FooAcid_Smith2020_reference"]["status"] == "curated_candidate"
    assert rows["FooAcid_Smith2020_reference"]["verdict"] == "Reproduces paper"
    assert rows["FooAcid"]["verdict"] == ""

    # simulated (it runs, the paper reported nothing to compare with) still goes in, marked
    (d / "papers" / "_reviewv2.yaml").write_text(yaml.safe_dump(
        {"Smith_2020::reference": {"review": {"final_status": "simulated"}}}))
    r = _run(d, root)
    assert "FooAcid_Smith2020_reference" in r["written"]
    assert "Simulated (simulated)" in (tox / "FooAcid" / "FooAcid_Smith2020_reference.mo").read_text()
    pm.write_index(root, r["index"], {d.name})
    with (root / "Pharmacolibrary" / pm.INDEX_REL).open() as fh:
        rows = {x["model"].split(".")[-1]: x for x in csv.DictReader(fh)}
    assert rows["FooAcid_Smith2020_reference"]["status"] == "simulated"
    assert rows["FooAcid_Smith2020_reference"]["verdict"] == "Simulated"

    # the review rejects the record: its models go, and so does the package
    (d / "papers" / "_reviewv2.yaml").write_text(yaml.safe_dump(
        {"Smith_2020::reference": {"review": {"final_status": "rejected"}}}))
    dry = _run(d, root, dry_run=True)
    assert dry["pruned"] == ["Pharmacolibrary.NonDrugs.T_toxic_hazardous.FooAcid"] and (tox / "FooAcid").is_dir()
    r = _run(d, root)
    assert len(r["removed"]) == 2 and r["pruned"] == dry["pruned"]
    assert not (tox / "FooAcid").exists() and tox.is_dir()            # the fixed skeleton stays
    assert (tox / "package.order").read_text().split() == []
    pm.write_index(root, r["index"], {d.name})
    with (root / "Pharmacolibrary" / pm.INDEX_REL).open() as fh:
        assert list(csv.DictReader(fh)) == []


def test_drug_without_a_package_gets_one(tmp_path, monkeypatch):
    monkeypatch.setenv("PHARMACOLIB_DOCS_DIR", str(tmp_path / "site"))
    root = _lib(tmp_path)
    drugs = root / "Pharmacolibrary" / "Drugs"
    # an ATC code whose level-3 package exists: a new level-5 package there, order kept sorted
    d = _entity(tmp_path, "drug_bar", {"generic_name": "bar", "atc_codes": ["N02BX99"]},
                "Bar_Smith2020_reference")
    r = _run(d, root)
    l3 = drugs / "N_NervousSystem" / "N02B_Analgesics"
    assert r["primary"].endswith("N02B_Analgesics.N02BX99_Bar")
    assert (l3 / "package.order").read_text().split() == ["N02BA01_Aaa", "N02BX99_Bar", "N02BZ01_Zzz"]
    assert "extends Bar_Smith2020_reference;" in (l3 / "N02BX99_Bar" / "Bar.mo").read_text()
    assert _run(d, root)["created"] == []                              # found by its code next time
    # no ATC code at all
    d2 = _entity(tmp_path, "drug_baz", {"generic_name": "baz"}, "Baz_Smith2020_reference")
    assert _run(d2, root)["primary"] == "Pharmacolibrary.Drugs.Z_Unclassified.Z00_NoAtcCode.Baz"
    assert (drugs / "Z_Unclassified" / "package.order").read_text().split() == ["Z00_NoAtcCode"]
    # nothing accepted, no package: nothing is created
    d3 = _entity(tmp_path, "drug_qux", {"generic_name": "qux"}, "Qux_Smith2020_reference", status="rejected")
    r3 = _run(d3, root)
    assert r3["primary"] is None and not (drugs / "Z_Unclassified" / "Z00_NoAtcCode" / "Qux").exists()


def test_molar_mass_reads_the_library_being_written(tmp_path):
    root = tmp_path / "lib"
    sub = root / "Pharmacolibrary" / "Drugs" / "Substances"
    sub.mkdir(parents=True)
    (sub / "Bar.mo").write_text("within Pharmacolibrary.Drugs.Substances;\npackage Bar\n  extends X(\n    M = 0.3);\nend Bar;\n")
    out = pm.molar_masses("  MM = 0.3,\n", {}, "Pharmacolibrary.Drugs.Substances.Bar", {}, root)
    assert out == "  MM = Pharmacolibrary.Drugs.Substances.Bar.M,\n"
    assert pm.molar_masses("  MM = 0.3,\n", {}, "Pharmacolibrary.Drugs.Substances.Bar", {}, tmp_path / "other") == "  MM = 0.3,\n"


def test_docs_page_of_a_pd_model(tmp_path, monkeypatch):
    """A PD record page (pd_{stem}_{response}.md) names the model's bundle, not a
    _params.json — matching only that name left 168 of 280 PD models without their page."""
    site = tmp_path / "site" / "drugs" / "drug_bar"
    site.mkdir(parents=True)
    (site / "Bar_Smith2020_reference.md").write_text("x Bar_Smith2020_reference/Bar_Smith2020_reference_params.json y")
    (site / "pd_Smith_2020_HR.md").write_text("[fmi](Bar_Smith2020_PD_hr/Bar_Smith2020_PD_hr_fmi.zip)")
    monkeypatch.setenv("PHARMACOLIB_DOCS_DIR", str(tmp_path / "site"))
    d = tmp_path / "kb" / "drug_bar"
    assert pm._docs_page(d, "Bar_Smith2020_reference").endswith("/drug_bar/Bar_Smith2020_reference")
    assert pm._docs_page(d, "Bar_Smith2020_PD_hr").endswith("/drug_bar/pd_Smith_2020_HR")
    assert pm._docs_page(d, "Bar_Smith2020_PD_qt") is None


def test_two_entries_of_one_package_keep_each_others_models(tmp_path, monkeypatch):
    """pipecuronium (nothing accepted) and pipecuronium bromide share M03AC06. The first removed
    the second's models as 'no longer written' and the emptied package with them; the second
    wrote them again into a new package.mo. With the removals deferred to the end of the run,
    only what no entry wrote goes."""
    monkeypatch.setenv("PHARMACOLIB_DOCS_DIR", str(tmp_path / "site"))
    root = _lib(tmp_path)
    lib = root / "Pharmacolibrary"
    l5 = lib / "Drugs" / "N_NervousSystem" / "N02B_Analgesics" / "N02BA01_Aaa"
    _pkg(l5, "Pharmacolibrary.Drugs.N_NervousSystem.N02B_Analgesics")
    (l5 / "package.mo").write_text((l5 / "package.mo").read_text().replace("end ", "// kept\nend "))
    salt = _entity(tmp_path, "drug_aaa_bromide", {"generic_name": "aaa bromide", "atc_codes": ["N02BA01"]},
                   "AaaBromide_Smith2020_reference")
    base = _entity(tmp_path, "drug_aaa", {"generic_name": "aaa", "atc_codes": ["N02BA01"]},
                   "Aaa_Smith2020_reference", status="rejected")
    _run(salt, root)
    (l5 / "Old_Jones1999_reference.mo").write_text(
        (l5 / "AaaBromide_Smith2020_reference.mo").read_text().replace("AaaBromide_Smith2020", "Old_Jones1999"))

    for dry in (True, False):
        l5s, written, deferred = pm.l5_index(lib), set(), {}
        for d in (base, salt):                                  # the entry without a model first
            r = pm.export_drug(d, root, l5s, {}, dry_run=dry, run_written=written,
                               l3s=pm.l3_index(lib), deferred=deferred)
            assert r["removed"] == [] and r["pruned"] == []
        late = pm.remove_deferred(root, deferred, written, dry_run=dry)
        assert [p.split(".")[-1] for p, _ in late["removed"]] == ["Old_Jones1999_reference"]
        assert late["pruned"] == []
    assert "// kept" in (l5 / "package.mo").read_text()
    assert (l5 / "package.order").read_text().split() == ["Aaa", "AaaBromide_Smith2020_reference"]


def test_model_built_from_review_values_goes_in_and_is_not_the_default(tmp_path, monkeypatch):
    """Since 2026-11-17 a model built from a review's reference values is exported; its card names
    the secondary source and a primary-paper model stays the drug's default."""
    monkeypatch.setenv("PHARMACOLIB_DOCS_DIR", str(tmp_path / "site"))
    root = _lib(tmp_path)
    d = _entity(tmp_path, "toxin_foo_acid", {"common_name": "Foo acid", "t3db_id": "T3D0001"},
                "FooAcid_Smith2020_reference")
    (d / "papers" / "_reviewv2.yaml").write_text(yaml.safe_dump({
        "Smith_2020::reference": {"review": {"final_status": "simulated"}},
        "Rev_2021::reference": {"review": {"final_status": "curated_candidate"}}}))
    (d / "papers" / "Rev_2021_metadata.yaml").write_text(yaml.safe_dump(
        {"authors": "Rev R", "year": 2021, "title": "Review", "journal": "J", "doi": "10.1/y", "pmid": 43}))
    mo = d / "models" / "modelica"
    (mo / "FooAcid_Rev2021_reference.mo").write_text(MODEL.format(mid="FooAcid_Rev2021_reference"))
    (mo / "FooAcid_Rev2021_reference.deviation.json").write_text(json.dumps(
        {"interpretation_flags": ["built from REVIEW reference values (Rev_2021) — secondary source"]}))

    sel = pm.selected(d)
    assert {m for m, _, _ in sel["pk"]} == {"FooAcid_Smith2020_reference", "FooAcid_Rev2021_reference"}
    assert not sel["skipped"]
    assert pm.preferred(d, sel["pk"]) == "FooAcid_Smith2020_reference"      # primary beats the review-built curated one

    r = _run(d, root)
    tox = root / "Pharmacolibrary" / "NonDrugs" / "T_toxic_hazardous" / "FooAcid"
    text = (tox / "FooAcid_Rev2021_reference.mo").read_text()
    assert "secondary source" in text and "review article" in text


def test_needs_review_goes_in_flagged_and_is_never_the_default_over_a_reviewed_model(tmp_path, monkeypatch):
    monkeypatch.setenv("PHARMACOLIB_DOCS_DIR", str(tmp_path / "site"))
    root = _lib(tmp_path)
    d = _entity(tmp_path, "drug_bar", {"generic_name": "bar", "atc_codes": ["N02BX99"]},
                "Bar_Smith2020_reference", status="needs_review")
    rv = {"Smith_2020::reference": {"review": {"final_status": "needs_review", "checks": [
        {"id": "T6", "status": "fail", "severity": "blocking", "blocking_reason": "cross_check_disputed"},
        {"id": "T4", "status": "fail", "severity": "advisory", "note": "not a reason"}]}}}
    (d / "papers" / "_reviewv2.yaml").write_text(yaml.safe_dump(rv))
    r = _run(d, root)
    pkg = root / "Pharmacolibrary" / "Drugs" / "N_NervousSystem" / "N02B_Analgesics" / "N02BX99_Bar"
    text = (pkg / "Bar_Smith2020_reference.mo").read_text()
    assert "Bar_Smith2020_reference" in r["written"]
    assert "<b>Needs review.</b>" in text and "second reader" in text and "not a reason" not in text
    assert text.index("Needs review.") < text.index("<table>")
    # the only model needs review: the default is it, and says so
    assert "<b>Needs review.</b>" in (pkg / "Bar.mo").read_text()
    pm.write_index(root, r["index"], {d.name})
    with (root / "Pharmacolibrary" / pm.INDEX_REL).open() as fh:
        rows = {x["model"].split(".")[-1]: x for x in csv.DictReader(fh)}
    assert rows["Bar_Smith2020_reference"]["verdict"] == "Needs review"

    # a reviewed model arrives: it becomes the default, the flagged one stays in, flagged
    (d / "models" / "modelica" / "Bar_Jones2021_reference.mo").write_text(MODEL.format(mid="Bar_Jones2021_reference"))
    (d / "papers" / "Jones_2021_metadata.yaml").write_text(yaml.safe_dump({"authors": "Jones K", "year": 2021}))
    rv["Jones_2021::reference"] = {"review": {"final_status": "simulated"}}
    (d / "papers" / "_reviewv2.yaml").write_text(yaml.safe_dump(rv))
    r = _run(d, root)
    assert r["aliases"] == ["Bar → Bar_Jones2021_reference"]
    assert "Needs review." not in (pkg / "Bar.mo").read_text()
    assert "Needs review." not in (pkg / "Bar_Jones2021_reference.mo").read_text()
    assert (pkg / "Bar_Smith2020_reference.mo").read_text().count("<b>Needs review.</b>") == 1


def test_flagged_pd_model_keeps_its_documentation_under_the_box():
    t = 'model P\n  annotation(Documentation(info = "<html><body><p>doc</p></body></html>"));\nend P;'
    box = pm.needs_review_box(["a core parameter took a library default: E0"])
    out = pm._flag_documentation(t, box)
    assert out.index("Needs review.") < out.index("<p>doc</p>") and pm._flag_documentation(out, box) == out


def test_a_flagged_model_with_a_defaulted_core_parameter_stays_out(tmp_path):
    assert pm.core_defaulted(["unreported model parameter default(s): Cl, ka"])
    assert pm.core_defaulted(["a core parameter took a library default: E0"])
    assert not pm.core_defaulted(["unreported model parameter default(s): ka, F", "cross_check_disputed"])
    d = _entity(tmp_path, "drug_bar", {"generic_name": "bar"}, "Bar_Smith2020_reference")
    (d / "papers" / "_reviewv2.yaml").write_text(yaml.safe_dump({"Smith_2020::reference": {"review": {
        "final_status": "needs_review", "checks": [{"status": "fail", "severity": "blocking",
        "blocking_reason": "unreported model parameter default(s): Vd"}]}}}))
    s = pm.selected(d)
    assert s["pk"] == [] and s["skipped"][0][0] == "Bar_Smith2020_reference"
