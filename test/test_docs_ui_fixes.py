"""UI follow-ups: no internal codes or module names in page prose, one reader
per model whatever host served it, a report link on every page kind, uptake transporters
under the process they serve per tissue, and the citation on "About this site"."""
from pharmacolib import adme_sites
from pharmacolib.docs import build as b
from pharmacolib.docs import build_set


def test_same_weights_from_two_hosts_are_one_reader():
    cc = {"readers": {
        "ollama:gpt-oss:120b": {"status_effect": "kept", "checked_at": "2026-10-01"},
        "einfracz:gpt-oss-120b": {"status_effect": "kept", "checked_at": "2026-10-02"},
        "openai:gpt-6-luna": {"status_effect": "kept", "checked_at": "2026-09-01"},
    }}
    assert [m for m, _ in b._xc_readers(cc)] == ["einfracz:gpt-oss-120b", "openai:gpt-6-luna"]


def test_status_codes_read_as_public_terms():
    assert b._plain_codes("status held at route_to_review — not promoted") == \
        'status held at "Needs review" — not promoted'
    # a plain English word is not a code
    assert b._plain_codes("value extracted from table 2") == "value extracted from table 2"


def test_iso_timestamp_is_a_minute_stamp():
    assert b._stamp("2026-10-19T20:10:18.651293+00:00") == "2026-10-19 20:10 UTC"


def test_footer_names_the_release_not_the_module(monkeypatch):
    monkeypatch.setattr(b, "RELEASE", "v26.09")
    assert b._footer_release() == "Pharmacolibrary v26.09"
    assert "docs.py" not in b._footer_release()


def test_report_link_for_pd_record_and_drug_page():
    pd = b._report_link("metformin", {"id": "pd_Mehta_2022_autophagy", "stem": "Mehta_2022"})
    assert "Report a problem with this record" in pd and "pd_Mehta_2022_autophagy" in pd
    page = b._report_link("metformin")
    assert "Report a problem with this page" in page and '<a href="#/issues?title=%5Bmetformin%5D&amp;body=' in page
    assert "github.com" not in page                    # the tracker is named only by /issues


def test_uptake_transporters_leave_absorption_outside_the_gut():
    octn2 = adme_sites.ACTOR_SITES["SLC22A5"]
    assert adme_sites.site_process(octn2, "small intestine") == "absorption"
    assert adme_sites.site_process(octn2, "kidney") == "excretion"
    assert adme_sites.site_process(octn2, "skeletal muscle") == "distribution"
    assert adme_sites.site_process(adme_sites.ACTOR_SITES["SLCO2B1"], "liver") == "metabolism"


def test_about_page_carries_the_citation(tmp_path):
    build_set._write_pipeline(tmp_path, "", force=True, written=[], skipped=[])
    text = (tmp_path / "pipeline.md").read_text(encoding="utf-8")
    assert text.splitlines()[2] == "# About this site"
    assert "https://doi.org/10.3384/ecp21861" in text and "@inproceedings" not in text   # plain citation, no BibTeX
