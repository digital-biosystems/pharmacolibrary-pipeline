"""The drug page's ADR section: grouped by organ class, merged per reaction, sourced."""
from types import SimpleNamespace

from pharmacolib.docs import build as B


def _a(adr):
    return SimpleNamespace(adr=adr, pubmed={}, papers=None, dir=None)


def _r(stem, term, organ="skin", status="provisional", **kw):
    r = {"stem": stem, "term": term, "organ_class": organ, "status": status,
         "description": f"{term} occurs.", "evidence_snippet": f"{term} was seen in patients.",
         "evidence_kind": "cohort", "incidence": {"text": "", "fraction": None},
         "risk_modifiers": [], "monitoring": []}
    r.update(kw)
    return r


def test_empty_gives_no_section():
    assert B._render_adr_section(_a({}), "x") == ""
    assert B._render_adr_section(_a({"A_2020::rash::1": _r("A_2020", "rash", status="rejected")}), "x") == ""


def test_merge_per_term_and_group_by_organ():
    a = _a({"Smith_2019::rash::1": _r("Smith_2019", "Rash",
                                    incidence={"text": "1-2%", "fraction": [0.01, 0.02]},
                                    risk_modifiers=[{"factor": "", "gene": "HLA-B", "allele": "*58:01"}]),
            "Jones_2021::rash::1": _r("Jones_2021", "rash"),
            "Jones_2021::alt::1": _r("Jones_2021", "ALT increase", organ="liver",
                                     monitoring=[{"tier": "laboratory", "target": "ALT"}])})
    out = B._render_adr_section(a, "x")
    assert "## Adverse drug reactions (ADR)" in out
    assert "2 reaction(s) reported in 2 paper(s)" in out
    assert out.index("### Liver") < out.index("### Skin")
    assert out.count("| Rash |") == 1                       # two records, one row
    assert "1-2%" in out and "HLA-B *58:01" in out and "laboratory: ALT" in out
    assert "Smith 2019" in out and "Jones 2021" in out
    assert "Evidence: Rash (2)" in out


def test_review_flag_when_no_record_is_provisional():
    out = B._render_adr_section(_a({"A_2020::x::1": _r("A_2020", "x", status="route_to_review")}), "x")
    assert "(to review)" in out


def test_table_cells_are_escaped_and_single_line():
    out = B._render_adr_section(_a({"A_2020::x::1": _r("A_2020", "x", description="a | b\n<c>")}), "x")
    row = [ln for ln in out.splitlines() if ln.startswith("| X |")][0]
    assert "a \\| b &lt;c&gt;" in row
