"""The title/abstract download gate (literature.triage_gate), the abstract quality check it
relies on (literature.abstract_quality), the three-domain triage answer, and the
domain-aware full-text skip in download (_relevance_skip_stems)."""
import yaml
import pytest

from pharmacolib.literature import abstract_quality as aq
from pharmacolib.literature import download as dl
from pharmacolib.literature import triage_gate as tg

REAL = ("Population pharmacokinetics of the drug were characterised in 120 adults. " * 8).strip()


# ── abstract quality ──────────────────────────────────────────────────────────

@pytest.mark.parametrize("abstract,title,ok,why", [
    (REAL, "A popPK study", True, ""),
    ("", "T", False, "no abstract"),
    ("[This corrects the article DOI: 10.3389/fped.2020.00372.].", "T", False, "notice"),
    ("Erratum: the dose in Table 2 was wrong. " * 20, "T", False, "notice"),
    ("Abstracts from the 58th European Society meeting " * 20, "T", False, "meeting"),
    ("A popPK study of ibuprofen.", "A popPK study of ibuprofen", False, "repeats the title"),
    ("A patient showed excessive concentrations after normal doses.", "T", False, "too short"),
])
def test_is_real_abstract(abstract, title, ok, why):
    got, reason = aq.is_real_abstract({"abstract": abstract, "title": title})
    assert got is ok and why in reason


# ── domains ───────────────────────────────────────────────────────────────────

def test_domains_of_query_types():
    assert tg.domains_of("population_pk") == {"poppk"}
    assert tg.domains_of("pkpd_modeling") == {"poppk", "pd"}
    assert tg.domains_of("pd_effect") == {"pd"}
    assert tg.domains_of("pgx_poppk") == {"pgx"}
    assert tg.domains_of("fallback_pk_dose_response") == {"poppk"}
    assert tg.domains_of("fallback_pd_dosimetry") == {"pd"}
    for exempt in ("clinpgx_citations", "imported_pdf", "something_new"):
        assert tg.domains_of(exempt) is None


def test_listed_unions_domains_and_an_exempt_listing_wins():
    rec = {"queries": [
        {"type": "population_pk", "articles": [{"pmid": "1"}, {"pmid": "2"}]},
        {"type": "pd_effect", "articles": [{"pmid": "1"}]},
        {"type": "clinpgx_citations", "articles": [{"pmid": "2"}]}]}
    got = tg.listed(rec)
    assert got["1"][1] == {"poppk", "pd"} and got["2"][1] is None


# ── skip_map ──────────────────────────────────────────────────────────────────

def _tri(scores, real=True, version=2):
    return {"triage_version": version, "real_abstract": real, "scores": scores,
            "score": scores.get("poppk", 0)}


def _drug(tmp_path, queries, triage, monkeypatch, truth=()):
    d = tmp_path / "drug_x"
    p = d / "papers"
    p.mkdir(parents=True)
    (p / "pubmed_results.yaml").write_text(yaml.safe_dump({"queries": queries}))
    (p / tg.TRIAGE_FILE).write_text(yaml.safe_dump(triage))
    import pharmacolib.evaluation.truth as ct
    monkeypatch.setattr(ct, "truth_paper_stems", lambda drug: set(truth))
    monkeypatch.delenv("PK_TRIAGE_GATE", raising=False)
    return d


def test_skip_only_real_abstracts_low_in_every_listing_domain(tmp_path, monkeypatch):
    q = [{"type": "population_pk", "articles": [{"pmid": str(i)} for i in range(1, 6)]},
         {"type": "pd_effect", "articles": [{"pmid": "2"}]}]
    d = _drug(tmp_path, q, {
        "1": _tri({"poppk": 1, "pd": 0, "pgx": 0}),               # skip
        "2": _tri({"poppk": 0, "pd": 6, "pgx": 0}),               # PD keeps it
        "3": _tri({"poppk": 0, "pd": 0, "pgx": 0}, real=False),   # no real abstract
        "4": {"score": 0},                                        # version 1: no domains
        "5": _tri({"poppk": 2, "pd": 0, "pgx": 0}),               # above the cut-off
    }, monkeypatch)
    assert set(tg.skip_map(d)) == {"1"}


def test_pgx_skips_only_on_a_zero(tmp_path, monkeypatch):
    q = [{"type": "pharmacogenomics", "articles": [{"pmid": "1"}, {"pmid": "2"}]},
         {"type": "population_pk", "articles": [{"pmid": "3"}]}]
    d = _drug(tmp_path, q, {"1": _tri({"poppk": 0, "pd": 0, "pgx": 1}),   # PGx 1: kept
                            "2": _tri({"poppk": 0, "pd": 0, "pgx": 0}),   # PGx 0: skipped
                            "3": _tri({"poppk": 1, "pd": 0, "pgx": 0})},  # popPK 1: skipped
              monkeypatch)
    assert tg.skip_max() == 1 and tg.skip_max("pgx") == 0
    got = tg.skip_map(d)
    assert set(got) == {"2", "3"} and got["2"] == "triage pgx 0 <= 0"


def test_truth_and_wanted_papers_are_never_skipped(tmp_path, monkeypatch):
    q = [{"type": "population_pk", "articles": [{"pmid": "1"}, {"pmid": "2"}]}]
    d = _drug(tmp_path, q, {"1": _tri({"poppk": 0, "pd": 0, "pgx": 0}),
                            "2": _tri({"poppk": 0, "pd": 0, "pgx": 0})},
              monkeypatch, truth={"Truth_2020"})
    p = d / "papers"
    (p / "Truth_2020_metadata.yaml").write_text(yaml.safe_dump({"pmid": "1"}))
    (p / "_wanted_pdfs.yaml").write_text(yaml.safe_dump({"papers": [{"pmid": "2"}]}))
    assert tg.skip_map(d) == {}


def test_gate_off_by_env_and_for_toxins(tmp_path, monkeypatch):
    q = [{"type": "population_pk", "articles": [{"pmid": "1"}]}]
    d = _drug(tmp_path, q, {"1": _tri({"poppk": 0, "pd": 0, "pgx": 0})}, monkeypatch)
    assert tg.skip_map(d)
    monkeypatch.setenv("PK_TRIAGE_GATE", "0")
    assert tg.skip_map(d) == {}
    monkeypatch.delenv("PK_TRIAGE_GATE")
    monkeypatch.setattr(tg.paths, "toxin_mode", lambda: True)
    assert tg.skip_map(d) == {}


def test_to_triage_leaves_out_pdfs_exempt_and_current_entries(tmp_path, monkeypatch):
    q = [{"type": "population_pk", "articles": [{"pmid": str(i)} for i in range(1, 5)]},
         {"type": "clinpgx_citations", "articles": [{"pmid": "9"}]}]
    d = _drug(tmp_path, q, {"2": _tri({"poppk": 5, "pd": 0, "pgx": 0}),
                            "3": {"score": 4}}, monkeypatch)
    p = d / "papers"
    (p / "A_2020_metadata.yaml").write_text(yaml.safe_dump({"pmid": "1"}))
    (p / "A_2020.pdf").write_bytes(b"%PDF")
    assert sorted(a["pmid"] for a in tg.to_triage(d)) == ["3", "4"]   # 3: version 1


# ── download ──────────────────────────────────────────────────────────────────

def test_download_keeps_the_metadata_record_and_stamps_it(tmp_path):
    p = tmp_path / "papers"
    p.mkdir()
    art = {"pmid": "123", "doi": "10.1/x", "title": "Off-topic", "abstract": REAL,
           "authors": "Smith J", "year": "2020"}
    st = dl.process_article(art, p, force=False, triage_skip={"123": "triage poppk 0 <= 1"})
    assert st == "skipped_triage"
    metas = list(p.glob("*_metadata.yaml"))
    assert len(metas) == 1 and not list(p.glob("*.pdf"))
    m = yaml.safe_load(metas[0].read_text())
    assert m["skipped_by_triage"] == "triage poppk 0 <= 1" and m["pmid"] == "123"


def test_force_ignores_the_gate(tmp_path, monkeypatch):
    p = tmp_path / "papers"
    p.mkdir()
    called = []
    monkeypatch.setattr(dl, "try_europepmc", lambda *a: called.append(1) or None)
    for name in ("try_semantic_scholar", "try_unpaywall", "try_openalex"):
        monkeypatch.setattr(dl, name, lambda *a: None)
    monkeypatch.setattr(dl, "_save_supplementary", lambda *a, **k: None)
    art = {"pmid": "123", "title": "T", "abstract": REAL, "authors": "Smith J", "year": "2020"}
    st = dl.process_article(art, p, force=True, triage_skip={"123": "x"})
    assert st != "skipped_triage" and called


def test_full_text_skip_keeps_papers_the_pd_or_pgx_screen_kept(tmp_path):
    p = tmp_path / "papers"
    p.mkdir()
    (p / "_pk_relevance.yaml").write_text(yaml.safe_dump(
        {"A_2020": {"score": 0}, "B_2020": {"score": 0}, "C_2020": {"score": 0},
         "D_2020": {"score": 8}}))
    (p / "_pd_relevance.yaml").write_text(yaml.safe_dump({"A_2020": {"relevance": 8}}))
    (p / "_pgx_relevance.yaml").write_text(yaml.safe_dump({"B_2020": {"relevance": 7}}))
    assert dl._relevance_skip_stems(p, 5) == {"C_2020"}


# ── triage answer ─────────────────────────────────────────────────────────────

def test_triage_needs_all_three_scores(tmp_path, monkeypatch):
    from pharmacolib.pk import screen
    pdir = tmp_path / "papers"
    pdir.mkdir()
    monkeypatch.setattr(screen, "papers_dir", lambda drug: pdir)
    answers = iter(["poppk: 3\npd: 1\nreason: half an answer",
                    "poppk: 3\npd: 1\npgx: 0\nreason: whole"])

    class B:
        def complete(self, system, user):
            return next(answers)

    monkeypatch.setattr(screen, "make_backend", lambda *a, **k: B())
    art = [{"pmid": "1", "title": "T", "abstract": REAL}]
    assert "1" not in screen.triage_abstracts("x", art, backend="einfracz", model="m")
    out = screen.triage_abstracts("x", art, backend="einfracz", model="m")
    assert out["1"]["scores"] == {"poppk": 3, "pd": 1, "pgx": 0}
    assert out["1"]["real_abstract"] is True and out["1"]["triage_version"] == 2
