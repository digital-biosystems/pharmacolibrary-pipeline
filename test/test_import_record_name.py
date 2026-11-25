"""A pasted paper with no DOI/PMID is named by the user's record name, else by the LLM's author/year."""
from pharmacolib.literature import import_manual as im


def test_record_name_cleaned():
    assert im.record_name("Smith 2024") == "Smith_2024"
    assert im.record_name("../x") == ""
    assert im.record_name("") == ""


def test_user_name_wins(monkeypatch):
    monkeypatch.setattr(im, "llm_author_year", lambda *a, **k: (_ for _ in ()).throw(AssertionError))
    assert im._unidentified_stem("text", "Doe_2023", {"backend": "x"}) == ("Doe_2023", {})


def test_llm_author_year_used(monkeypatch):
    monkeypatch.setattr(im, "llm_author_year", lambda text, **k: ("Novák", "2025"))
    stem, meta = im._unidentified_stem("Novák J. ... 2025", "", {"backend": "x"})
    assert stem.endswith("_2025") and meta["bibliography_source"] == "llm"


def test_year_must_be_printed(monkeypatch):
    class B:
        def complete(self, s, u):
            return '{"surname": "Smith", "year": "2019"}'
    import pharmacolib.pk.agent as agent
    monkeypatch.setattr(agent, "make_backend", lambda *a, **k: B())
    assert im.llm_author_year("Smith A. Poster, ASCPT 2024", backend="ollama") == ("Smith", "")
    assert im.llm_author_year("Smith A. Poster 2019", backend="ollama") == ("Smith", "2019")


def test_no_backend_no_call():
    assert im.llm_author_year("Smith 2019", backend=None) == ("", "")
