from types import SimpleNamespace
import sys

import yaml

from pharmacolib.pk import extract_full
from pharmacolib.pk import scholarv2
from pharmacolib.pk import screen as poppk_screen


def test_ocr_runs_only_for_pages_with_sparse_native_text_and_caches_result(tmp_path, monkeypatch):
    pdf = tmp_path / "scan.pdf"
    pdf.write_bytes(b"%PDF-test")

    class Page:
        def __init__(self, native, ocr):
            self.native, self.ocr, self.ocr_calls = native, ocr, 0

        def get_text(self, kind, textpage=None):
            return self.native if textpage is None else self.ocr

        def get_textpage_ocr(self, **kwargs):
            self.ocr_calls += 1
            return object()

    class Document:
        def __init__(self, pages):
            self.pages = pages

        def __enter__(self):
            return self

        def __exit__(self, *_):
            return False

        def __iter__(self):
            return iter(self.pages)

    pages = [Page("native text " * 20, "unused"),
             Page("title", "Clearance 2.4 L/h and volume 18 L " * 20)]
    monkeypatch.setattr(extract_full.shutil, "which", lambda _: "/usr/bin/tesseract")
    monkeypatch.setitem(sys.modules, "fitz", SimpleNamespace(open=lambda _: Document(pages)))

    text, provenance = extract_full.ocr_sparse_pdf_pages(tmp_path, "Study_2020", pdf)

    assert "Clearance 2.4 L/h" in text
    assert "Tesseract OCR (1 sparse page(s))" == provenance
    assert pages[0].ocr_calls == 0
    assert pages[1].ocr_calls == 1
    cache = tmp_path / "extracted" / "Study_2020_screen_ocr.txt"
    assert cache.read_text(encoding="utf-8") == text

    # Existing recovery is reused without reopening the PDF or invoking OCR again.
    monkeypatch.setitem(sys.modules, "fitz", SimpleNamespace(open=lambda _: (_ for _ in ()).throw(
        AssertionError("cached OCR should be reused"))))
    assert extract_full.ocr_sparse_pdf_pages(tmp_path, "Study_2020", pdf)[0] == text


def test_screen_requests_ocr_only_when_ordinary_evidence_is_too_thin(tmp_path, monkeypatch):
    paper = SimpleNamespace(stem="Study_2020", path=tmp_path / "Study_2020.pdf",
                            is_metadata=False)
    paper.path.write_bytes(b"%PDF-test")
    monkeypatch.setattr(poppk_screen, "gather_text", lambda *args: ("short", "native"))
    monkeypatch.setattr(poppk_screen, "gather_tables", lambda *args: ([], "none"))
    monkeypatch.setattr(poppk_screen, "gather_param_lines", lambda *args: ([], "none"))
    calls = []
    monkeypatch.setattr(
        poppk_screen, "ocr_sparse_pdf_pages",
        lambda *args: calls.append(args) or ("Recovered methods and parameter table. " * 20,
                                             "Tesseract OCR (2 sparse page(s))"),
    )

    evidence = poppk_screen._screen_evidence(tmp_path, paper, "grobid", "http://grobid")

    assert len(calls) == 1
    assert "=== OCR RECOVERED TEXT ===" in evidence
    assert "Recovered methods and parameter table." in evidence

    calls.clear()
    monkeypatch.setattr(poppk_screen, "gather_text", lambda *args: ("Useful full text. " * 40, "native"))
    poppk_screen._screen_evidence(tmp_path, paper, "grobid", "http://grobid")
    assert calls == []


def test_full_extractor_reuses_the_cached_screen_ocr(tmp_path):
    extracted = tmp_path / "extracted"
    extracted.mkdir()
    (extracted / "Study_2020_extracted.txt").write_text("Native text.", encoding="utf-8")
    (extracted / "Study_2020_screen_ocr.txt").write_text(
        "=== OCR page 7 ===\nCL 2.4 L/h; V 18 L.", encoding="utf-8")

    text, provenance = extract_full.gather_text(
        tmp_path, "Study_2020", tmp_path / "Study_2020.pdf", "grobid", "http://grobid")

    assert "Native text." in text and "CL 2.4 L/h" in text
    assert "selective screen OCR" in provenance


def test_cached_exposure_response_is_removed_before_locate_or_transcribe(tmp_path, monkeypatch):
    papers = tmp_path / "papers"
    papers.mkdir()
    cache = papers / scholarv2.SCREEN_FILE
    cache.write_text(yaml.safe_dump({"Study_2020": {
        "is_poppk": "yes", "paper_class": "exposure_response",
        "models_target_drug": "yes", "dose_compound": "amoxicillin",
        "primary_analyte": "amoxicillin",
    }}), encoding="utf-8")
    monkeypatch.setattr(scholarv2.paths, "find_drug_dir", lambda _: tmp_path)
    monkeypatch.setattr(scholarv2, "papers_dir", lambda _: papers)
    monkeypatch.setattr(scholarv2, "_drug_name_set", lambda *args, **kwargs: {"amoxicillin"})
    monkeypatch.setattr(scholarv2, "group_papers", lambda *args, **kwargs: [])

    kept = scholarv2.screen("amoxicillin", backend="ollama")

    assert kept == set()
    updated = yaml.safe_load(cache.read_text(encoding="utf-8"))["Study_2020"]
    assert updated["excluded_reason"].startswith("exposure_response")


def test_screen_does_not_return_explicit_exposure_response_for_pop_pk(tmp_path, monkeypatch):
    papers = tmp_path / "papers"
    papers.mkdir()
    cache = papers / scholarv2.SCREEN_FILE
    cache.write_text(yaml.safe_dump({"Study_2020": {
        "is_poppk": "yes", "paper_class": "exposure_response",
        "models_target_drug": "yes", "dose_compound": "amoxicillin",
        "primary_analyte": "amoxicillin",
    }}), encoding="utf-8")
    monkeypatch.setattr(scholarv2.paths, "find_drug_dir", lambda _: tmp_path)
    monkeypatch.setattr(scholarv2, "papers_dir", lambda _: papers)
    monkeypatch.setattr(scholarv2, "_drug_name_set", lambda *args, **kwargs: {"amoxicillin"})
    monkeypatch.setattr(scholarv2, "group_papers", lambda *args, **kwargs: [])

    assert scholarv2.screen("amoxicillin", backend="ollama") == set()
