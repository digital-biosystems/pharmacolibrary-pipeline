"""Dashboard 'paper' job: upload ONE PDF for a named drug; orchestrate.sh --import-pdf runs it."""
from __future__ import annotations

import io
from pathlib import Path

import yaml

from pharmacolib.dashboard import app as dashboard_app
from pharmacolib.dashboard.worker import _command
from pharmacolib.literature import import_manual
from test_dashboard_jobs import _dashboard

PDF = b"%PDF-1.4\n% test\n"


def _drug(tmp_path: Path, monkeypatch) -> Path:
    drug_dir = tmp_path / "kb" / "drug_alpha"
    (drug_dir / "papers").mkdir(parents=True)
    monkeypatch.setattr(dashboard_app, "_drug_directory", lambda name: drug_dir)
    return drug_dir


def _client(tmp_path, monkeypatch):
    app, client = _dashboard(tmp_path, monkeypatch)
    app.config["UPLOAD_DIR"] = tmp_path / "uploads"
    launched = {}

    def fake_launch(_app, spec):
        launched["spec"] = spec
        return {"id": "fake-job", "kind": spec["kind"], "target": spec["target"],
                "resource_name": spec["resource"]["name"], "status": "queued"}

    monkeypatch.setattr(dashboard_app, "_launch_job", fake_launch)
    return client, launched


def test_paper_upload_queues_a_paper_job_with_the_saved_pdf(tmp_path, monkeypatch):
    _drug(tmp_path, monkeypatch)
    client, launched = _client(tmp_path, monkeypatch)
    response = client.post("/api/jobs/paper", content_type="multipart/form-data", data={
        "file": (io.BytesIO(PDF), "Smith 2024; final.pdf"), "drug": "alpha",
        "resource_id": "test-ollama", "xcheck": "false", "identifier": "32343088"})
    assert response.status_code == 201, response.json
    spec = launched["spec"]
    assert spec["kind"] == "paper" and spec["target"] == "alpha" and spec["drug_keys"] == ["alpha"]
    saved = Path(spec["upload_path"])
    assert saved.parent == tmp_path / "uploads" and saved.read_bytes() == PDF
    assert ";" not in spec["upload_name"]
    command = _command(spec)
    i = command.index("--import-pdf")
    assert command[i:i + 4] == ["--import-pdf", str(saved), "--import-name", spec["upload_name"]]
    assert command[-2:] == ["--import-id", "32343088"]
    assert command[1].endswith("scripts/agents/orchestrate.sh") and command[2] == "alpha"


def test_paper_upload_refuses_a_non_pdf_and_a_missing_file(tmp_path, monkeypatch):
    _drug(tmp_path, monkeypatch)
    client, launched = _client(tmp_path, monkeypatch)
    bad = client.post("/api/jobs/paper", content_type="multipart/form-data", data={
        "file": (io.BytesIO(b"<html>"), "x.pdf"), "drug": "alpha", "resource_id": "test-ollama"})
    assert bad.status_code == 400 and "not a PDF" in bad.json["error"]
    none = client.post("/api/jobs/paper", content_type="multipart/form-data",
                       data={"drug": "alpha", "resource_id": "test-ollama"})
    assert none.status_code == 400 and not launched
    inject = client.post("/api/jobs/paper", content_type="multipart/form-data", data={
        "file": (io.BytesIO(PDF), "x.pdf"), "drug": "alpha", "resource_id": "test-ollama",
        "identifier": "10.1/x; rm -rf ~"})
    assert inject.status_code == 400 and not launched


def _offline(monkeypatch, *, doi="", text="A tolvaptan study"):
    monkeypatch.setattr(import_manual, "extract_text", lambda _p: text)
    monkeypatch.setattr(import_manual, "find_doi", lambda _t: doi)
    monkeypatch.setattr(import_manual, "find_pmid", lambda _t: "")
    monkeypatch.setattr(import_manual, "pubmed_by_title", lambda *a, **k: None)
    monkeypatch.setattr(import_manual, "enrich_metadata", lambda *a, **k: {
        "title": "Population PK of tolvaptan", "authors": "Smith J; Doe A", "year": "2024"})


def test_import_into_drug_files_a_new_paper_as_author_year(tmp_path, monkeypatch):
    _offline(monkeypatch, doi="10.1000/xyz")
    drug_dir = tmp_path / "drug_tolvaptan"
    (drug_dir / "papers").mkdir(parents=True)
    src = tmp_path / "upload.pdf"
    src.write_bytes(PDF)
    r = import_manual.import_into_drug(src, drug_dir, use_grobid=False)
    assert r["status"] == "new" and r["stem"] == "Smith_2024"
    assert (drug_dir / "papers" / "Smith_2024.pdf").read_bytes() == PDF and src.exists()
    meta = yaml.safe_load((drug_dir / "papers" / "Smith_2024_metadata.yaml").read_text())
    assert meta["pdf_source"] == "manual" and meta["doi"] == "10.1000/xyz"
    res = yaml.safe_load((drug_dir / "papers" / "pubmed_results.yaml").read_text())
    assert [q["type"] for q in res["queries"]] == ["manual"]


def test_import_into_drug_reuses_the_existing_record(tmp_path, monkeypatch):
    _offline(monkeypatch, doi="10.1000/known")
    drug_dir = tmp_path / "drug_tolvaptan"
    pdir = drug_dir / "papers"
    pdir.mkdir(parents=True)
    (pdir / "Hines_2020_metadata.yaml").write_text(yaml.safe_dump({
        "title": "Tolvaptan for ADPKD", "doi": "10.1000/known", "pdf_source": "none",
        "failed_sources": ["unpaywall"], "skipped_by_triage": "triage pd 1"}))
    src = tmp_path / "upload.pdf"
    src.write_bytes(PDF)
    r = import_manual.import_into_drug(src, drug_dir, use_grobid=False)
    assert r == {**r, "status": "existing", "stem": "Hines_2020"}
    meta = yaml.safe_load((pdir / "Hines_2020_metadata.yaml").read_text())
    assert meta["pdf_source"] == "manual" and meta["title"] == "Tolvaptan for ADPKD"
    assert "failed_sources" not in meta and "skipped_by_triage" not in meta
    assert not (pdir / "pubmed_results.yaml").exists()


def test_import_into_drug_uses_the_given_identifier_and_the_drugs_title(tmp_path, monkeypatch):
    _offline(monkeypatch)
    drug_dir = tmp_path / "drug_tolvaptan"
    pdir = drug_dir / "papers"
    pdir.mkdir(parents=True)
    (pdir / "Hines_2020_metadata.yaml").write_text(yaml.safe_dump({
        "title": "Tolvaptan for autosomal dominant polycystic kidney disease", "pmid": "32343088"}))
    src = tmp_path / "upload.pdf"
    src.write_bytes(PDF)
    by_id = import_manual.import_into_drug(src, drug_dir, use_grobid=False, identifier="32343088")
    assert by_id["status"] == "existing" and by_id["stem"] == "Hines_2020"
    monkeypatch.setattr(import_manual, "extract_text", lambda _p: (
        "Journal header\nTolvaptan for Autosomal Dominant Polycystic Kidney Disease\nSmith J"))
    by_title = import_manual.import_into_drug(src, drug_dir, use_grobid=False)
    assert by_title["stem"] == "Hines_2020"
    # a title only in the reference list, far into the text, is not the paper's own
    monkeypatch.setattr(import_manual, "extract_text", lambda _p: "x " * 2000 + (
        "Tolvaptan for autosomal dominant polycystic kidney disease"))
    other = import_manual.import_into_drug(src, drug_dir, use_grobid=False, upload_name="My paper.pdf")
    assert other["status"] == "new" and other["stem"] == "Smith_2024"


# ── /scan page: PDF, link or pasted text on e-INFRA / Ollama Cloud with a chosen model ────

def _scan_client(tmp_path, monkeypatch):
    _drug(tmp_path, monkeypatch)
    config = tmp_path / "scan-resources.yaml"
    config.write_text(yaml.safe_dump({"resources": [
        {"id": "einfracz", "name": "e-INFRA CZ", "provider": "einfracz",
         "endpoint": "https://llm.ai.e-infra.cz/v1/", "model": "qwen3.8-27b",
         "vision_model": "qwen3.8-27b", "capacity": 4, "enabled": True},
        {"id": "test-ollama", "name": "Test Ollama", "provider": "ollama",
         "endpoint": "http://ollama.test:11434", "model": "m", "vision_model": "m"}]}))
    monkeypatch.setenv("EINFRACZ_API_KEY", "test-key-not-real")
    client, launched = _client(tmp_path, monkeypatch)
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(config))
    monkeypatch.setattr(dashboard_app, "_model_catalog",
                        lambda r: ["qwen3.8-27b", "qwen3.8-flash-next"] if r["provider"] == "einfracz" else [])
    return client, launched


def _scan(client, **fields):
    data = {"drug": "alpha", "resource_id": "einfracz", "model": "qwen3.8-flash-next", **fields}
    return client.post("/api/scan", content_type="multipart/form-data", data=data)


def test_scan_link_job_runs_orchestrate_with_the_chosen_model(tmp_path, monkeypatch):
    client, launched = _scan_client(tmp_path, monkeypatch)
    response = _scan(client, source="link", link="https://doi.org/10.1002/cpt.123")
    assert response.status_code == 201, response.json
    spec = launched["spec"]
    assert spec["resource"]["model"] == "qwen3.8-flash-next" and spec["allow_pool"] is False
    command = _command(spec)
    assert command[command.index("--model") + 1] == "qwen3.8-flash-next"
    assert command[-2:] == ["--import-link", "https://doi.org/10.1002/cpt.123"]


def test_scan_text_job_saves_the_text_and_passes_its_kind(tmp_path, monkeypatch):
    client, launched = _scan_client(tmp_path, monkeypatch)
    text = "Population pharmacokinetics of alpha. " * 20
    response = _scan(client, source="text", text=text, text_kind="abstract")
    assert response.status_code == 201, response.json
    spec = launched["spec"]
    assert Path(spec["text_path"]).read_text() == text
    assert _command(spec)[-4:] == ["--import-text", spec["text_path"], "--import-text-kind", "abstract"]


def test_scan_refuses_bad_input(tmp_path, monkeypatch):
    client, launched = _scan_client(tmp_path, monkeypatch)
    assert _scan(client, source="text", text="too short").status_code == 400
    assert _scan(client, source="link", link="file:///etc/passwd").status_code == 400
    assert _scan(client, source="link", link="10.1/x", model="not-offered").status_code == 400
    assert _scan(client, source="link", link="10.1/x", resource_id="test-ollama").status_code == 400
    assert _scan(client, source="shell", link="x").status_code == 400
    assert _scan(client, source="pdf", file=(io.BytesIO(b"<html>"), "x.pdf")).status_code == 400
    assert not launched


def test_scan_page_and_drug_suggestions(tmp_path, monkeypatch):
    client, _ = _scan_client(tmp_path, monkeypatch)
    monkeypatch.setattr(dashboard_app, "_drug_names", lambda: ["alpha", "alphamethyl", "betaalpha"])
    assert client.get("/scan").status_code == 200
    assert client.get("/api/drugs?q=alp").json["drugs"] == ["alpha", "alphamethyl", "betaalpha"]
    rows = client.get("/api/scan/resources").json["resources"]
    ids = {r["id"] for r in rows}
    assert "einfracz" in ids and "test-ollama" not in ids and "test-key" not in repr(rows)


def test_import_text_as_abstract_or_full_text(tmp_path, monkeypatch):
    monkeypatch.setattr(import_manual, "resolve_article", lambda *a, **k: {})
    drug_dir = tmp_path / "drug_alpha"
    (drug_dir / "papers").mkdir(parents=True)
    src = tmp_path / "t.txt"
    src.write_text("A population pharmacokinetic model of alpha in adults.\n" + "CL was 4.2 L/h. " * 30)
    full = import_manual.import_text(src, drug_dir, kind="fulltext", name="My paper")
    assert full["stem"] == "My_paper"
    assert (drug_dir / "papers" / "My_paper_abstract.txt").read_text().startswith("A population")
    abstract = import_manual.import_text(src, drug_dir, kind="abstract", name="Other one")
    meta = yaml.safe_load((drug_dir / "papers" / f"{abstract['stem']}_metadata.yaml").read_text())
    assert meta["abstract"].startswith("A population") and meta["pdf_source"] == "pasted"
    assert not (drug_dir / "papers" / f"{abstract['stem']}_abstract.txt").exists()


def test_parse_identifier():
    assert import_manual.parse_identifier("https://doi.org/10.1002/cpt.123.") == ("10.1002/cpt.123", "")
    assert import_manual.parse_identifier("https://pubmed.ncbi.nlm.nih.gov/32343088/") == ("", "32343088")
    assert import_manual.parse_identifier("example.org/page") == ("", "")


def test_paper_pages_match_record_pages_of_the_stem(tmp_path):
    folder = tmp_path / "drugs" / "drug_tolvaptan"
    folder.mkdir(parents=True)
    for name in ("README", "Tolvaptan_CastroSurez2020_reference", "pgx_Sekine_2020_PKD1_Q100",
                 "Tolvaptan_Kato2023_reference", "Tolvaptan_Sekine2020_PD_urine"):
        (folder / f"{name}.md").write_text("x")
    got = dashboard_app._paper_pages(tmp_path, "tolvaptan", "Sekine_2020")
    assert {p["name"]: p["kind"] for p in got["pages"]} == {
        "pgx_Sekine_2020_PKD1_Q100": "PGx", "Tolvaptan_Sekine2020_PD_urine": "PD"}
    assert got["drug_url"] == "/published/#/drugs/drug_tolvaptan/"
    castro = dashboard_app._paper_pages(tmp_path, "tolvaptan", "Castro-Suárez_2020")
    assert [p["kind"] for p in castro["pages"]] == ["popPK"]
