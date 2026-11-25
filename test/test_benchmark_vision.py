"""A benchmark reads its page images with the model under test: the vision backend follows the
text backend, a text-only model falls back to the vision default, and the overlay never inherits
the production model's cached table re-reads."""
from pharmacolib.pk import agent
from pharmacolib.pk import scholar_agent as sa


def test_openai_benchmark_reads_tables_with_its_own_model():
    vb = agent.vision_backend_for("openai")
    assert agent.resolve_vision(backend="openai", model="gpt-6-luna", ollama_url=None,
                                vision_backend=vb) == ("openai", "gpt-6-luna", None)
    assert agent.vision_backend_for("anthropic") == "claude"
    assert agent.resolve_vision(backend="anthropic", model="claude-x", ollama_url=None,
                                vision_backend="claude")[1] == "claude-x"


def test_a_text_only_model_keeps_the_vision_default(monkeypatch):
    monkeypatch.setattr(agent, "ollama_has_vision", lambda m, u: m != "gpt-oss:120b")
    _, vm, vu = agent.resolve_vision(backend="ollama", model="gpt-oss:120b",
                                     ollama_url="http://h:1", vision_backend="ollama")
    assert vm == agent.DEFAULT_VISION_MODELS["ollama"] and vu == "http://h:1"
    assert agent.resolve_vision(backend="ollama", model="muse-glimmer:30b",
                                ollama_url="http://h:1", vision_backend="ollama")[1] == \
        "muse-glimmer:30b"


def test_unknown_capability_keeps_the_model(monkeypatch):
    monkeypatch.setattr(agent, "ollama_has_vision", lambda m, u: None)
    assert agent.resolve_vision(backend="ollama", model="glm-5.3-flash",
                                ollama_url="https://ollama.com",
                                vision_backend="ollama")[1] == "glm-5.3-flash"


def test_overlay_skips_canonical_vision_rereads(tmp_path):
    src, dst = tmp_path / "canon", tmp_path / "overlay"
    src.mkdir()
    dst.mkdir()
    (src / "A_2020.tei.xml").write_text("tei")
    (src / "A_2020_table_1.json").write_text("grobid")
    (src / "A_2020_table_p5_1.json").write_text("qwen")
    (src / "A_2020_table_p5_1.md").write_text("qwen")
    (dst / "A_2020_table_p5_1.md").write_text("qwen")           # an old copy of canonical
    (dst / "A_2020_table_p7_1.json").write_text("this tag's own")
    sa._copy_overlay_evidence(src, dst)
    assert sorted(p.name for p in dst.iterdir()) == [
        "A_2020.tei.xml", "A_2020_table_1.json", "A_2020_table_p7_1.json"]
