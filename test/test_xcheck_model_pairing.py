"""The cross-check's second reader must come from a DIFFERENT model family than the primary
(scholarv2.secondary_for), and a benchmark run must not cross-check at all."""
import os
import sys

import pytest

from pharmacolib.pk import scholarv2 as v2


@pytest.fixture(autouse=True)
def _clean_env(monkeypatch):
    monkeypatch.delenv("PK_SCHOLAR_XCHECK_MODEL", raising=False)


@pytest.mark.parametrize("primary,expected", [
    ("qwen3.8:27b-mtp-q8_0", v2.XCHECK_GPT_MODEL),
    ("qwen3.8:27b-mtp-q4_K_M", v2.XCHECK_GPT_MODEL),
    ("gemma4:e4b-it-q4_K_M", v2.XCHECK_GPT_MODEL),
    ("gpt-5.6-luna", v2.XCHECK_GPT_MODEL),        # an OpenAI model is not gpt-oss
    (None, v2.XCHECK_GPT_MODEL),
    ("gpt-oss:120b", v2.XCHECK_QWEN_MODEL),
    ("gpt-oss:20b", v2.XCHECK_QWEN_MODEL),
    ("GPT-OSS:120B", v2.XCHECK_QWEN_MODEL),
])
def test_secondary_is_the_other_family(primary, expected):
    assert v2.secondary_for(primary, backend="ollama") == expected


def test_env_override_wins(monkeypatch):
    monkeypatch.setenv("PK_SCHOLAR_XCHECK_MODEL", "mistral:7b")
    assert v2.secondary_for("qwen3.8:27b-mtp-q8_0") == "mistral:7b"
    assert v2.secondary_for("gpt-oss:120b") == "mistral:7b"


def test_pd_and_pgx_share_the_pairing():
    from pharmacolib.pk import scholarpd, scholarpgx
    assert scholarpd.v2.secondary_for("gpt-oss:120b", backend="ollama") == v2.XCHECK_QWEN_MODEL
    assert scholarpgx.v2.secondary_for("qwen3.8:27b-mtp-q8_0", backend="ollama") == v2.XCHECK_GPT_MODEL


def test_benchmark_forces_the_check_off(monkeypatch):
    """--benchmark sets PK_SCHOLAR_XCHECK=0 before any drug runs (a benchmark measures one
    model; scholarv2 skipped it for the overlay already, scholarpd/scholarpgx did not).
    main() is stopped right after the environment is applied — nothing is extracted."""
    import pharmacolib.pk.scholar_agent_set as m

    monkeypatch.delenv("PK_SCHOLAR_XCHECK", raising=False)

    class _Stop(Exception):
        pass

    def _boom(*a, **k):
        raise _Stop

    monkeypatch.setattr(m, "scholar_agent_set", _boom)
    monkeypatch.setattr(sys, "argv", ["scholar_agent_set", "--source", "ddd", "--benchmark"])
    with pytest.raises((_Stop, SystemExit)):
        m.main()
    assert os.environ.get("PK_SCHOLAR_XCHECK") == "0"


def test_no_benchmark_leaves_the_check_on(monkeypatch):
    import pharmacolib.pk.scholar_agent_set as m

    monkeypatch.delenv("PK_SCHOLAR_XCHECK", raising=False)

    class _Stop(Exception):
        pass

    monkeypatch.setattr(m, "scholar_agent_set", lambda *a, **k: (_ for _ in ()).throw(_Stop()))
    monkeypatch.setattr(sys, "argv", ["scholar_agent_set", "--source", "ddd", "--drug", "tolvaptan"])
    with pytest.raises((_Stop, SystemExit)):
        m.main()
    assert os.environ.get("PK_SCHOLAR_XCHECK") is None      # default: the check runs


def test_einfracz_pairs_its_own_model_ids():
    # the e-INFRA default: the second reader stays on e-INFRA, never an Ollama tag
    assert v2.secondary_for("qwen3.8-27b", backend="einfracz") == "gpt-oss-120b"
    assert v2.secondary_for(None, backend="einfracz") == "gpt-oss-120b"
    assert v2.secondary_for("gpt-oss-120b", backend="einfracz") == "qwen3.8-27b"
    assert v2._xcheck_backend("einfracz", "gpt-oss-120b") == "einfracz"
