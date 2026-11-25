"""gpt-oss cannot switch reasoning off: sent think=False with a format= schema, Ollama returns
empty content. The backend must send it the lowest level that still answers ("medium")."""
from pharmacolib.pk.agent import OllamaBackend, _think_off


class _FakeClient:
    def __init__(self):
        self.thinks = []

    def chat(self, *, model, messages, think, options, **extra):
        self.thinks.append(think)
        # model the Ollama behaviour: gpt-oss + think=False + format → empty content
        empty = "gpt-oss" in model and think is False and "format" in extra
        return {"message": {"content": "" if empty else '{"records": []}'},
                "prompt_eval_count": 1, "eval_count": 1}


def test_think_off_levels():
    assert _think_off("gpt-oss:120b") == "medium"
    assert _think_off("qwen3.8:27b-mtp-q8_0") is False
    assert _think_off("") is False


def test_gpt_oss_schema_call_is_not_sent_think_false():
    c = _FakeClient()
    out = OllamaBackend._chat(c, "gpt-oss:120b", [], {}, fmt={"type": "object"})
    assert out == '{"records": []}'
    assert c.thinks == ["medium"]


def test_other_models_keep_think_false():
    c = _FakeClient()
    OllamaBackend._chat(c, "qwen3.8:27b-mtp-q8_0", [], {}, fmt={"type": "object"})
    assert c.thinks == [False]
