"""A lost network is waited out by the OpenAI-compatible backend instead of raised."""
import pytest

from pharmacolib.pk import agent


class APIConnectionError(Exception):
    pass


def _flaky(n):
    state = {"n": 0}

    def call():
        state["n"] += 1
        if state["n"] <= n:
            raise APIConnectionError("Connection error.")
        return "ok"
    return call, state


@pytest.fixture(autouse=True)
def _fast(monkeypatch):
    monkeypatch.setenv(agent.WAIT_SECONDS_ENV, "1")
    monkeypatch.setattr("time.sleep", lambda s: None)


def test_waits_until_the_endpoint_is_back(monkeypatch, capsys):
    monkeypatch.setattr(agent, "_endpoint_up", lambda u: False)
    call, st = _flaky(5)
    assert agent._connection_retry(call, "t", "https://x/v1") == "ok"
    out = capsys.readouterr().out
    assert st["n"] == 6 and "NETWORK DOWN" in out and "BACK" in out


def test_endpoint_up_but_call_failing_is_raised_after_three_retries(monkeypatch):
    monkeypatch.setattr(agent, "_endpoint_up", lambda u: True)
    call, st = _flaky(99)
    with pytest.raises(APIConnectionError):
        agent._connection_retry(call, "t", "https://x/v1")
    assert st["n"] == 4


def test_other_errors_pass_through(monkeypatch):
    def boom():
        raise ValueError("x")
    with pytest.raises(ValueError):
        agent._connection_retry(boom, "t", None)


def test_gives_up_after_the_limit(monkeypatch):
    monkeypatch.setenv("PK_CONNECTION_WAIT_MAX", "0.0001")
    monkeypatch.setattr(agent, "_endpoint_up", lambda u: False)
    monkeypatch.setattr("time.monotonic", iter(range(0, 1000, 5)).__next__)
    call, _ = _flaky(99)
    with pytest.raises(APIConnectionError):
        agent._connection_retry(call, "t", None)


def test_disabled_by_env(monkeypatch):
    monkeypatch.setenv("PK_CONNECTION_WAIT", "0")
    call, st = _flaky(1)
    with pytest.raises(APIConnectionError):
        agent._connection_retry(call, "t", None)
    assert st["n"] == 1


def test_the_vision_call_waits_out_a_lost_network(monkeypatch, tmp_path):
    # Gregoire_2008 (2026-11-03): requests' 'Network is unreachable' ended the table re-read
    import requests
    from pharmacolib.extract import tables
    monkeypatch.setattr(agent, "_endpoint_up", lambda u: False)
    monkeypatch.setattr(agent, "openai_provider", lambda p: ("https://x/v1/", "k"))
    monkeypatch.setattr(tables, "image_to_base64", lambda p: ("AAAA", "image/png"))
    state = {"n": 0}

    class R:
        ok, status_code, text = True, 200, ""

        def json(self):
            return {"choices": [{"message": {"content": '{"tables": []}'}}], "usage": {}}

    def post(*a, **k):
        state["n"] += 1
        if state["n"] <= 2:
            raise requests.exceptions.ConnectionError("[Errno 101] Network is unreachable")
        return R()
    monkeypatch.setattr(tables.requests, "post", post)
    assert tables.call_openai(str(tmp_path / "p.png"), "m", provider="einfracz") == '{"tables": []}'
    assert state["n"] == 3
