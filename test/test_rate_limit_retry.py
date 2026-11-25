"""pk.agent._rate_limit_retry waits out HTTP 429 and a transient 502/503, and raises the rest."""
import pytest

from pharmacolib.pk import agent


class _HTTPError(Exception):
    def __init__(self, status_code):
        super().__init__(f"HTTP {status_code}")
        self.status_code = status_code


@pytest.mark.parametrize("code", [429, 502, 503])
def test_transient_status_is_retried(monkeypatch, code):
    monkeypatch.setattr("time.sleep", lambda s: None)
    calls = []

    def call():
        calls.append(1)
        if len(calls) < 3:
            raise _HTTPError(code)
        return "ok"
    assert agent._rate_limit_retry(call, "t") == "ok" and len(calls) == 3


@pytest.mark.parametrize("code", [400, 401, 404, 500])
def test_other_status_is_raised(monkeypatch, code):
    monkeypatch.setattr("time.sleep", lambda s: None)

    def call():
        raise _HTTPError(code)
    with pytest.raises(_HTTPError):
        agent._rate_limit_retry(call, "t")
