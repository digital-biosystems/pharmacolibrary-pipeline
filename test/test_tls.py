"""Outgoing HTTPS is verified. One switch, PK_AGENT_INSECURE_SSL, turns that off on purpose."""
import requests

from pharmacolib import tls
from pharmacolib.literature import download as dl


def test_verification_is_the_default(monkeypatch):
    for var in ("PK_AGENT_INSECURE_SSL", "PK_INSECURE_SSL"):
        monkeypatch.delenv(var, raising=False)
    assert tls.insecure() is False and tls.verify() is True


def test_the_switch_turns_it_off(monkeypatch):
    monkeypatch.setenv("PK_AGENT_INSECURE_SSL", "1")
    assert tls.insecure() is True and tls.verify() is False
    monkeypatch.setenv("PK_AGENT_INSECURE_SSL", "0")
    assert tls.verify() is True


def test_the_downloader_passes_the_setting_to_requests(monkeypatch):
    seen = {}

    def fake_get(url, **kw):
        seen.update(kw)
        raise requests.ConnectionError("stop here")

    monkeypatch.delenv("PK_AGENT_INSECURE_SSL", raising=False)
    monkeypatch.setattr(requests, "get", fake_get)
    monkeypatch.setattr(requests.Session, "get", lambda self, url, **kw: fake_get(url, **kw), raising=False)
    try:
        dl._get("https://example.invalid/x", bucket="web")
    except Exception:
        pass
    assert seen.get("verify") is True      # reached requests, and verifying
