"""The NCBI API key travels in the query string, and requests copies the whole URL into the text
of its exceptions. Warnings, findings examples and notebook output then carried the key (it was
found 38 times in the history of this repository). The E-utilities call scrubs it at the source."""
import pytest
import requests

from pharmacolib import publication_safety
from pharmacolib.literature import fetch_pubmed as fp

KEY = "ab12cd34" * 4 + "ab12"      # 36 hex characters, the shape of an NCBI key


def _http_error_response(status=500):
    r = requests.Response()
    r.status_code = status
    r.url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=1&api_key={KEY}"
    return r


def test_redact_url_secret_keeps_the_rest_of_the_url():
    text = f"500 Server Error for url: https://eutils.ncbi.nlm.nih.gov/x.fcgi?db=pubmed&api_key={KEY}&retmode=xml"
    out = publication_safety.redact_url_secret(text)
    assert KEY not in out
    assert "eutils.ncbi.nlm.nih.gov/x.fcgi?db=pubmed&api_key=<redacted>&retmode=xml" in out


def test_http_error_message_carries_no_key(monkeypatch):
    monkeypatch.setattr(fp, "_ncbi_key", KEY)
    monkeypatch.setattr(fp, "_interval", 0)
    monkeypatch.setattr(fp, "_RETRY_PAUSE", 0)
    monkeypatch.setattr(requests, "get", lambda *a, **k: _http_error_response(500))
    with pytest.raises(requests.HTTPError) as err:
        fp._get(fp.ESEARCH_URL, {"db": "pubmed"})
    assert KEY not in str(err.value)
    assert err.value.response.status_code == 500          # handlers that read the status still work
    assert err.value.__suppress_context__


def test_connection_error_message_carries_no_key(monkeypatch):
    monkeypatch.setattr(fp, "_ncbi_key", KEY)
    monkeypatch.setattr(fp, "_interval", 0)
    monkeypatch.setattr(fp, "_RETRY_PAUSE", 0)

    def boom(*a, **k):
        raise requests.ConnectionError(f"Max retries exceeded with url: /efetch.fcgi?id=1&api_key={KEY} (Caused by X)")
    monkeypatch.setattr(requests, "get", boom)
    with pytest.raises(requests.ConnectionError) as err:
        fp._get(fp.ESEARCH_URL, {"db": "pubmed"})
    assert KEY not in str(err.value)
