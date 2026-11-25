"""download: PMC PDFs come from the PMC OA bucket; a Cloudflare challenge parks the host that
answered for the run; a redirect's 403 is charged to the publisher, not doi.org."""
import types

from pharmacolib.literature import download as D


class R:
    def __init__(self, status=200, url="", text="", headers=None, body=b""):
        self.status_code, self.url, self.text = status, url, text
        self.headers = headers or {}
        self.ok = status < 400
        self._body = body

    def iter_content(self, n):
        yield self._body

    def close(self):
        pass


def test_pmc_link_is_served_from_the_oa_bucket(monkeypatch):
    seen = []

    def fake_get(url, bucket="web", **kw):
        seen.append(url)
        if url == D.PMC_OA_BUCKET + "/":
            return R(text="<Key>PMC123.1/PMC123.1.pdf</Key><Key>PMC123.2/PMC123.2.pdf</Key>")
        return R(url=url, body=b"%PDF-1.7 x" * 10)
    monkeypatch.setattr(D, "_get", fake_get)
    monkeypatch.setattr(D, "_pdf_page_count", lambda b: 3, raising=False)
    assert D._pdf_from_url("https://www.ncbi.nlm.nih.gov/pmc/articles/PMC123/")
    assert seen[-1] == f"{D.PMC_OA_BUCKET}/PMC123.2/PMC123.2.pdf"      # newest version


def test_cloudflare_parks_the_answering_host_not_doi_org(monkeypatch, tmp_path):
    D._host_open_until.clear()
    D._host_failures.clear()
    monkeypatch.setattr(D, "_cf_file", lambda: tmp_path / "cloudflare_hosts.yaml")
    monkeypatch.setattr(D, "_cf_hosts", None)
    resp = R(403, url="https://www.cell.com/x", headers={"cf-mitigated": "challenge"})
    monkeypatch.setattr(D.requests, "get", lambda url, **kw: resp)
    monkeypatch.setattr(D, "_wait", lambda *a, **k: None)
    D._get("https://doi.org/10.1016/j.cell.x")
    assert D._host_open_until.get("www.cell.com") == float("inf")
    assert "doi.org" not in D._host_open_until
    assert D._get("https://www.cell.com/y") is None                  # skipped, no request


def test_a_gated_host_is_remembered_across_runs_and_rechecked_later(monkeypatch, tmp_path):
    import yaml
    from datetime import datetime, timedelta, timezone
    cf = tmp_path / "cloudflare_hosts.yaml"
    monkeypatch.setattr(D, "_cf_file", lambda: cf)
    monkeypatch.setattr(D, "_cf_hosts", None)
    D._host_open_until.clear()
    monkeypatch.setattr(D, "_wait", lambda *a, **k: None)
    resp = R(403, url="https://doaj.org/a", headers={"cf-mitigated": "challenge"})
    monkeypatch.setattr(D.requests, "get", lambda url, **kw: resp)
    D._get("https://doaj.org/a")
    assert "doaj.org" in yaml.safe_load(cf.read_text())
    # a NEW run (fresh process state): no request is made to the gated host
    monkeypatch.setattr(D, "_cf_hosts", None)
    D._host_open_until.clear()
    monkeypatch.setattr(D.requests, "get", lambda url, **kw: (_ for _ in ()).throw(AssertionError))
    before = D._gated_hits
    assert D._get("https://doaj.org/b") is None and D._gated_hits == before + 1
    # after the re-check window the host is probed again
    old = (datetime.now(timezone.utc) - timedelta(days=40)).isoformat()
    cf.write_text(yaml.safe_dump({"doaj.org": {"last_seen": old, "hits": 1}}))
    monkeypatch.setattr(D, "_cf_hosts", None)
    assert not D._cf_gated("doaj.org")


def test_s2_prefers_the_pmc_open_access_copy():
    rec = {"externalIds": {"PubMedCentral": "6629781"},
           "openAccessPdf": {"url": "https://doi.org/10.3389/fped.2019.00281"}}
    assert D._s2_candidates(rec) == ["https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6629781/",
                                     "https://doi.org/10.3389/fped.2019.00281"]
    assert D._s2_candidates({"openAccessPdf": None}) == []
