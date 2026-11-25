"""literature.download.epmc_prefetch: Europe PMC core records for a drug in batch requests."""
from pharmacolib.literature import download as dl


class _Resp:
    ok = True
    status_code = 200

    def __init__(self, data):
        self._d = data

    def json(self):
        return self._d


def test_one_batch_answers_every_paper_and_no_per_paper_call_follows(monkeypatch):
    dl._epmc_cache.clear()
    posts = []

    def fake_post(url, data=None, **kw):
        posts.append(data["query"])
        return _Resp({"hitCount": 1, "resultList": {"result": [
            {"pmid": "111", "pmcid": "PMC9", "isOpenAccess": "Y"}]}})

    monkeypatch.setattr(dl.requests, "post", fake_post)
    monkeypatch.setattr(dl, "_wait", lambda *a, **k: None)
    monkeypatch.setattr(dl, "_get", lambda *a, **k: (_ for _ in ()).throw(AssertionError("per-paper call")))
    n = dl.epmc_prefetch([{"pmid": "111"}, {"pmid": "222"}, {"pmid": "111"}])
    assert n == 2 and len(posts) == 1 and "EXT_ID:(111 OR 222)" in posts[0]
    assert dl._europepmc_core("111", "")["pmcid"] == "PMC9"
    assert dl._europepmc_core("222", "") is None          # asked, absent: no per-paper call


def test_a_failed_batch_leaves_the_per_paper_path(monkeypatch):
    dl._epmc_cache.clear()

    class Bad:
        ok, status_code = False, 503

    monkeypatch.setattr(dl.requests, "post", lambda *a, **k: Bad())
    monkeypatch.setattr(dl, "_wait", lambda *a, **k: None)
    monkeypatch.setattr(dl, "_retry_delay", lambda r, a: 0)
    monkeypatch.setattr(dl, "_get", lambda *a, **k: _Resp({"resultList": {"result": [{"pmid": "333", "pmcid": "PMC3"}]}}))
    assert dl.epmc_prefetch([{"pmid": "333"}]) == 0
    assert dl._europepmc_core("333", "")["pmcid"] == "PMC3"


def test_pacing_is_per_host(monkeypatch):
    clock = [100.0]
    slept = []
    monkeypatch.setattr(dl.time, "monotonic", lambda: clock[0])
    monkeypatch.setattr(dl.time, "sleep", lambda s: (slept.append(s), clock.__setitem__(0, clock[0] + s)))
    dl._last_host.clear()
    dl._wait("web", "a.org")
    dl._wait("web", "b.org")                 # another host: no wait
    dl._wait("web", "a.org")                 # same host again: waits its second
    assert slept == [1.0]


def test_bulk_zip_gives_the_article_pdf(monkeypatch):
    import io
    import zipfile
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr("PMC7123456/supp.pdf", b"%PDF-1.4 small")
        z.writestr("PMC7123456/article.pdf", b"%PDF-1.4 " + b"x" * 1000)
    urls = []

    class R:
        ok, content = True, buf.getvalue()

    monkeypatch.setattr(dl, "_get", lambda url, **k: (urls.append(url), R())[1])
    data, url = dl._pmc_bulk_zip_pdf("PMC7123456")
    assert urls[0].endswith("/PMCxxxx713/PMC7123456.zip") and data.startswith(b"%PDF") and len(data) > 1000
