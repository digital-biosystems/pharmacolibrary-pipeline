from pathlib import Path

from pharmacolib.docs import data_page


def test_page_links_the_three_zenodo_records_and_no_sqlite_download(tmp_path):
    text = data_page.render(tmp_path)
    for rid in ("24119263", "24125755", "24133749"):
        assert f"](https://zenodo.org/records/{rid})" in text
        assert f"10.5281/zenodo.{rid}" in text
    assert ".sqlite" not in text and "](data/" not in text


def test_no_preview_token_reaches_the_page(tmp_path):
    text = data_page.render(tmp_path)
    assert "token" not in text.lower() and "preview=" not in text
    for _, rid, *_ in data_page.ZENODO_RECORDS:
        assert rid.isdigit()


def test_write_is_idempotent(tmp_path):
    out = data_page.write(tmp_path)
    mtime = out.stat().st_mtime_ns
    assert data_page.write(tmp_path) == out and out.stat().st_mtime_ns == mtime
