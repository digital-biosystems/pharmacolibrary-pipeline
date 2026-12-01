"""The site's /issues address (docs.issues): the pages carry the tracker's URL and the
new-issue template, the record pages link /issues only, and build_set writes both pages."""
from pathlib import Path
from urllib.parse import unquote

from pharmacolib.docs import build as b
from pharmacolib.docs import build_set as BS
from pharmacolib.docs import issues as I


def test_report_href_keeps_title_and_body_through_the_route():
    h = I.report_href("[a b] x&y=1+2", "Page: https://e.org/#/drugs/x\nWhat is wrong:")
    assert h.startswith("#/issues?title=") and "&body=" in h
    q = dict(kv.split("=", 1) for kv in h.split("?", 1)[1].split("&"))
    assert unquote(q["title"]) == "[a b] x&y=1+2"              # & = + survive, encoded
    assert unquote(q["body"]) == "Page: https://e.org/#/drugs/x\nWhat is wrong:"


def test_pages_carry_the_target_and_the_template():
    md, page = I.issues_md(), I.issues_html()
    assert 'class="pk-redirect"' in md and f'href="{I.ISSUES_URL}"' in md
    assert 'data-new="' + I.ISSUES_NEW.replace("&", "&amp;") + '"' in md
    assert f"url={I.ISSUES_URL}" in page and '"{title}"' not in page
    assert I.ISSUES_NEW in page.replace("\\u0026", "&") and "location.search" in page
    assert I.ISSUES_NEW == I.ISSUES_URL + "/new?title={title}&body={body}"


def test_record_report_links_go_through_issues():
    link = b._report_link("metformin", {"id": "pd_X", "stem": "X_2020"})
    assert link.startswith('<a href="#/issues?title=%5Bmetformin%5D%20pd_X&amp;body=')
    assert link.endswith('">Report a problem with this record</a>') and "github.com" not in link


def test_build_set_writes_both_pages(tmp_path):
    written, skipped = [], []
    BS._write_issues(tmp_path, force=False, written=written, skipped=skipped)
    assert (tmp_path / "issues.md").is_file() and (tmp_path / "issues" / "index.html").is_file()
    BS._write_issues(tmp_path, force=False, written=written, skipped=skipped)
    assert len(written) == 2 and len(skipped) == 2              # unchanged bytes: not rewritten
    assert Path(skipped[0]).name in ("issues.md", "index.html")
