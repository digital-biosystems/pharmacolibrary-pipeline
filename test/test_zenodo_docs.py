"""zenodo_pack writes real README/NOTICE/CITATION/.zenodo.json for every variant (no TODO)."""
import json
from types import SimpleNamespace

import yaml

from pharmacolib.export import zenodo_pack as Z

ROWS = [{"path": "drugs/drug_x/papers/A_2020.pdf", "archive": "corpus-demo-drugs-001.tar",
         "bytes": "1000", "kind": "pdf", "drug": "drug_x", "paper_key": "doi:10.1/a",
         "file_license": "cc-by", "link_to": ""},
        {"path": "drugs/drug_y/papers/A_2020.pdf", "archive": "corpus-demo-drugs-001.tar",
         "bytes": "1000", "kind": "pdf", "drug": "drug_y", "paper_key": "doi:10.1/a",
         "file_license": "cc-by", "link_to": "drugs/drug_x/papers/A_2020.pdf"}]
INFO = {"created": "2026-11-16T20:00:00+00:00", "git_commit": "abc", "git_dirty": False}


def _args(**kw):
    a = dict(dataset="corpus", demo=False, nc_only=False, source="ddd,dku", allow_nc=False,
             kinds=None)
    a.update(kw)
    return SimpleNamespace(**a)


def test_every_variant_writes_complete_metadata(tmp_path):
    for args, v in ((_args(demo=True), "corpus-demo"), (_args(), "corpus"),
                    (_args(nc_only=True), "corpus-nc"), (_args(dataset="research"), "research")):
        out = tmp_path / v
        out.mkdir()
        assert Z.variant(args) == v
        Z.write_docs(out, args, INFO, ROWS, {}, ["drugs/drug_x", "drugs/drug_y"])
        for f in ("README.md", "NOTICE.md", "CITATION.cff", ".zenodo.json", "RELEASE.json"):
            assert "TODO" not in (out / f).read_text(), (v, f)
        meta = json.loads((out / ".zenodo.json").read_text())
        assert meta["creators"][0]["affiliation"] == "VITO; Charles University"
        assert len(meta["creators"]) == 4
        assert meta["license"] == {"corpus": "cc-by-4.0", "corpus-demo": "cc-by-4.0",
                                   "corpus-nc": "cc-by-nc-4.0", "research": "cc-by-4.0"}[v]
        assert yaml.safe_load((out / "CITATION.cff").read_text())["authors"][0]["family-names"] == "Kulhanek"
    demo = json.loads((tmp_path / "corpus-demo" / ".zenodo.json").read_text())
    assert "1 papers" not in demo["description"] and "1 paper" in demo["description"]  # hard link counted once
    assert any(r["relation"] == "isPartOf" for r in demo["related_identifiers"])
    assert "DrugBank" in (tmp_path / "research" / "NOTICE.md").read_text()
