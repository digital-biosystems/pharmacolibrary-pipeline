"""DrugBank fields: zenodo_pack ships them empty, drugbank_restore fills them back."""
import yaml
from xml.etree import ElementTree as ET

from pharmacolib import build_kb as bk
from pharmacolib.export import drugbank_restore as dbr
from pharmacolib.export import zenodo_pack as zp

XML = """<?xml version="1.0" encoding="UTF-8"?>
<drugbank xmlns="http://www.drugbank.ca">
 <drug type="small molecule">
  <drugbank-id primary="true">DB00001</drugbank-id><name>Examplomab</name>
  <groups><group>approved</group><group>investigational</group></groups>
  <classification><kingdom>Organic compounds</kingdom><class>Benzenes</class>
   <direct-parent>Toluenes</direct-parent></classification>
  <categories><category><category>Analgesics</category></category>
   <category><category>analgesics</category></category></categories>
  <products><product><name>Samsca</name></product><product><name>Brandol</name></product>
   <product><name>brandol</name></product></products>
  <pathways><pathway><drugs><drug><drugbank-id>DB00002</drugbank-id><name>X</name></drug>
  </drugs></pathway></pathways>
 </drug>
 <drug type="biotech"><drugbank-id primary="true">DB00003</drugbank-id><name>Other</name></drug>
</drugbank>
"""


def _xml(tmp_path):
    p = tmp_path / "full database.xml"
    p.write_text(XML, encoding="utf-8")
    return p


def test_parse_matches_build_kb(tmp_path):
    got = {d["drugbank_id"]: d for d, _ in dbr.iter_drugs(_xml(tmp_path), {"DB00001", "DB00003"})}
    assert set(got) == {"DB00001", "DB00003"}           # the nested pathway <drug> is not a drug
    root = ET.parse(_xml(tmp_path)).getroot()
    ref = bk._parse_db_drug(root.find(bk.TAG_DRUG))
    d = got["DB00001"]
    assert d["brands"] == ref["_brands"] == ["Samsca", "Brandol"]
    assert d["categories"] == ref["categories"] == ["Analgesics"]
    assert d["classification"] == ref["classification"]
    assert d["molecule_type"] == ref["molecule_type"] == "small molecule"
    assert d["drugbank_groups"] == [g.lower() for g in ref["groups"]]


def _drug(tmp_path, manifest):
    d = tmp_path / "kb" / "drugs" / "drug_examplomab"
    (d / "sources").mkdir(parents=True)
    (d / "sources" / "ema_medicines.yaml").write_text(
        yaml.safe_dump([{"name_of_medicine": "Samsca"}]), encoding="utf-8")
    (d / "manifest.yaml").write_text(dbr.dump(manifest), encoding="utf-8")
    return d


FULL = {"generic_name": "examplomab", "drugbank_id": "DB00001", "drugbank_name": "Examplomab",
        "molecule_type": "small molecule", "synonyms": ["Examplo"],
        "brands": ["Samsca", "Brandol"],
        "classification": {"kingdom": "Organic compounds", "class": "Benzenes",
                           "direct_parent": "Toluenes"},
        "categories": ["Analgesics"], "smiles": "CC", "eu_status": "x",
        "drugbank_groups": ["approved", "investigational"]}


def test_strip_then_restore_round_trip(tmp_path, monkeypatch):
    d = _drug(tmp_path, FULL)
    monkeypatch.setattr(zp, "kb_rel", lambda p: "drugs/" + p.name)
    shipped = zp.clean_manifest(dict(FULL), d)
    assert list(shipped) == list(FULL)                   # keys and their order kept
    assert shipped["brands"] == ["Samsca"]               # the EMA name stays
    assert shipped["categories"] == [] and shipped["classification"] == {}
    assert shipped["molecule_type"] is None and shipped["drugbank_groups"] == []
    assert shipped["synonyms"] == ["Examplo"] and shipped["smiles"] == "CC"
    (d / "manifest.yaml").write_text(dbr.dump(shipped), encoding="utf-8")
    assert dbr.main(["--xml", str(_xml(tmp_path)), "--kb", str(tmp_path / "kb")]) == 0
    assert yaml.safe_load((d / "manifest.yaml").read_text(encoding="utf-8")) == FULL


def test_toxins_pass_unchanged(tmp_path, monkeypatch):
    monkeypatch.setattr(zp, "kb_rel", lambda p: "toxins/" + p.name)
    m = {"common_name": "x", "categories": ["Pesticide"]}
    assert zp.clean_manifest(dict(m), tmp_path) == m
