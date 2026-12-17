"""RxClass: the curated inhibitor and inducer classes of the ADME actors."""
from __future__ import annotations

import json

import pytest

from pharmacolib.inputs import rxclass as R

CLASSES = {"rxclassMinConceptList": {"rxclassMinConcept": [
    {"classId": "N0000185504", "className": "Cytochrome P450 2C9 Inhibitors"},
    {"classId": "N0000185506", "className": "Cytochrome P450 3A4 Inducers"},
    {"classId": "N0000190114", "className": "Cytochrome P450 3A Inhibitors"},
    {"classId": "N0000182136", "className": "Cytochrome P450 Inhibitors"},      # family: skipped
    {"classId": "N0000187058", "className": "Sodium-Glucose Transporter 2 Inhibitors"},  # target
    {"classId": "N0000192340", "className": "Urate Transporter 1 Inhibitors"},  # no site
    {"classId": "N0000000003", "className": "Pharmacokinetics"},                # not a role
]}}


class FakeSession:
    """Answers allClasses.json once and classMembers.json per (class, source)."""

    def __init__(self, members):
        self.members = members
        self.asked = []

    def get(self, url, params=None, timeout=None):
        params = params or {}
        self.asked.append((url.rsplit("/", 1)[-1], params.get("classId"),
                           params.get("relaSource")))
        body = CLASSES if url.endswith("allClasses.json") else {
            "drugMemberGroup": {"drugMember": [
                {"minConcept": {"name": n, "rxcui": str(i)}}
                for i, n in enumerate(self.members.get(
                    (params.get("classId"), params.get("relaSource")), []))]}}

        class R_:
            status_code = 200

            def raise_for_status(self):
                pass

            def json(self):
                return body
        return R_()


def test_only_the_classes_that_name_a_gene_a_site_carries_are_read():
    got = R.role_classes(FakeSession({}), delay=0)
    assert [(c["class_name"], c["genes"], c["role"]) for c in got] == [
        ("Cytochrome P450 2C9 Inhibitors", ["CYP2C9"], "inhibitor"),
        ("Cytochrome P450 3A4 Inducers", ["CYP3A4"], "inducer"),
        ("Cytochrome P450 3A Inhibitors", ["CYP3A4", "CYP3A5"], "inhibitor"),
    ]


def test_every_gene_a_class_names_has_a_site_in_the_hand_table():
    from pharmacolib import adme_sites
    sites = set(adme_sites.ACTOR_SITES)
    for stem, genes in R.GENE_OF.items():
        for g in genes:
            assert g in sites, f"{stem} -> {g} reaches no tissue"


def test_members_come_from_both_drug_sources_and_are_not_repeated():
    s = FakeSession({("N0000185504", "FDASPL"): ["warfarin", "Fluconazole"],
                     ("N0000185504", "MEDRT"): ["fluconazole", "amiodarone"]})
    got = R.fetch_members(s, "N0000185504", delay=0)
    assert [(m["name"], m["rela_source"]) for m in got] == [
        ("warfarin", "FDASPL"), ("Fluconazole", "FDASPL"),
        ("fluconazole", "MEDRT"), ("amiodarone", "MEDRT")]
    assert [a[2] for a in s.asked] == ["FDASPL", "MEDRT"]


def test_a_salt_and_its_base_become_one_pair():
    payload = {"rows": [
        {"class_id": "c", "class_name": "Cytochrome P450 2C9 Inhibitors", "genes": ["CYP2C9"],
         "role": "inhibitor", "name": "oritavancin", "rela_source": "FDASPL"},
        {"class_id": "c", "class_name": "Cytochrome P450 2C9 Inhibitors", "genes": ["CYP2C9"],
         "role": "inhibitor", "name": "oritavancin diphosphate", "rela_source": "MEDRT"},
    ]}
    names = {"oritavancin": "oritavancin", "oritavancin diphosphate": "oritavancin"}
    pairs = R.by_pair(payload, names)
    assert list(pairs) == [("oritavancin", "CYP2C9", "inhibitor")]
    assert pairs[("oritavancin", "CYP2C9", "inhibitor")] == {
        "classes": ["Cytochrome P450 2C9 Inhibitors"], "sources": ["FDASPL", "MEDRT"]}


def test_a_drug_the_kb_does_not_carry_is_not_a_row():
    payload = {"rows": [{"class_id": "c", "class_name": "Cytochrome P450 2C9 Inhibitors",
                         "genes": ["CYP2C9"], "role": "inhibitor", "name": "not a drug",
                         "rela_source": "FDASPL"}]}
    assert R.by_pair(payload, {"warfarin": "warfarin"}) == {}


def test_a_member_that_is_wrong_upstream_is_refused():
    """MED-RT files abciximab, an antibody fragment against platelet glycoprotein IIb/IIIa,
    under P-Glycoprotein Inhibitors."""
    payload = {"rows": [{"class_id": "N0000185503", "class_name": "P-Glycoprotein Inhibitors",
                         "genes": ["ABCB1"], "role": "inhibitor", "name": "abciximab",
                         "rela_source": "MEDRT"},
                        {"class_id": "N0000185503", "class_name": "P-Glycoprotein Inhibitors",
                         "genes": ["ABCB1"], "role": "inhibitor", "name": "verapamil",
                         "rela_source": "FDASPL"}]}
    names = {"abciximab": "abciximab", "verapamil": "verapamil"}
    assert list(R.by_pair(payload, names)) == [("verapamil", "ABCB1", "inhibitor")]


def test_no_snapshot_means_no_pairs(tmp_path):
    assert R.latest(tmp_path) == {}
    assert R.by_pair({}, {"warfarin": "warfarin"}) == {}


def test_the_snapshot_carries_the_licence_and_the_notice_nlm_asks_for(tmp_path, monkeypatch):
    s = FakeSession({("N0000185504", "FDASPL"): ["warfarin"]})
    import requests
    monkeypatch.setattr(requests, "Session", lambda: s)   # download() imports it inside
    out = R.download(tmp_path, delay=0)
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["licence"].startswith("public domain")
    assert "NLM is not responsible for the product" in payload["notice"]
    assert payload["rows"][0]["name"] == "warfarin"
    assert R.latest(tmp_path)["rows"] == payload["rows"]


def test_the_rows_open_actors_builds_carry_the_class_as_their_source():
    from pharmacolib import open_actors
    payload = {"rows": [{"class_id": "c", "class_name": "Cytochrome P450 3A4 Inducers",
                         "genes": ["CYP3A4"], "role": "inducer", "name": "rifampin",
                         "rela_source": "FDASPL"}]}
    rows = open_actors._rxclass_rows(payload, {"rifampin": "rifampin"})
    assert rows == [("rifampin", "CYP3A4", None, "enzyme", "inducer", "rxclass",
                     "RxClass: Cytochrome P450 3A4 Inducers (FDASPL)", R.URL)]


def test_the_pairing_rule_accepts_an_rxclass_row():
    from pharmacolib import adme_sites
    assert "rxclass" in adme_sites._ACTOR_EVIDENCE
    from pharmacolib import open_actors
    assert "rxclass" in open_actors.EVIDENCE
