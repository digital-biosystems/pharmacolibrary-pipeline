"""The screens answer a schema, and the schema is turned back into the text the parsers read.

The three screens asked for flat YAML with pipe-delimited lists and read them BY POSITION.
A model that prefixes a line with the field name — '- name | mean arterial pressure | MAP |
mmHg' — shifts every field one slot, and since the PD record key is built from `abbrev`, one
response became two records in 27 papers on 2026-09-23. A named field cannot shift.
"""
import json

import pytest

from pharmacolib.pk import screen_schema as ss
from pharmacolib.pk import scholarpd, scholarpgx, scholarv2


class FakeBackend:
    def __init__(self, payload, *, fail=False):
        self.payload, self.fail, self.calls = payload, fail, []

    def complete_json(self, system, user, schema):
        self.calls.append(("json", user, schema))
        if self.fail:
            raise RuntimeError("no structured output on this backend")
        return self.payload

    def complete(self, system, user):
        self.calls.append(("text", user, None))
        return "is_poppd: yes\nresponses:\n  - free text fallback | FTF | mmHg | continuous\n"


# ── the round trip ─────────────────────────────────────────────────────────────
def test_a_pd_answer_reaches_the_parser_with_its_fields_in_place():
    payload = json.dumps({"is_poppd": "yes", "model_family": "indirect_response_I",
                          "driver_compound": "amlodipine",
                          "responses": [{"name": "mean arterial pressure", "abbrev": "MAP",
                                         "unit": "mmHg", "type": "continuous"}]})
    flat = ss.ask(FakeBackend(payload), "sys", "user", ss.PDScreen)
    parsed = scholarpd._parse_pd_screen(flat)
    assert parsed["is_poppd"] == "yes"
    assert parsed["responses"] == [{"name": "mean arterial pressure", "abbrev": "MAP",
                                    "unit": "mmHg", "type": "continuous"}]


def test_the_field_shift_that_caused_the_duplicates_cannot_happen():
    """The model 'answers' with the field name in the name slot — the schema keeps the rest
    where they belong, so abbrev is still the abbreviation and the key is still ::MAP."""
    payload = json.dumps({"is_poppd": "yes",
                          "responses": [{"name": "name", "abbrev": "MAP", "unit": "mmHg",
                                         "type": "continuous"}]})
    parsed = scholarpd._parse_pd_screen(ss.ask(FakeBackend(payload), "s", "u", ss.PDScreen))
    r = parsed["responses"][0]
    assert r["abbrev"] == "MAP" and r["unit"] == "mmHg"      # not shifted into unit/type
    assert scholarpd._abbrev_slug(r["abbrev"]) == "MAP"


def test_a_pgx_answer_round_trips():
    payload = json.dumps({"is_pgx": "yes", "effect_basis": "genotype",
                          "genes": [{"gene": "CYP2C9", "variants": "*2,*3",
                                     "mechanism": "metabolism", "affected_process": "clearance",
                                     "target_parameter_hint": "CL/F"}]})
    parsed = scholarpgx._parse_pgx_screen(ss.ask(FakeBackend(payload), "s", "u", ss.PGxScreen))
    assert parsed["is_pgx"] == "yes"
    assert parsed["genes"][0]["gene"] == "CYP2C9"
    assert parsed["genes"][0]["mechanism"] == "metabolism"
    assert parsed["genes"][0]["target_parameter_hint"] == "CL/F"


def test_a_poppk_answer_round_trips_including_links():
    payload = json.dumps({"is_poppk": "yes", "dose_compound": "tamoxifen",
                          "primary_analyte": "endoxifen", "paper_class": "drug_pk",
                          "compounds": [{"name": "tamoxifen", "role": "parent", "dosed": "yes",
                                         "measured": "yes", "has_parameters": "yes"}],
                          "links": [{"from": "tamoxifen", "to": "endoxifen",
                                     "relation": "metabolite", "link_parameter": "Kfm"}]})
    parsed = scholarv2._parse_screen_response(ss.ask(FakeBackend(payload), "s", "u",
                                                     ss.PopPKScreen))
    assert parsed["primary_analyte"] == "endoxifen"
    assert parsed["compounds"][0] == {"name": "tamoxifen", "role": "parent", "dosed": "yes",
                                      "measured": "yes", "has_parameters": "yes"}
    assert parsed["links"][0]["from"] == "tamoxifen" and parsed["links"][0]["to"] == "endoxifen"


def test_only_an_explicit_exposure_response_class_is_excluded_from_pop_pk():
    assert scholarv2._pop_pk_exclusion_reason({"paper_class": "exposure_response"})
    assert scholarv2._pop_pk_exclusion_reason({"paper_class": "biomarker_turnover"})
    assert scholarv2._pop_pk_exclusion_reason({"paper_class": "drug_pk"}) is None
    assert scholarv2._pop_pk_exclusion_reason({"paper_class": "other"}) is None


# ── it can only add a chance of a clean answer ─────────────────────────────────
@pytest.mark.parametrize("payload", ["not json at all", "[1, 2, 3]",
                                     json.dumps({"responses": [{"name": []}]})])
def test_an_unusable_answer_falls_back_instead_of_failing(payload):
    assert ss.ask(FakeBackend(payload), "s", "u", ss.PDScreen) is None


def test_a_backend_without_structured_output_falls_back():
    b = FakeBackend("", fail=True)
    assert ss.ask(b, "s", "u", ss.PDScreen) is None


def test_the_schema_path_can_be_switched_off(monkeypatch):
    monkeypatch.setenv("PK_SCREEN_SCHEMA", "0")
    b = FakeBackend(json.dumps({"is_poppd": "yes"}))
    assert ss.ask(b, "s", "u", ss.PDScreen) is None
    assert b.calls == []                       # and no call was made


def test_missing_fields_take_their_documented_defaults():
    parsed = scholarpd._parse_pd_screen(
        ss.ask(FakeBackend(json.dumps({"is_poppd": "no"})), "s", "u", ss.PDScreen))
    assert parsed["is_poppd"] == "no"
    assert parsed["responses"] == []
    assert parsed["model_family"] == "unknown"
