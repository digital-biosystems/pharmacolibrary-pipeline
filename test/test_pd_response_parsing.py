"""PD responses: one record per response, and a cross-check that pairs them.

Two defects met here. The screen's response line is read positionally, and the model often
writes the field name first ('- name | mean arterial pressure | MAP | mmHg'), shifting every
field one slot; since the record key is built from `abbrev`, amlodipine's Snelder_2014 was
interpreted once as ::MAP and once as ::mean_arterial_pressure. And the cross-check paired
records by that key, so the twin was compared against nothing and scored 0.0 — 997 of PD's
1487 verdicts KB-wide, against none in PK or PGx.
"""
import pytest

from pharmacolib.pk import scholarpd as pd


# ── the screen line ────────────────────────────────────────────────────────────
@pytest.mark.parametrize("line,expect", [
    # the shape the fixtures (and a well-behaved model) produce
    ("Rectal temperature | Temp | °C | continuous",
     {"name": "Rectal temperature", "abbrev": "Temp", "unit": "°C", "type": "continuous"}),
    # the 2026-09-23 amlodipine shape: a leading field-name token shifts everything
    ("name | mean arterial pressure | MAP | mmHg",
     {"name": "mean arterial pressure", "abbrev": "MAP", "unit": "mmHg", "type": "continuous"}),
    # shifted AND missing the abbreviation
    ("name | mean arterial pressure | mmHg | continuous",
     {"name": "mean arterial pressure", "abbrev": "", "unit": "mmHg", "type": "continuous"}),
    # 'key: value' per field
    ("name: cardiac output | abbrev: CO | unit: ml/min | type: continuous",
     {"name": "cardiac output", "abbrev": "CO", "unit": "ml/min", "type": "continuous"}),
])
def test_fields_are_read_by_identity_not_position(line, expect):
    assert pd._parse_response_line(line) == expect


def test_a_bare_template_echo_is_not_a_response():
    assert pd._parse_response_line("name | abbrev | unit | type") is None
    assert pd._parse_response_line("none") is None


def test_one_entry_per_response():
    """'MAP' and 'mean arterial pressure' are one biomarker listed twice."""
    out = pd._parse_pd_screen(
        "model_family: emax\nresponses:\n"
        "  - mean arterial pressure | MAP | mmHg | continuous\n"
        "  - MAP | MAP | mmHg | continuous\n"
        "  - heart rate | HR | bpm | continuous\n")
    names = [r["abbrev"] for r in out["responses"]]
    assert names == ["MAP", "HR"]


def test_dedupe_of_a_screen_cached_before_the_fix():
    kept = pd._dedupe_responses([{"name": "mean arterial pressure", "abbrev": "", "unit": ""},
                                 {"name": "mean arterial pressure", "abbrev": "MAP",
                                  "unit": "mmHg"}])
    assert len(kept) == 1 and kept[0]["abbrev"] == "MAP"     # the richer entry wins


# ── cross-check pairing ────────────────────────────────────────────────────────
def _rec(**kw):
    base = {"model_family": "emax", "effect_form": "additive", "effect_direction": "inhibition",
            "driver": {"driver_compound": "amlodipine", "kind": "pk_record"}, "parameters": []}
    base.update(kw)
    return base


def test_a_silent_secondary_is_not_a_disagreement():
    out = pd.compare_pd(_rec(), {})["cross_check"]
    assert out["status_effect"] == "secondary_empty"
    assert out["summary"]["secondary_empty"] is True
    assert out["routes"] == []                 # nothing to route: no reader objected


def test_silence_leaves_the_record_unchecked_not_unconfirmed():
    interp = {"Snelder_2014::MAP": _rec()}
    pd._apply_pd_reliability(interp, {"Snelder_2014::MAP": pd.compare_pd(_rec(), {})})
    cc = interp["Snelder_2014::MAP"]["cross_check"]
    assert cc["reliability"] == "unchecked"
    assert cc["authoritative"] == "primary"
    assert cc["disagreements"] == []


def test_records_pair_on_the_response_not_the_key_spelling():
    primary = _rec(response={"name": "mean arterial pressure", "abbrev": "MAP"})
    secondary = _rec(response={"name": "mean arterial pressure", "abbrev": ""})
    assert pd._record_identity(primary, "Snelder_2014::MAP") == \
           pd._record_identity(secondary, "Snelder_2014::mean_arterial_pressure")


def test_identity_falls_back_to_the_key_when_the_record_has_no_response_block():
    assert pd._record_identity({}, "Muthukrishnan_2025::hs_CRP") == \
           pd._record_identity({}, "Muthukrishnan_2025::hs_CRP")
    assert pd._record_identity({}, "X::CO") == pd._record_identity(
        {"response": {"name": "cardiac output", "abbrev": "CO"}}, "X::cardiac_output")


# ── pruning the stale twin ─────────────────────────────────────────────────────
def _papers(tmp_path, monkeypatch, screen, interpret):
    import yaml
    pdir = tmp_path / "drug_amlodipine" / "papers"
    pdir.mkdir(parents=True)
    (pdir / pd.SCREEN_FILE).write_text(yaml.safe_dump(screen), encoding="utf-8")
    (pdir / pd.INTERPRET_FILE).write_text(yaml.safe_dump(interpret), encoding="utf-8")
    monkeypatch.setattr(pd, "papers_dir", lambda *_a, **_k: pdir)
    return pdir


def test_reinterpreting_drops_the_record_this_pass_did_not_produce(tmp_path, monkeypatch):
    """The old key must go when the screen now names the response differently."""
    import yaml
    screen = {"Snelder_2014": {
        "is_poppd": "yes", "model_family": "emax", "driver_compound": "amlodipine",
        "responses": [{"name": "mean arterial pressure", "abbrev": "MAP", "unit": "mmHg",
                       "type": "continuous"}]}}
    stale = {"Snelder_2014::mean_arterial_pressure": {"stem": "Snelder_2014", "parameters": []},
             "Other_2020::HR": {"stem": "Other_2020", "parameters": []}}
    pdir = _papers(tmp_path, monkeypatch, screen, stale)

    out = pd.interpret_pd("amlodipine", {"Snelder_2014": {"records": []}},
                          backend=None, force=True)

    written = yaml.safe_load((pdir / pd.INTERPRET_FILE).read_text(encoding="utf-8"))
    assert "Snelder_2014::MAP" in written                    # the response, keyed by abbrev
    assert "Snelder_2014::mean_arterial_pressure" not in written   # its stale twin is gone
    assert "Other_2020::HR" in written          # a paper this pass did not touch is untouched
    assert set(out) == {"Snelder_2014::MAP"}
