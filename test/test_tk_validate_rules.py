"""Toxicokinetic records must not be rejected for speaking toxicology's vocabulary.

Every toxin record in the KB was rejected, and validate was one of the reasons: it recognised
only a clearance or kel as an elimination path, which is a drug popPK paper's vocabulary.
Toxicology reports a biological half-life, an excretion rate constant or a biexponential
retention instead — cesium_137 Jo_2024 carried λ1, λ2, Tb1 and Tb2 and came out
"no distribution volume and no clearance/elimination".

The distribution half is deliberately NOT widened the same way. A tissue:plasma partition
coefficient describes distribution in a whole-body PBPK model, where Models/PBPK_whole_body.mo
is parameterised that way; it says nothing about a LUMPED compartmental model's volume. 8 records
KB-wide carry a G17 code and no conventional volume and 6 of them are topology 1C, so the gate is
the record's own topology — which also means a drug paper that reports a PBPK model gets the PBPK
rule. The axis is the model class, not the substance.
"""
from pharmacolib.pk import scholarv2 as v2

_UNITS = {
    "Q22": "L/h", "Q61": "L", "Q63": "L", "Q65": "L", "Q367": "L",
    "Q47": "1/h", "Q50": "1/h", "Q51": "1/h", "Q67": "1/day", "Q68": "1/day",
    "Q57": "h", "Q59": "h", "Q60": "h", "Q89": "h", "Q95": "h",
    "Q66": "mg/h", "Q1": "mg/L",
    "Q410": "", "Q411": "", "Q413": "",
}


def _p(pid, value, *, label=None):
    return {"parameter_id": pid, "label_verbatim": label or pid, "name": pid,
            "value": value, "unit_verbatim": _UNITS.get(pid, ""),
            "compound": "substance", "dimension_ok": True}


def _rec(params, *, topology="1C", stem="Paper_2020"):
    return {"stem": stem, "measured_compound": "substance", "parameters": params,
            "topology_template": topology, "parameterization": "mechanistic", "links": []}


def _sv(rec):
    return v2.validate_paper(rec, v2._reported_values([]),
                             v2._load_ontology())["scholar_validation"]


def _check(sv, cid):
    return next(c for c in sv["checks"] if c["id"] == cid)


# ── elimination vocabulary ─────────────────────────────────────────────────────
def test_terminal_half_life_is_an_elimination_path():
    """V + terminal t½ fully determines a 1C model (kel = ln2/t½) — artemisinin Gordi_2005,
    whose own CL was only a gap-fill from Ding_2024."""
    sv = _sv(_rec([_p("Q61", 27.0), _p("Q57", 0.7)]))
    assert _check(sv, "C0b_disposition_core")["status"] == "pass"
    assert _check(sv, "C0c_disposition_complete")["status"] == "pass"


def test_excretion_and_metabolism_rate_constants_are_elimination():
    for pid in ("Q50", "Q51"):
        sv = _sv(_rec([_p("Q61", 10.0), _p(pid, 0.05)]))
        assert _check(sv, "C0b_disposition_core")["status"] == "pass", pid


def test_saturable_elimination_is_an_elimination_path():
    sv = _sv(_rec([_p("Q61", 10.0), _p("Q66", 36.0), _p("Q1", 10.0)]))
    assert _check(sv, "C0b_disposition_core")["status"] == "pass"


def test_distribution_and_absorption_half_lives_are_not_elimination():
    """Q59 is the fast distribution phase and Q95 the absorption phase — neither eliminates."""
    for pid in ("Q59", "Q95"):
        sv = _sv(_rec([_p(pid, 0.4)]))
        assert _check(sv, "C0b_disposition_core")["status"] == "fail", pid


def test_lambda1_alone_is_not_elimination():
    """λ1 is the fast phase of a biexponential; λ2 is the one that eliminates."""
    assert "Q67" not in v2._ELIM_IDS
    assert "Q68" in v2._ELIM_IDS


# ── the Jo_2024 retention shape ────────────────────────────────────────────────
def test_biexponential_retention_is_a_kinetic_model_not_an_exposure_paper():
    """cesium_137 Jo_2024: macro-rates and biological half-lives, no volume anywhere.

    C0b must pass — this IS a kinetic model — while C0c still reports the missing volume, so the
    record routes to review instead of being thrown away. Promoting it to 'extracted' would be
    the false success C0c exists to stop: every current Modelica template needs a volume
    (PK_General_Linear takes V[nComp]).
    """
    sv = _sv(_rec([_p("Q67", 2.33, label="λ1"), _p("Q68", 0.11, label="λ2"),
                   _p("Q57", 0.30, label="Tb1 (day)"), _p("Q60", 6.27, label="Tb2 (day)")]))
    assert _check(sv, "C0b_disposition_core")["status"] == "pass"
    assert _check(sv, "C0c_disposition_complete")["status"] == "fail"
    assert sv["provisional_status"] == "needs_review"
    assert not any("not a compartmental popPK model" in r for r in sv["blocking_reasons"])


# ── distribution core is gated on the model class ──────────────────────────────
def test_partition_coefficient_does_not_give_a_lumped_model_a_volume():
    """butorphanol Saeed_2026 / desflurane Wissing_2000: topology 1C, a G17 code, no volume.

    C0b passes here on the CLEARANCE (it needs only one half), so the assertion is on the half
    Kp is wrongly credited with: C0c must still report the volume as missing.
    """
    for pid in ("Q410", "Q411", "Q413"):
        sv = _sv(_rec([_p(pid, 2.5), _p("Q22", 5.0)], topology="1C"))
        c0c = _check(sv, "C0c_disposition_complete")
        assert c0c["status"] == "fail", pid
        assert "only clearance/elimination extracted" in c0c["note"], pid


def test_partition_coefficient_alone_is_no_disposition_core_for_a_lumped_model():
    sv = _sv(_rec([_p("Q410", 2.5)], topology="1C"))
    assert _check(sv, "C0b_disposition_core")["status"] == "fail"


def test_partition_coefficient_is_the_distribution_core_of_a_pbpk_model():
    """Same two values, topology pbpk: now the Kp IS the distribution half, so it is complete."""
    sv = _sv(_rec([_p("Q410", 2.5), _p("Q22", 5.0)], topology="pbpk"))
    assert _check(sv, "C0b_disposition_core")["status"] == "pass"
    assert _check(sv, "C0c_disposition_complete")["status"] == "pass"


def test_distrib_core_ids_switches_on_topology_only():
    for topo in ("1C", "2C", "3C", "general_linear", "parent_metabolite"):
        assert "Q410" not in v2._distrib_core_ids({"topology_template": topo}), topo
    for topo in ("pbpk", "PBPK_whole_body", "pbtk", "tk_pbpk"):
        assert "Q410" in v2._distrib_core_ids({"topology_template": topo}), topo


def test_body_burden_is_not_a_distribution_descriptor():
    """Q414 is an amount retained, not a volume or a partition — it establishes neither half."""
    assert "Q414" not in v2._distrib_core_ids({"topology_template": "pbpk"})
    assert "Q414" not in v2._ELIM_IDS


def test_rules_version_was_bumped_so_cached_verdicts_re_derive():
    assert v2.VALIDATE_RULES_VERSION >= 9
