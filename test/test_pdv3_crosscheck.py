"""PD v3 cross-check pairing: two readers that NAME one response differently are compared
field by field instead of the secondary counting as empty (Sharif_1996, levocabastine)."""
from pharmacolib.pk import scholarpd, scholarpd_v3


def _rec(abbrev, family, value, form="unknown"):
    return {"response_abbrev": abbrev, "model_family": family, "effect_direction": "inhibition",
            "effect_form": form, "driver": {"compound": "levocabastine"},
            "parameters": [{"parameter_id": "Q322", "value": value, "source": "Sharif_1996:pdv3"}]}


PRIM = {"Sharif_1996::3H_IPs_Ca2_i": _rec("[3H]IPs / [Ca2+]i", "emax", "8")}
SEC = {"Sharif_1996::PI_turnover": _rec("PI turnover", "sigmoid_emax", "8.0", "proportional")}


def test_pairs_by_shared_parameter():
    cp = scholarpd_v3._pair_by_evidence("Sharif_1996::3H_IPs_Ca2_i",
                                        PRIM["Sharif_1996::3H_IPs_Ca2_i"], PRIM, SEC, set())
    assert cp is SEC["Sharif_1996::PI_turnover"]


def test_no_pair_across_papers():
    other = {"Other_2001::PI_turnover": SEC["Sharif_1996::PI_turnover"]}
    assert scholarpd_v3._pair_by_evidence("Sharif_1996::3H_IPs_Ca2_i",
                                          PRIM["Sharif_1996::3H_IPs_Ca2_i"], PRIM, other, set()) is None


def test_claimed_record_not_reused():
    assert scholarpd_v3._pair_by_evidence(
        "Sharif_1996::3H_IPs_Ca2_i", PRIM["Sharif_1996::3H_IPs_Ca2_i"], PRIM, SEC,
        {"Sharif_1996::PI_turnover"}) is None


def test_compare_ignores_differing_abbrev_for_parameters():
    out = scholarpd.compare_pd(PRIM["Sharif_1996::3H_IPs_Ca2_i"], SEC["Sharif_1996::PI_turnover"])
    fields = {f["path"]: f["agreement"] for f in out["cross_check"]["fields"]}
    assert fields.get("parameters[Q322].value") in ("exact", "within_tolerance")
    assert not any(a == "only_one_extracted" for p, a in fields.items() if p.startswith("parameters"))


def _named(name, abbrev, params=()):
    return {"response_abbrev": abbrev, "model_family": "emax", "effect_direction": "inhibition",
            "response": {"name": name, "abbrev": abbrev},
            "parameters": [{"parameter_id": q, "value": v} for q, v in params]}


def test_pairs_one_number_in_two_notations():
    # abicipar_pegol Luu_2020: '8 x 10^9/M/s' (primary) and '8 × 10⁹' (gpt-oss) are one k_on
    assert scholarpd_v3._lead_number("8 x 10^9/M/s") == scholarpd_v3._lead_number("8 × 10⁹")
    assert scholarpd_v3._lead_number("5.9 pg/ml (1.47 x 10^-7 µM)") == "5.9"
    prim = {"Luu_2020::VEGF": _named("VEGF", "VEGF", [("Q329", "8 x 10^9/M/s")])}
    sec = {"Luu_2020::KD": _named("binding", "KD", [("Q329", "8 × 10⁹")])}
    assert scholarpd_v3._pair_by_evidence("Luu_2020::VEGF", prim["Luu_2020::VEGF"], prim, sec,
                                          set()) is sec["Luu_2020::KD"]


def test_pairs_one_response_under_two_abbreviations():
    # abciximab Abernethy_2002: 'GP IIb/IIIa RO' and 'Occupancy', gpt-oss with no parameter values
    prim = {"Abernethy_2002::GP_IIb_IIIa_RO": _named("GP IIb/IIIa receptor occupancy", "GP IIb/IIIa RO",
                                                     [("Q322", "35.2")]),
            "Abernethy_2002::PA_5": _named("platelet aggregation (5 µmol/L ADP)", "PA 5", [("Q322", "68.9")])}
    sec = {"Abernethy_2002::Aggregation": _named("Platelet aggregation", "Aggregation"),
           "Abernethy_2002::Occupancy": _named("GP IIb/IIIa receptor occupancy", "Occupancy")}
    k = "Abernethy_2002::GP_IIb_IIIa_RO"
    assert scholarpd_v3._pair_by_evidence(k, prim[k], prim, sec, set()) is sec["Abernethy_2002::Occupancy"]


def test_a_shared_q_code_alone_does_not_pair():
    # two responses of one paper, each with an IC50: comparing them would read as a dispute
    prim = {"X_2020::TNF": _named("TNF-alpha release", "TNF", [("Q322", "4")]),
            "X_2020::IL6": _named("IL-6 release", "IL6", [("Q322", "9")])}
    sec = {"X_2020::PGE2": _named("prostaglandin E2 synthesis", "PGE2", [("Q322", "12")])}
    assert scholarpd_v3._pair_by_evidence("X_2020::TNF", prim["X_2020::TNF"], prim, sec, set()) is None
