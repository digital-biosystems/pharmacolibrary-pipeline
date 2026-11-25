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
