"""A toxin retention function exports to SBML, CellML and MATLAB as independent pools.

The intake divides into the pools by their fractions A_i; each pool clears first-order with
k_i = ln 2 / Tb_i. V = 1 L per pool, so the reported A/V is the body burden in mg.
"""
import math

import pytest

from pharmacolib.export import cellml, matlab, network

MO = """model UraniumTrioxide_Eidson1994_human_case_1
  extends Pharmacolibrary.Pharmacokinetic.Models.TK_Retention(
    nPool = 2,
    A = {0.4, 0.6},
    Tb = {0.30*86400, 6.27*86400},
    MM = 0.23803,
    adminMass = 1e-05,
    adminDuration = 600,
    adminCount = 1
  );
end UraniumTrioxide_Eidson1994_human_case_1;
"""


def test_the_pools_take_their_fraction_and_half_life():
    net = network.retention_network_from_mo(MO)
    assert net["template"] == "TK_Retention"
    assert net["dose"] == pytest.approx(10.0)                    # 1e-5 kg = 10 mg
    assert net["dose_duration"] == pytest.approx(600 / 3600)
    assert net["dose_split"] == {"pool_1": 0.4, "pool_2": 0.6}
    k = {e["src"]: e["k"] for e in net["eliminations"]}
    assert k["pool_1"] == pytest.approx(math.log(2) / (0.30 * 24))
    assert k["pool_2"] == pytest.approx(math.log(2) / (6.27 * 24))
    assert set(net["outputs"]) == {"burden_pool_1", "burden_pool_2"}
    assert not net["transfers"]


def test_a_non_retention_model_is_not_read_as_one():
    assert network.retention_network_from_mo("model X extends Foo.PK_1C(V=1); end X;") is None


def test_sbml_doses_each_pool_by_its_fraction():
    sbml = pytest.importorskip("pharmacolib.export.sbml")
    pytest.importorskip("simplesbml")
    xml = sbml.build_network_sbml(network.retention_network_from_mo(MO), name="m")
    assert 'id="dosing_pool_1"' in xml and 'id="dosing_pool_2"' in xml
    assert 'id="frac_pool_2" value="0.6"' in xml


def test_cellml_and_matlab_carry_the_split():
    net = network.retention_network_from_mo(MO)
    xml = cellml.build_network_cellml(net, name="m")
    assert 'name="frac_pool_1"' in xml and 'initial_value="0.4"' in xml
    m = matlab.network_params_m("m_params", "uranium", net, "Eidson_1994")
    assert "p.dose_into = [1.0, 2.0]" in m and "p.dose_frac = [0.4, 0.6]" in m
    assert "isfield(p, 'dose_frac')" in matlab._NETWORK_RHS_M


def test_runner_words_name_the_burden():
    w = network.runner_words(network.retention_network_from_mo(MO))
    assert w["ylabel"] == "body burden [mg]" and w["suffix"] == "mg"
    assert network.runner_words({"template": "PK_3M_x"})["suffix"] == "mg_per_L"
