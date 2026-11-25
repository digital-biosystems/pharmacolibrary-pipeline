"""Toxin retention functions run in the browser: one shared FMU per pool count.

TK_Retention's nPool sizes its arrays, and FMI 2.0 cannot resize one at runtime, so the payload
writer picks TK_Retention_<nPool> and sends each array element under its FMI name.
"""
from pathlib import Path

from pharmacolib.export import fmu

MO = """model UraniumTrioxide_Eidson1994_human_case_1
  extends Pharmacolibrary.Pharmacokinetic.Models.TK_Retention(
    nPool = {n},
    A = {a},
    Tb = {tb},
    MM = 0.23803,
    adminMass = 1e-05,
    adminDuration = 600,
    adminCount = 1
  );
end UraniumTrioxide_Eidson1994_human_case_1;
"""


def _mo(tmp_path: Path, n: int, a: str, tb: str) -> Path:
    p = tmp_path / "m.mo"
    p.write_text(MO.format(n=n, a=a, tb=tb), encoding="utf-8")
    return p


def test_the_pool_count_picks_the_template(tmp_path):
    assert fmu.model_template(_mo(tmp_path, 1, "{1.0}", "{5.4e7}")) == "TK_Retention_1"
    assert fmu.model_template(_mo(tmp_path, 2, "{0.4, 0.6}", "{1, 2}")) == "TK_Retention_2"
    assert fmu.model_template(_mo(tmp_path, 7, "{1}", "{1}")) is None      # no such template


def test_array_elements_are_sent_under_their_fmi_names(tmp_path):
    p = fmu.model_parameters(_mo(tmp_path, 2, "{0.4, 0.6}", "{0.30*86400, 6.27*86400}"))
    assert p["A[1]"] == 0.4 and p["A[2]"] == 0.6
    assert p["Tb[1]"] == 0.30 * 86400 and abs(p["Tb[2]"] - 6.27 * 86400) < 1e-6
    assert "nPool" not in p and "A" not in p                # structural: fixed in the FMU


def test_every_retention_template_has_a_class_to_compile():
    src = fmu._TK_RETENTION_MO.read_text(encoding="utf-8")
    for t in ("TK_Retention_1", "TK_Retention_2", "TK_Retention_3"):
        assert t in fmu.TEMPLATES and fmu.TEMPLATE_SOURCES[t] == fmu._TK_RETENTION_MO
        assert f"model {t} " in src and f"nPool = {t[-1]}" in src
