"""The 'if all wanted PDFs were read' tile: per-drug yield fields and the corpus estimate."""
import yaml

from pharmacolib.pk import report_extraction as rx


def _w(p, name, data):
    (p / name).write_text(yaml.safe_dump(data), encoding="utf-8")


def test_yield_fields(tmp_path):
    p = tmp_path / "papers"
    p.mkdir()
    _w(p, "_pk_relevance.yaml", {"A_2020": {"relevant": True, "relevance": 10},
                                 "B_2021": {"relevant": True, "relevance": 9},
                                 "C_2022": {"relevant": True, "relevance": 6},
                                 "W_2019": {"relevant": True, "relevance": 10}})
    _w(p, "_validatev2.yaml", {"A_2020": {"scholar_validation": {"provisional_status": "extracted"}},
                               "A_2020::b": {"scholar_validation": {"provisional_status": "extracted"}},
                               "B_2021": {"scholar_validation": {"provisional_status": "rejected"}},
                               "W_2019": {"scholar_validation": {"provisional_status": "extracted"}}})
    _w(p, "_wanted_pdfs.yaml", {"papers": [{"stem": "W_2019", "domain": "poppk", "relevance_score": 10},
                                           {"stem": "X_2018", "domain": "pd", "relevance_score": 7}]})
    stem_class = {"A_2020": ("jats", "none"), "B_2021": ("grobid", "none"),
                  "C_2022": ("jats", "none"), "W_2019": ("abstract_only", "none")}
    f = rx._yield_fields(p, stem_class)
    assert (f["ft_poppk_hi_papers"], f["ft_poppk_hi_hit"], f["ft_poppk_hi_rec"]) == (2, 1, 2)
    assert (f["ft_poppk_lo_papers"], f["ft_poppk_lo_hit"]) == (1, 0)
    assert (f["ft_any_papers"], f["ft_any_hit"]) == (3, 1)          # W_2019 is not full text
    assert f["want_poppk_hi"] == 1 and f["want_pd_mid"] == 1
    assert f["want_poppk_have"] == 1                                 # its abstract already gave one


def test_estimate_counts_each_drug_once():
    row = {"drug": "x", "ft_poppk_hi_papers": 4, "ft_poppk_hi_rec": 6, "want_poppk_hi": 10,
           "want_poppk_have": 3, "ft_any_papers": 4, "ft_any_hit": 2}
    est = rx.wanted_estimate([row, dict(row, panel="dg-X"), {"drug": "TOTAL", "is_total": True,
                                                              "want_poppk_hi": 99}])
    assert est["wanted"] == 10
    assert est["by_domain"]["poppk"] == 12                           # 10 × 6/4 − 3
    assert est["new_records"] == 12 and round(est["pct_hit"]) == 50


def test_store_coverage(tmp_path):
    from pharmacolib.docs import ledger
    for name, files in (("drug_a", {"_token_usage.yaml": "total: {}\n"}),
                        ("drug_b", {"_validatepd.yaml": "k:\n  pd_validation:\n    provisional_status: extracted\n"}),
                        ("drug_c", {"_interactions.yaml": "{}\n"}),
                        ("drug_d", {})):
        p = tmp_path / name / "papers"
        p.mkdir(parents=True)
        for f, body in files.items():
            (p / f).write_text(body)
    assert ledger.store_coverage(tmp_path) == {"read": 3, "extracted": 1}
