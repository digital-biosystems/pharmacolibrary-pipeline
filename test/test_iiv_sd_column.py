"""A 'Standard deviation' column beside 'Population mean' is the parameters' IIV (release item 5e;
clopidogrel Jung_2024 Table 2)."""
from pharmacolib.pk import iiv_coverage as cov
from pharmacolib.pk import scholarv2 as v2


def _rec(label, col, value, role, unc=None, tid="t2", row=2, colno=1):
    return {"label_verbatim": f"{label} — {col}", "value": value, "role_hint":
            "structural" if role == "estimate" else "table_statistic",
            "statistic": role, "column_role": role, "header_path": [{"text": col}],
            "uncertainty": ({"value": unc, "kind": "unspecified" if role == "estimate" else "SD"}
                            if unc else None),
            "table_parser_version": 3, "source": f"{tid}:row{row}:col{colno}"}


def _table():
    return [
        _rec("V c (L)", "Population mean", "1463.9", "estimate", "7.56", row=2, colno=1),
        _rec("V c (L)", "Standard deviation", "0.331", "uncertainty", "17.7", row=2, colno=2),
        _rec("V p (L)", "Population mean", "2823.9", "estimate", "7.72", row=3, colno=1),
        _rec("Cor(Vc, CLc)", "Standard deviation", "0.702", "uncertainty", "21.2", row=5, colno=2),
    ]


def test_sd_column_becomes_iiv():
    out, flags = v2.reclassify_sd_columns(_table())
    assert len(flags) == 2 and len(out) == 4
    sd = {r["label_verbatim"].split(" — ")[0]: r for r in out if r.get("iiv_statistic")}
    assert sd["V c (L)"]["section_role"] == "iiv" and sd["V c (L)"]["role_hint"] == "structural"
    assert sd["Cor(Vc, CLc)"]["section_role"] == "covariance"
    model = {"iiv": [], "iov": [], "residual_error": [], "covariance": []}
    keep, _ = v2._route_section_statistics(out, model)
    assert [e["target"] for e in model["iiv"]] == ["V c (L)"]
    assert model["iiv"][0]["statistic"] == "SD" and model["iiv"][0]["rse_percent"] is None
    assert [e["target"] for e in model["covariance"]] == ["Cor(Vc, CLc)"]
    assert len(keep) == 2                                    # the two population-mean rows
    again, flags2 = v2.reclassify_sd_columns(out)             # idempotent
    assert flags2 == []


def test_plain_mean_sd_table_is_left_alone():
    rows = [_rec("Age", "Mean", "54", "estimate"), _rec("Age", "SD", "12", "uncertainty")]
    out, flags = v2.reclassify_sd_columns(rows)
    assert flags == [] and out == rows                        # no bracketed numbers: dispersion


def test_coverage_detects_the_sd_only_paper():
    reports, sd_only = cov.paper_reports_iiv(_table())
    assert reports and sd_only
    direct = [{"label_verbatim": "ω² CL — Estimate", "column_role": "estimate"}]
    assert cov.paper_reports_iiv(direct) == (True, False)
    assert cov.paper_reports_iiv([{"label_verbatim": "CL — Estimate"}]) == (False, False)
