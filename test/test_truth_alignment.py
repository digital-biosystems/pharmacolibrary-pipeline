"""Truth alignment and the PGx screen's gene check.

eval_truth_pd._align_keys pairs a truth record with the extraction that reproduces its parameters
when the label slugs cannot (ibuprofen Brown_1998, one record per dose arm); eval_truth_pgx binds
a gene alias to its HGNC symbol; scholarpgx._ground_genes keeps only genes the paper names."""
from pharmacolib.evaluation import score_pd as etp
def _rec(ec50, emax):
    return {"parameters": [{"parameter_id": "Q321", "value": ec50, "unit": "ug/ml"},
                           {"parameter_id": "Q325", "value": emax, "unit": "degC"}]}


def _truth(ec50, emax):
    return {"params": _rec(ec50, emax)["parameters"]}


TRUTH = {"Brown_1998::Temp::ibu05": _truth("11.33", "3.97"),
         "Brown_1998::Temp::ibu10": _truth("12.83", "4.27")}


def test_records_pair_by_content_when_labels_differ():
    interp = {"Brown_1998::Rectal_temperature::2": _rec("12.83", "4.27"),
              "Brown_1998::Rectal_temperature": _rec("11.33", "3.97")}
    assert etp._align_keys(TRUTH, interp) == {
        "Brown_1998::Temp::ibu05": "Brown_1998::Rectal_temperature",
        "Brown_1998::Temp::ibu10": "Brown_1998::Rectal_temperature::2"}


def test_wrong_values_or_another_paper_do_not_pair():
    interp = {"Brown_1998::Rectal_temperature": _rec("20.0", "1.0"),
              "Other_2000::Rectal_temperature": _rec("11.33", "3.97")}
    assert etp._align_keys(TRUTH, interp) == {}


def test_pgx_truth_gene_alias_binds_the_hgnc_symbol():
    from pharmacolib.evaluation import score_pgx as etx
    truth = {"Vora_2021::BCRP": {"target_parameter_id": "Q324"}}
    interp = {"Vora_2021::ABCB1::Q22": {}, "Vora_2021::ABCG2::Q22": {}}
    assert etx._align_keys(truth, interp) == {"Vora_2021::BCRP": "Vora_2021::ABCG2::Q22"}


def test_screen_gene_the_paper_never_names_is_replaced_or_dropped():
    from pharmacolib.pk import scholarpgx as sp
    text = "BCRP p.Q141K (ABCG2 rs2231142) and oxypurinol; URAT1 and PDZK1 were not studied."
    got = sp._ground_genes([{"gene": "ABCB1"}, {"gene": "PDZK1"}], text)
    assert [g["gene"] for g in got] == ["PDZK1"]          # two candidates: ABCB1 dropped
    got = sp._ground_genes([{"gene": "ABCB1"}], "BCRP p.Q141K in oxypurinol PK")
    assert got == [{"gene": "ABCG2", "gene_from_screen": "ABCB1"}]
    assert sp._ground_genes([{"gene": "CYP2C9"}], "BCRP and URAT1 variants") == []
    assert sp._ground_genes([{"gene": "PDZK1"}], "no symbol here") == [{"gene": "PDZK1"}]
