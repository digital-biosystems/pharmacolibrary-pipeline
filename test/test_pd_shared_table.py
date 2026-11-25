"""scholarpd: in a table shared by the PK and PD models, the PD record keeps only PD rows."""
from pharmacolib.pk.scholarpd import _shared_table_pd_row

RESP = {"abbrev": "PRU", "name": "P2Y12 reaction unit"}


def _e(cat, pid="Q0"):
    return {"category_id": cat, "parameter_id": pid}


def test_pk_rows_leave_pd_rows_stay():
    assert not _shared_table_pd_row(_e("G8", "Q63"), "V c (L) — Population mean", RESP)
    assert not _shared_table_pd_row(_e("G3", "Q358"), "Q c (L/h) — Population mean", RESP)
    assert not _shared_table_pd_row(_e("G9", "Q45"), "fm1 — Population mean", RESP)
    for cat, label in (("G11", "K in"), ("G11", "EC50 (ng/mL)"), ("G13", "slope"),
                       ("G12", "KD"), ("G14", "hazard")):
        assert _shared_table_pd_row(_e(cat), label, RESP)


def test_variability_stays_only_when_it_is_the_responses():
    assert _shared_table_pd_row(_e("G10", "Q315"), "σ PRU — Population mean", RESP)
    assert _shared_table_pd_row(_e("G10", "Q312"), "IIV on EC50", RESP)
    assert not _shared_table_pd_row(_e("G10", "Q315"), "σ clopidogrel", RESP)
    assert not _shared_table_pd_row(_e("G10", "Q314"), "Cor(Vc, CLc)", RESP)
