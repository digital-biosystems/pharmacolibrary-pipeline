"""The secondary (review_params) tier: a 1C built from a paper's reported values is a model, but
not the paper's — the reviewer holds it at Needs review — and a paper whose kinetics are another
substance's gives nothing at all.

bupivacaine Venkatachalam_2022 (NCA in calves, PKSolver) and defibrotide Tocchetti_2016 (NCA in
renal impairment) screened is_poppk=no, then the secondary tier built a 1C from their CL and t½
(V = CL·t½/ln2) and the reviewer called it Simulated, like a fitted model. paroxetine
Zhang_2025 (olanzapine's popPK, paroxetine a covariate) became paroxetine's 1C, and
azithromycin's primaries took ka/Tlag from Alshehri_2023 (ivermectin) as gap-fill, although
the PK relevance pre-screen had called both papers irrelevant."""
import yaml

from pharmacolib import status_vocab
from pharmacolib.pk import review_params as rp
from pharmacolib.pk import reviewer_agent as ra
from pharmacolib.pk import scholarv2 as sv

NCA = [{"parameter_id": "Q22", "label_verbatim": "CL (L h−1)", "value": 0.12, "unit_verbatim": "L/h"},
       {"parameter_id": "Q57", "label_verbatim": "t1/2 (h)", "value": 32.8, "unit_verbatim": "h"}]


def test_off_target_reason_reads_the_relevance_verdict(tmp_path):
    (tmp_path / "_pk_relevance.yaml").write_text(yaml.safe_dump({
        "Zhang_2025": {"verdict": "irrelevant",
                       "reason": "The study models the pharmacokinetics of olanzapine, using "
                                 "paroxetine only as a covariate"},
        "Venkatachalam_2022": {"verdict": "relevant", "reason": "non-compartmental PK"}}))
    assert "olanzapine" in rp.off_target_reason(tmp_path, "Zhang_2025")
    assert rp.off_target_reason(tmp_path, "Venkatachalam_2022") is None
    assert rp.off_target_reason(tmp_path, "Unscreened_2020") is None      # no verdict: no gate


def test_nca_values_build_a_flagged_model(monkeypatch):
    monkeypatch.setattr(rp, "_drug_names", lambda drug: {"bupivacaine"})
    m = rp.build_review_pk_model("bupivacaine", "Venkatachalam_2022", NCA,
                                 {"domain": "pk_descriptive"}, sv._load_ontology())
    assert m and m["topology_template"] == "1C"
    assert m["derivation"] == {"kind": "param_derived", "source": "pk_descriptive",
                               "volume": "CL·t½/ln2"}


def _clean_checks():
    return [{"id": "T0_analyte_identity", "kind": "identity", "status": "pass", "severity": "blocking"},
            {"id": "T1_replication", "kind": "replication", "status": "pass", "severity": "blocking",
             "expected": 32.8, "obtained": 32.8}]


def test_reviewer_holds_a_param_derived_model_for_review():
    rec = {"topology_template": "1C", "provenance": {"source": "review-secondary"},
           "derivation": {"kind": "param_derived", "source": "pk_descriptive", "volume": "CL·t½/ln2"}}
    status, blocking, route, _advisory = ra.decide(_clean_checks(), {}, rec)
    assert status == "needs_review" and route == "scholar"
    assert len(blocking) == 1 and "non-compartmental" in blocking[0] and "CL·t½/ln2" in blocking[0]
    assert status_vocab.label(status) == "Needs review"
    # a record an older scholar built, before the derivation field, is caught by its provenance
    old = {"topology_template": "1C", "provenance": {"source": "review-secondary"},
           "interpretation_flags": ["central volume derived from CL·t½/ln2"]}
    assert ra.decide(_clean_checks(), {}, old)[0] == "needs_review"
    # a fitted primary model with the same clean checks is not held
    assert ra.decide(_clean_checks(), {}, {"topology_template": "1C"})[0] != "needs_review"


def test_failures_still_win_over_the_cap():
    rec = {"topology_template": "1C", "provenance": {"source": "review-secondary"}}
    checks = [{"id": "T0_analyte_identity", "kind": "identity", "status": "fail",
               "severity": "blocking", "blocking_reason": "analyte_mismatch"}]
    assert ra.decide(checks, {}, rec)[0] == "rejected"



def test_dropped_record_directory_with_sidecars_is_pruned(tmp_path):
    # paroxetine Zhang_2025 (olanzapine's popPK) left its archives AND params/svg beside them;
    # the .zip-only rule kept the whole directory downloadable after its page was gone
    from pharmacolib.pk import bundle as B
    card = tmp_path / "drugs" / "drug_paroxetine"
    gone = card / "Paroxetine_Zhang2025_reference"
    gone.mkdir(parents=True)
    for n in ("_sbml.zip", "_params.json", "_sim_controls.json", "_provenance.json", ".svg"):
        (gone / f"Paroxetine_Zhang2025_reference{n}").write_text("x")
    foreign = card / "Paroxetine_Other_reference"
    foreign.mkdir()
    (foreign / "notes.txt").write_text("hand-written")             # not ours: left alone
    kept = card / "Paroxetine_Feng2006_base"
    kept.mkdir()
    (kept / "Paroxetine_Feng2006_base_sbml.zip").write_text("x")
    out = B.prune_bundles("paroxetine", ["Paroxetine_Feng2006_base"], docs_dir=tmp_path)
    assert [d.name for d in out] == ["Paroxetine_Zhang2025_reference"]
    assert not gone.exists() and foreign.exists() and kept.exists()
