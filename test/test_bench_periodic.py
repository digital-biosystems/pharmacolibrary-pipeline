"""The periodic e-INFRA benchmark: history rows, baseline/verdict, cleanup, dashboard, ledger."""
from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import patch

import yaml

from pharmacolib.evaluation import periodic as bp
def _report(bench: Path, dom: str, f1: float, *, tp=10, fp=1, fn=2, tn=5, tokens=(1000, 100, 9)):
    bench.mkdir(parents=True, exist_ok=True)
    (bench / bp._REPORT[dom]).write_text(json.dumps({
        "tag": bench.name, "domain": dom, "elapsed_s": 120.0, "partial": False,
        "tokens": {"in": tokens[0], "out": tokens[1], "calls": tokens[2]},
        "total": {"TP": tp, "FP": fp, "FN": fn, "TN": tn, "precision": 0.9, "recall": 0.8,
                  "accuracy": 0.85, "f1": f1, "drugs": 7},
        "drugs": [{"drug": "allopurinol", "TP": 2, "FP": 0, "FN": 1, "TN": 0, "precision": 1.0,
                   "recall": 0.67, "accuracy": 0.67, "f1": 0.8}]}), encoding="utf-8")


def _record(tmp: Path, run_id: str, f1: float, *, model="m1", variant="staged", thash="t1",
            domains=("pk", "pd", "pgx"), tp=10):
    bench = tmp / "out" / run_id / f"tag_{model}"
    for d in domains:
        _report(bench, d, f1, tp=tp)
    rows, drows = bp.rows_from_reports(bench, run_id=run_id, model=model, vision_model=model,
                                       variant=variant, tag=bench.name, exit_code=0,
                                       date=f"{run_id}", rev="abc", thash=thash)
    bp._append(tmp / "history.jsonl", rows)
    bp._append(tmp / "history_drugs.jsonl", drows)
    return rows


def test_rows_carry_counts_scores_time_and_tokens(tmp_path):
    rows = _record(tmp_path, "20261101T0000", 0.7)
    assert [r["domain"] for r in rows] == ["pk", "pd", "pgx"]
    r = rows[0]
    assert (r["TP"], r["FP"], r["FN"], r["TN"]) == (10, 1, 2, 5)
    assert (r["precision"], r["recall"], r["accuracy"], r["f1"]) == (0.9, 0.8, 0.85, 0.7)
    assert (r["elapsed_s"], r["tok_in"], r["tok_out"], r["calls"]) == (120.0, 1000, 100, 9)
    drugs = bp.load_history(tmp_path / "history_drugs.jsonl")
    assert len(drugs) == 3 and drugs[0]["drug"] == "allopurinol"


def test_missing_report_is_a_failed_row_not_a_gap(tmp_path):
    rows = _record(tmp_path, "20261101T0000", 0.7, domains=("pk",))
    assert [r["scored"] for r in rows] == [True, False, False]
    ann = bp.annotate(bp.load_history(tmp_path / "history.jsonl"))
    assert [r["verdict"] for r in ann] == ["baseline", "failed", "failed", "failed"]   # + the pooled row


def test_first_run_is_baseline_and_noise_band_decides(tmp_path):
    _record(tmp_path, "20261101T0000", 0.70)
    _record(tmp_path, "20261108T0000", 0.72)        # within ±0.03
    _record(tmp_path, "20261115T0000", 0.60)        # regressed vs 0.70
    _record(tmp_path, "20261122T0000", 0.80)        # improved vs 0.70
    hist = bp.load_history(tmp_path / "history.jsonl")
    pk = [r for r in bp.annotate(hist) if r["domain"] == "pk"]
    assert [r["verdict"] for r in pk] == ["baseline", "stable", "regressed", "improved"]
    assert all(r["baseline_f1"] == 0.70 for r in pk)
    assert pk[-1]["prev_f1"] == 0.60
    lat = [r for r in bp.latest(hist) if r["domain"] == "pk"]
    assert len(lat) == 1 and lat[0]["run_id"] == "20261122T0000"
    assert bp.series(hist, domain="pk")["m1"] == [("20261101T0000", 0.7), ("20261108T0000", 0.72),
                                     ("20261115T0000", 0.6), ("20261122T0000", 0.8)]


def test_changed_truth_is_flagged_not_judged(tmp_path):
    _record(tmp_path, "20261101T0000", 0.70, thash="t1")
    _record(tmp_path, "20261108T0000", 0.50, thash="t2")
    pk = [r for r in bp.annotate(bp.load_history(tmp_path / "history.jsonl")) if r["domain"] == "pk"]
    assert pk[-1]["verdict"] == "truth changed"


def test_baseline_is_per_model_and_variant(tmp_path):
    _record(tmp_path, "20261101T0000", 0.70, model="a")
    _record(tmp_path, "20261101T0000", 0.50, model="a", variant="naive")
    _record(tmp_path, "20261108T0000", 0.40, model="b")
    ann = bp.annotate(bp.load_history(tmp_path / "history.jsonl"))
    assert {r["verdict"] for r in ann} == {"baseline"}


def test_cleanup_deletes_overlay_and_keeps_reports(tmp_path):
    root = tmp_path / "benchmark" / "periodic"
    bench = root / "20261101T0000" / "einfracz__m1"
    _report(bench, "pk", 0.7)
    (bench / "kb" / "drugs" / "drug_x" / "extracted").mkdir(parents=True)
    (bench / "kb" / "drugs" / "drug_x" / "extracted" / "t.json").write_text("x" * 1000)
    (bench / "drug_x").mkdir()
    (bench / "summary.json").write_text("{}")

    class A:
        out, tag, keep, run_id, history = str(bench.parent), bench.name, "none", "", str(tmp_path / "h.jsonl")
    with patch.object(bp, "PERIODIC_ROOT", root):
        assert bp.cmd_cleanup(A) == 0
    assert not (bench / "kb").exists() and not (bench / "drug_x").exists()
    assert (bench / "regression.json").is_file() and (bench / "summary.json").is_file()


def test_cleanup_refuses_outside_the_periodic_root(tmp_path):
    bench = tmp_path / "elsewhere" / "tag"
    (bench / "kb").mkdir(parents=True)

    class A:
        out, tag, keep, run_id, history = str(bench.parent), "tag", "none", "", str(tmp_path / "h.jsonl")
    with patch.object(bp, "PERIODIC_ROOT", tmp_path / "benchmark" / "periodic"):
        try:
            bp.cmd_cleanup(A)
        except SystemExit:
            pass
        else:
            raise AssertionError("cleanup outside the periodic root must refuse")
    assert (bench / "kb").is_dir()


def test_model_file_and_vision_fallback(tmp_path):
    f = tmp_path / "m.yaml"
    f.write_text(yaml.safe_dump({"vision_fallback": "qwen3.8-27b", "einfraczmodels": [
        {"model": "gemma4", "vision": True}, {"model": "gpt-oss-120b", "vision": False}]}))
    ms = bp.load_models(f)
    assert [(m["model"], m["vision_model"]) for m in ms] == [("gemma4", "gemma4"),
                                                             ("gpt-oss-120b", "qwen3.8-27b")]
    assert [m["model"] for m in bp.load_models(f, only=["gpt-oss-120b"])] == ["gpt-oss-120b"]
    try:
        bp.load_models(f, only=["nope"])
    except SystemExit:
        pass
    else:
        raise AssertionError("an unknown model must be refused")


def test_repo_model_list_is_the_eight_einfracz_models():
    names = [m["model"] for m in bp.load_models()]
    assert names == ["gemma4", "deepseek-v4.1-flash", "glm-5.3-flash", "kimi-k3.1-pro",
                     "gpt-oss-120b", "mistral-medium-3.5", "qwen3.8-27b", "qwen3.8-flash-next"]


def test_pooled_row_sums_the_three_domains_and_recomputes_the_scores(tmp_path):
    bench = tmp_path / "out" / "r1" / "tag_m1"
    for d, (tp, fp, fn, tn) in {"pk": (10, 1, 2, 5), "pd": (4, 2, 1, 3), "pgx": (6, 0, 3, 2)}.items():
        _report(bench, d, 0.5, tp=tp, fp=fp, fn=fn, tn=tn)
    rows, _ = bp.rows_from_reports(bench, run_id="r1", model="m1", vision_model="m1", variant="staged",
                                   tag="t", exit_code=0, date="r1", rev="abc", thash="t1")
    allrow = [r for r in bp.with_pooled(rows) if r["domain"] == "all"][0]
    assert (allrow["TP"], allrow["FP"], allrow["FN"], allrow["TN"]) == (20, 3, 6, 10)
    assert round(allrow["precision"], 4) == round(20 / 23, 4) and round(allrow["recall"], 4) == round(20 / 26, 4)
    assert round(allrow["accuracy"], 4) == round(30 / 39, 4)
    p, r = 20 / 23, 20 / 26
    assert round(allrow["f1"], 6) == round(2 * p * r / (p + r), 6)
    assert allrow["elapsed_s"] == 120.0 and allrow["tok_in"] == 1000
    # the pooled row is also a series with its own baseline
    hist = bp.with_pooled(rows)
    assert bp.series(hist, domain="all")["m1"][0][0] == "r1"


def test_ledger_table_has_the_requested_columns_and_one_row_per_model(tmp_path):
    from pharmacolib.docs import ledger
    _record(tmp_path, "20261101T0000", 0.70)
    _record(tmp_path, "20261101T0000", 0.50, variant="naive")
    _record(tmp_path, "20261101T0000", 0.60, model="m2")
    t = ledger.benchmark_table(tmp_path / "history.jsonl")
    heads = ["model", "TP", "FP", "FN", "TN", "F1", "naive F1", "trend", "time"]
    assert all(f"<th>{h}</th>" in t for h in heads) and "recall" not in t
    assert '<th title="accuracy">acc.</th><th title="precision">prec.</th>' in t
    assert '<th title="input tokens">i.tok.</th><th title="output tokens">o.tok.</th>' in t
    assert "input tokens</th>" not in t and " h</td>" in t and "min" not in t       # one time unit
    assert t.count("<tr><th scope=\"row\">") == 2                  # m1 and m2, one row each
    assert t.index(">m1<") < t.index(">m2<")                        # best staged F1 first
    assert "<b>0.700</b>" in t or "<b>" in t
    assert ledger.benchmark_table(tmp_path / "none.jsonl") == ""


def test_ledger_page_and_the_benchmarks_only_writer(tmp_path):
    from pharmacolib.docs import ledger
    _record(tmp_path, "20261101T0000", 0.70)
    _record(tmp_path, "20261108T0000", 0.60, tp=2)        # far fewer true positives: pooled F1 drops
    h = tmp_path / "history.jsonl"
    page = ledger.benchmark_page(h)
    assert "Naive one-call scholar" in page and "F1 over the runs" in page and "regressed" in page
    assert "20261108" in page and "pooled" in page
    site = tmp_path / "site"
    (site / "ledger").mkdir(parents=True)
    (site / "ledger" / "README.md").write_text(
        "head\n<!-- bench:start -->\nOLD\n<!-- bench:end -->\n\n<details>\n<summary>Ledger definitions</summary>\n")
    assert ledger.write_benchmarks(site, history_path=h) == ["ledger/benchmarks.md", "ledger/README.md"]
    ov = (site / "ledger" / "README.md").read_text()
    assert "OLD" not in ov and "Model benchmark" in ov and "#/ledger/benchmarks" in ov
    assert (site / "ledger" / "benchmarks.md").read_text().startswith("<div class=\"pklg\">")
    assert ledger.write_benchmarks(site, history_path=h) == []        # unchanged: nothing rewritten


def test_dashboard_benchmark_api_and_start_validation(tmp_path):
    from pharmacolib.dashboard.app import create_app
    repo = tmp_path / "repo"
    (repo / "logs").mkdir(parents=True)
    models = tmp_path / "models.yaml"
    models.write_text(yaml.safe_dump({"einfraczmodels": [{"model": "m1", "vision": True}]}))
    _record(tmp_path, "20261101T0000", 0.7)
    app = create_app({"TESTING": True, "REPO_ROOT": repo, "QUEUE_ENABLED": False,
                      "KB_XCHECK_ENABLED": False, "JOB_DB": tmp_path / "jobs.sqlite",
                      "JOB_LOG_DIR": tmp_path / "joblogs",
                      "BENCH_HISTORY": tmp_path / "history.jsonl", "BENCH_MODELS": models})
    c = app.test_client()
    assert c.get("/benchmarks").status_code == 200
    data = c.get("/api/benchmarks").get_json()
    assert data["running"] is None and data["models"][0]["model"] == "m1"
    assert data["series"]["staged:pk"]["f1"]["m1"] == [["20261101T0000", 0.7]]
    assert data["series"]["staged:all"]["f1"]["m1"][0][0] == "20261101T0000"      # the pooled series
    assert c.post("/api/benchmarks/run", json={"slots": 9}).status_code == 400
    assert c.post("/api/benchmarks/run", json={"slots": 1, "models": ["nope"]}).status_code == 400
    with patch("pharmacolib.dashboard.app.subprocess.Popen") as popen:
        r = c.post("/api/benchmarks/run", json={"slots": 2, "models": ["m1"], "keep": "regressed"})
    assert r.status_code == 202
    cmd = popen.call_args.args[0]
    assert cmd[-4:] == ["--slots", "2", "--keep", "regressed"]      # all models: no --models


def test_benchmarks_writer_replaces_a_readme_section_built_before_the_markers(tmp_path):
    from pharmacolib.docs import ledger
    _record(tmp_path, "20261101T0000", 0.70)
    site = tmp_path / "site"
    (site / "ledger").mkdir(parents=True)
    (site / "ledger" / "README.md").write_text(
        "head\n\n### Model benchmark <sub>old · 3 models</sub>\n\nOLD TABLE\n\n<details>\n<summary>Ledger definitions</summary>\n")
    ledger.write_benchmarks(site, history_path=tmp_path / "history.jsonl")
    ov = (site / "ledger" / "README.md").read_text()
    assert "OLD TABLE" not in ov and ov.count("### Model benchmark") == 1 and "<!-- bench:start -->" in ov
    assert ov.rstrip().endswith("<summary>Ledger definitions</summary>")


def test_trend_cell_marks_up_down_same_and_first_run():
    from pharmacolib.docs import ledger
    assert "first run" in ledger.trend_cell([0.8], 0.03) and "first run" in ledger.trend_cell([None, 0.8], 0.03)
    up = ledger.trend_cell([0.70, 0.85], 0.03)
    assert "▲" in up and "<svg" in up and "+0.150" in up
    down = ledger.trend_cell([0.85, 0.70], 0.03)
    assert "▼" in down and 'class="bad"' in down
    same = ledger.trend_cell([0.80, 0.81], 0.03)                  # inside the noise band
    assert "▬" in same and "same" in same


def test_ledger_table_trend_follows_the_runs(tmp_path):
    from pharmacolib.docs import ledger
    _record(tmp_path, "20261101T0000", 0.70, tp=2)
    _record(tmp_path, "20261108T0000", 0.70, tp=10)               # pooled F1 rises
    _record(tmp_path, "20261101T0000", 0.70, model="m2")          # m2 has one run only
    t = ledger.benchmark_table(tmp_path / "history.jsonl")
    m1 = t[t.index(">m1<"):t.index(">m2<")] if t.index(">m1<") < t.index(">m2<") else t[t.index(">m1<"):]
    assert "▲" in m1
    assert "first run" in t[t.index(">m2<"):] or "first run" in t


def test_time_is_hours_and_minutes_everywhere():
    from pharmacolib.docs import ledger
    assert ledger._hh(839) == "0:14 h" and ledger._hh(15788) == "4:23 h" and ledger._hh(60) == "0:01 h"
    assert "—" in ledger._hh(None) and "—" in ledger._hh(0)


def test_record_twice_for_one_run_appends_once_and_uses_the_summary_date(tmp_path, capsys):
    out = tmp_path / "out"
    bench = out / "tag_m1"
    for d in ("pk", "pd", "pgx"):
        _report(bench, d, 0.7)
    (bench / "summary.json").write_text(json.dumps({"generated_at": "2026-11-21T23:41:00"}), encoding="utf-8")
    hist = tmp_path / "history.jsonl"
    argv = ["--history", str(hist), "record", "--run-id", "20261121T2229", "--out", str(out),
            "--model", "m1", "--vision", "m1", "--variant", "staged", "--tag", "tag_m1"]
    assert bp.main(argv) == 0
    n = len(hist.read_text().splitlines())
    assert n == 3
    assert bp.main(argv) == 0                       # the same run, model and variant: nothing new
    assert len(hist.read_text().splitlines()) == n
    assert "already recorded" in capsys.readouterr().out
    assert all(r["date"].startswith("2026-11-21") for r in bp.load_history(hist))
