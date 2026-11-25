# Evaluation: truth, regression gate and benchmarks

One package scores an extraction against the curated ground truth. Two modes share the same truth,
the same papers and the same scorers:

* the **regression gate** replays frozen stage caches offline (no LLM, no PubMed) and fails when the
  accuracy of the deterministic stages drops: `python -m pharmacolib.evaluation.regression --deterministic`;
* the **benchmarks** run a model live over the truth papers into its own KB overlay and score that:
  `scripts/eval/benchmark-einfracz.sh`, `benchmark-periodic.sh`, `benchmark-naive.sh`, `benchmark-pdv3.sh`,
  `benchmark-pkv3.sh`.

## Layout
```
data/truth/                               # tracked: authored, the only evaluation data in git
  drugs/drug_{slug}/papers/_truth_{pk,pd,pgx}.yaml   # curated ground truth
  curated.yaml                            # drug → the papers that carry truth

pharmacolib/evaluation/
  truth.py                                # where truth lives, which papers it names (was pk.compare_truth)
  score_pk.py score_pd.py score_pgx.py    # the three scorers (were pk.eval_truth, eval_truth_pd, eval_truth_pgx)
  score_benchmark.py                      # score a benchmark tag (was pk.eval_benchmark)
  regression.py                           # the gate (was test/regression/run_regression.py)
  build_test_kb.py                        # build the frozen test KB from the real knowledgebase
  add_curate.py curate_registry.py        # add a curated paper to the truth
  naive.py periodic.py                    # the one-call baseline and the periodic model sweep
  diff_stages.py make_ground_truth.py table_reader_diff.py

scripts/eval/                             # launchers: benchmark-*.sh, regtest*.sh, buildkb.sh, addcurate.sh, …
test/test_regression.py                   # pytest wrapper of the gate (skips without a built test KB)

<knowledgebase>/_eval/                    # local, never tracked (paper content, model output, 4+ GB)
  regression/                             # the frozen test KB + baseline_scores.yaml
  benchmark/<tag>/kb/…                    # one overlay per backend/model, scored like a KB; periodic/
  scratch/                                # --compare-fixtures and live regression re-derivations
```
`paths.eval_root()` (env `PHARMACOLIB_EVAL_ROOT`), `paths.regression_kb_root()` (`PHARMACOLIB_REGRESSION_KB`),
`paths.benchmark_root()` (`PHARMACOLIB_BENCHMARK_ROOT`) and `paths.TRUTH_ROOT` name them; shell scripts
source `scripts/lib/eval_paths.sh` for `$BENCH_ROOT`.

The test KB holds paper content, so none of it is tracked: build it with
`python -m pharmacolib.evaluation.build_test_kb`, then freeze its scores once with
`python -m pharmacolib.evaluation.regression --deterministic --update-baseline`. Without a built and frozen
test KB `pytest test/test_regression.py` **skips** (the runner exits 5); a drug whose truth papers have no
parsed full text is not scored. Rebuilding copies the live caches, so the scores change: freeze again.

The curated truth is found through `evaluation.truth.CANONICAL_TRUTH_ROOT` (`data/truth`), whatever
KB root a run uses, so `truth_path()` finds `papers/_truth_pk.yaml` automatically. A production KB run has no
such file → eval is a no-op.

## Run
```bash
# offline, deterministic CI gate — reuse frozen caches, interpret with NO LLM, then eval
python -m pharmacolib.evaluation.regression --deterministic

# full LIVE pipeline WITH the LLM (screen→…→interpret→validate + PD/PGx), then eval
python -m pharmacolib.evaluation.regression --backend ollama --model qwen3.6:27b-q8_0

# accept new expected scores (after an intended behaviour change)
python -m pharmacolib.evaluation.regression --deterministic --update-baseline
```
`pytest test/test_regression.py` runs the deterministic gate and fails if accuracy drops below
`baseline − eps`.

## Are the frozen caches still re-derivable?
`_truth_pk.yaml` is the only AUTHORED file here; `_screenv2/_locatev2/_transcribev2` are frozen
pipeline OUTPUT that the deterministic mode replays as INPUT. That makes them fixtures, not truth —
and it means the gate cannot see a regression in the stages that produce them. It replays the
frozen copy and keeps reporting the same score.

`--compare-fixtures` closes that blind spot. It copies this KB to a gitignored scratch root minus
the LLM caches, re-derives them with a LIVE run (the tracked fixtures are never written), and
reports the per-stage diff plus three scores that attribute any drop to a stage:

```bash
python -m pharmacolib.evaluation.regression --compare-fixtures \
    --backend ollama --model qwen3.6:27b-q8_0 --no-fallback
```
```
A  fixture transcribe + deterministic interpret   <- what scripts/eval/regtest.sh reports
B  fresh   transcribe + deterministic interpret   <- A->B is the transcribe stage
C  fresh   transcribe + live          interpret   <- B->C is the interpret stage
```
B < A means the pipeline no longer reproduces its own fixture, and the run says so explicitly.
Known case: `semaglutide/Carlsson_2018` is frozen at 92 transcribe records while the pipeline now
yields 15, so the gate reports 1.000 for a paper the live pipeline scores 0.406 on.

Compare any two KB roots the same way (two benchmark tags, or a tag vs these fixtures):
```bash
python -m pharmacolib.evaluation.diff_stages --a data/truth \
    --b benchmark/{tag}/kb --common-papers --score
```
It compares stage DECISIONS, not file text: a fresh run of the same model differed in 18 of 88
transcribe records for `tolvaptan/Van_2013` while scoring identically, so a raw YAML diff is mostly
noise. The invariant view reports that drug as unchanged.

## Score a benchmark run against this truth
The curated truth here is also what benchmark sweeps are scored against. A `--benchmark` run
writes its extraction to `benchmark/{tag}/kb/`, so the two roots are given separately — the
extraction from the overlay, the truth from this KB:
```bash
scripts/eval/benchmark-regtest.sh --backend ollama --model qwen3.6:27b-q8_0
python -m pharmacolib.evaluation.score_benchmark --tag ollama__gpt_oss_120b --by-paper
python -m pharmacolib.evaluation.score_pk --kb-root benchmark/{tag}/kb --truth-root data/truth
```
The `ddd` benchmark panel is exactly the drugs curated here, so a `--source ddd` sweep is fully
scorable. Note `run_regression.py` runs the pipeline and scores the *current* code; the benchmark
scorer never runs anything — it scores results a sweep already produced.

## Add a drug
1. Add `slug: [stems]` to `CURATED` in `build_test_kb.py`.
2. `python -m pharmacolib.evaluation.build_test_kb {slug}` (copies the selected papers' artifacts).
3. Curate `kb/drugs/drug_{slug}/papers/_truth_pk.yaml` (scaffold with
   `python -m pharmacolib.evaluation.truth --scaffold --drug {slug}` under the KB root).
4. `run_regression.py --deterministic --update-baseline` to record the baseline.

PDFs are gitignored (`*.pdf`); the tracked TEI/table-JSON/caches let the deterministic mode run with
no PDFs and no network. Regenerate PDFs locally via the normal download step if a LIVE run needs them.
