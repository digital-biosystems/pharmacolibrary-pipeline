# scripts/runs — long scholar/benchmark sweeps

Each script here is a recorded invocation of `pharmacolib.pk.scholar_agent[_set]`
for one drug set (`ddd/`, `dbs/`, `dph/`) or one local/dev configuration (`local/`).
They run for hours, so they all go through `scripts/lib/run_logged.sh`:

```bash
scripts/eval/benchmark-einfracz.sh        # live output in this terminal, logged to ddd-benchmark-einfracz-<model>.log
```

* The run is started with `setsid`, i.e. in its **own session and process group**, so it
  never receives the terminal's `SIGINT` or `SIGHUP`.
* The log is followed with `tail -f --pid=<job>` in the foreground, so you see output as
  it happens and get your prompt back automatically when the run ends.
* **Ctrl-C kills only the `tail`.** The sweep keeps running, and the detach message tells
  you how to get back to it:

```bash
scripts/lib/run_logged.sh --attach ddd-benchmark-qwen.log   # re-follow, from any terminal
kill -TERM -$(cat ddd-benchmark-qwen.log.pid)               # actually stop the run (whole group)
```

**All logs and their `.pid` files live in `logs/`** — a bare name passed to `run_logged`/`detach_self` is placed there (override with `RUN_LOGGED_DIR`), so every `*.log` name below means `logs/<name>`.

Starting a script whose log already has a live job is refused (exit 3) rather than
running two sweeps over the same knowledgebase at once.

| script | log |
| --- | --- |
| every detached script under `runs/<area>/` | **`<area>-<script name>.log`** — `ddd/workflow.sh` → `ddd-workflow.log`, `dbs/refresh.sh` → `dbs-refresh.log` |
| `dg/run-group.sh`, `tg/run-group.sh`, `run-panel.sh` | `scholar-<label>.log` — **not** renamed: `pk.run_state` and `compare-group.py` read the group's log by that name |
| `dg/rerun-all-compare.sh` / `dg/run-queue.sh` / `dg/xcheck-group.sh` | `dg-rerun-all.log` / `dg-queue.log` / `xcheck-<label>.log` |

The log name is the script's own path, so `ls logs/*.log` says which script wrote what and a
second script can never land in the same file. The numbered names (`scholarddd1.log`,
`scholardbs2.log`) are gone — `scholarddd6.log` was written by two different benchmarks and
`scholarddd.log` by four scripts across three panels, which made a log unreadable as soon as
two of them had run. Logs from before the rename that mapped 1:1 were moved to the new name;
the shared ones (`scholarddd.log`, `scholardbs.log`, `scholardph.log`, `scholardse.log`,
`scholarddd1.log`, `scholarddd6.log`, `benchmark-clopidogrel.log`) are left in place as
history.

## Benchmark regression scores

Each `ddd/benchmark-*.sh` ends by scoring **its own run** against the curated ground truth in
`data/truth`, so the accuracy in the log describes the sweep that just finished — not the
canonical knowledgebase, and not whatever `scripts/eval/regtest.sh` last wrote. This works because a
`--benchmark` run writes each backend/model's extraction into its own KB overlay,
`benchmark/{tag}/kb/`; the scorer reads the extraction from there and the truth from the
regression KB. The `ddd` panel (metformin, ibuprofen, amoxicillin, semaglutide, tolvaptan) is
exactly the curated set, so every benchmarked drug is scorable.

To re-report on results that already exist — no pipeline, no LLM, about a second:

```bash
scripts/eval/benchmark-regression-all.sh               # every tag + comparison table
scripts/eval/benchmark-regression-all.sh --by-paper    # every FP/FN parameter
```

Each writes that run's scores to `benchmark/{tag}/regression.json` and compares them with the
tag's accepted baseline, `benchmark/{tag}/regression_baseline.json` — written only by
`--update-baseline`, so a regression cannot quietly rebase itself onto the last run. Exit code:
`0` pass, `1` accuracy dropped below baseline − `--eps`, `2` nothing to score. (`benchmark/` is
gitignored, so both files are local to the machine that ran the sweep.)

Underneath, all of these are `scripts/eval/benchmark-regtest.sh` →
`python -m pharmacolib.evaluation.score_benchmark`, which takes `--tag` / `--backend`+`--model`,
`--drug`, `--tolerance`, `--truth-root` and `--no-save`.

## Periodic e-INFRA model benchmark (trend)

`ddd/benchmark-periodic.sh` benchmarks every model in `data/inputs/einfracz_models.yaml`
(`einfraczmodels`) and keeps the trend. It is started by hand (or from the dashboard's
Benchmarks page); nothing schedules it.

```bash
scripts/eval/benchmark-periodic.sh                     # all models, one at a time
scripts/eval/benchmark-periodic.sh --slots 2           # two models in parallel
scripts/eval/benchmark-periodic.sh --models gemma4,qwen3.8-27b --keep regressed
python -m pharmacolib.evaluation.periodic report    # latest result per model
python -m pharmacolib.evaluation.periodic probe-vision   # which models read images
```

Per model: the naive one-call scholar, then the staged scholar (`--benchmark --force`), both
on the ddd truth papers; both scored in popPK, PD and PGx; one row per model, variant and
domain appended to `data/benchmarks/history.jsonl` (TP/FP/FN/TN, precision, recall, accuracy,
F1, time, tokens in/out, calls, git revision, truth hash) and the per-drug scores to
`history_drugs.jsonl`. The first run of a model is its baseline; a later F1 more than 0.03
from it is `improved` / `regressed`, and a run scored against changed truth is flagged
`truth changed`. Overlays go to `benchmark/periodic/<run>/` and their `kb/` (the copied
`extracted/` evidence, ~0.5 GB a model) is deleted after scoring (`--keep none|regressed|all`);
the PDFs were never copied (symlinks). A model without vision reads table images with
`vision_fallback`. Each model holds one e-INFRA slot lock under `data/runs/.hosts/`, taken
from slot 4 down, so the dg/tg queues keep slots 1–2; `EINFRACZ_CAPACITY` (4) bounds the total.
`BENCH_MIN_FREE_GB` (5) stops a model from starting on a full disk; `BENCH_HISTORY` points a
test run at another history file. The dashboard's **Benchmarks** page shows the trend; the
docs ledger shows one row per model.

**Single-model and queue benchmarks reach the dashboard and the docs too.**
`ddd/benchmark-einfracz.sh` (one model) and `ddd/benchmark-einfracz-all.sh` (the queue) end with
`ddd/benchmark-record.sh`: it scores the overlay in PD and PGx, appends the rows (variant `staged`,
all four domains incl. the pooled one) to `data/benchmarks/history.jsonl`, and rewrites
`ledger/benchmarks.md` plus the benchmark section of `ledger/README.md` in the docs repository
(`pk.docs.ledger --benchmarks`, seconds). The queue's models share one run id and the docs are written
once at its end. Nothing is committed or pushed. A run/model/variant already in the history is not
appended again. Use it by hand for an overlay that is already finished:
`scripts/eval/benchmark-record.sh --all --run-id 20261121T2229` (every model with an overlay) or
`--model M`, `--docs-only`, `--no-docs`; `BENCH_RECORD=0` makes the two benchmark scripts skip the step.
The row's `git_rev` is the commit at recording time.

## Adding a script

Copy the boilerplate — `detach_self` is the only line that matters:

```bash
#!/usr/bin/env bash
set -euo pipefail

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self myrun.log "$@"

python -m pharmacolib.pk.scholar_agent_set --source ddd ...
```

Do **not** redirect the individual commands to the log any more — everything the script
writes to stdout/stderr is the log. `detach_self` re-executes the whole script as the
detached job, so multi-command and looping scripts survive a Ctrl-C mid-way.

For cron/CI, set `RUN_LOGGED_FOLLOW=0`: no tail, blocks until the run finishes and exits
with the run's exit code (this is also the automatic behaviour when stdout is not a TTY).

## Cross-check (two models) over a group that already ran

The scholar's cross-check re-reads every extracted paper with a second model of a DIFFERENT
family — `scholarv2.secondary_for`: a qwen primary is checked by `gpt-oss:120b`, a gpt-oss
primary by `qwen3.8:27b-mtp-q8_0` — and marks each record `confirmed` / `unconfirmed` (the
first extraction always stays authoritative). It is ON by default and forced OFF for
`--benchmark`, which measures one model.

A group that ran with `--no-xcheck` can get the verdicts without re-extracting anything:

```bash
scripts/runs/dg/xcheck-group.sh dg-A07E                 # pk+pd+pgx, claims a host like a group run
scripts/runs/dg/xcheck-group.sh dg-A07E --domains pk    # popPK only — the cheapest pass
for g in dg-A07A-1 dg-A07A-2 dg-A07B dg-A07D dg-A07E; do scripts/runs/dg/xcheck-group.sh "$g"; done
python -m pharmacolib.pk.crosscheck --drug tolvaptan --domains pk,pd   # one drug, inline
```

It reads the papers named by `_interpretv2` / `_interpretpd` / `_interpretpgx` and re-runs
only screen → transcribe → interpret for those, into `__xcheck`-suffixed caches, so the cost
is the LLM half of one pass over the accepted papers — not a second full group run.
