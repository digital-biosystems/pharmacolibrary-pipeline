# Where this machine keeps the evaluation state, from pharmacolib.paths (source it from the repository root):
#   BENCH_ROOT   the benchmark overlays   (env PHARMACOLIB_BENCHMARK_ROOT, else <knowledgebase>/_eval/benchmark)
#   EVAL_ROOT    all evaluation state     (env PHARMACOLIB_EVAL_ROOT,      else <knowledgebase>/_eval)
EVAL_ROOT="${EVAL_ROOT:-$(python -c 'from pharmacolib import paths; print(paths.eval_root())')}"
BENCH_ROOT="${BENCH_ROOT:-$(python -c 'from pharmacolib import paths; print(paths.benchmark_root())')}"
export EVAL_ROOT BENCH_ROOT
