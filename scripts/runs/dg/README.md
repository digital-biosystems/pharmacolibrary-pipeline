# `dg-*` group runs

One script per ATC group from `data/inputs/drug_groups.yaml` — ~13 drugs, about six hours,
independent of every other group. A failure costs one group, not a corpus run. By default, one
group at a time uses each resource; optional slot capacity and parallel override are described below.

```bash
scripts/runs/dg/dg-C09A.sh                 # start one group (detached; Ctrl-C detaches, job lives)
scripts/runs/dg/dg-C09A.sh --force         # extra args pass through to scholar_agent_set
DG_OLLAMA_URL=http://example.invalid scripts/runs/dg/dg-J01C-2.sh
scripts/lib/run_logged.sh --attach scholar-dg-C09A.log      # re-attach later
kill -TERM -"$(cat logs/scholar-dg-C09A.log.pid)"                # stop it
```

`run-group.sh` holds the logic; the 397 `dg-*.sh` files are one `exec` line each and exist so a
group can be started, spotted in `ps` and re-attached **by name**. Regenerate them after a
registry rebuild — stale wrappers are deleted, so a dropped label cannot keep running:

```bash
python -m pharmacolib.drug_groups --build --emit-scripts
```

The wrappers acquire per-drug leases under `data/runs/.job-locks/` and numbered Ollama/API
resource slots under `data/runs/.hosts/`. This also applies when `DG_OLLAMA_URL` pins a host, and
to `xcheck-group.sh` and `scripts/agents/orchestrate.sh`, so manual wrapper invocations and
dashboard-launched scripts share the same accounting. Set `DG_RESOURCE_SLOTS=N` to configure
normal concurrency for one resource. If all slots are occupied, a dashboard user can confirm a
parallel run; manually, `DG_ALLOW_RESOURCE_OVERLAP=1` claims an overflow slot. Parallel use can
queue at the provider, slow jobs or increase memory/rate-limit risk. These lock directories are
local runtime state and are gitignored.

Ollama defaults: `DG_MODEL=qwen3.8:27b-mtp-q8_0`, `DG_VISION_MODEL=$DG_MODEL`, and
`OLLAMA_HOST` (loopback when unset). Set `DG_OLLAMA_URL` to pin a host or `DG_HOSTS`
to configure the pool. Runs use `--no-fallback` (a dropped host is polled,
never silently swapped for another model), `--no-xcheck`, `PUBLISHER_DIRECT=1`.

Log per group: `scholar-dg-<label>.log` in `logs/`.

**Running several at once:** give each its own host, or they will queue on one GPU and the
six-hour estimate becomes six hours times the number of concurrent groups.

## Pre-flight and the queue's policy

`run-group.sh` checks two things before claiming a host: GROBID (started via
`scripts/run_grobid.sh` if `localhost:8070` does not answer; `DG_SKIP_GROBID=1` skips,
`DG_GROBID_URL` overrides) and free memory (refuses below `DG_MIN_AVAIL_MB`, default 4096 —
two scholars plus Neo4j have OOM-killed a group mid-drug). The PDF extractor itself waits up
to `PK_GROBID_WAIT_SECONDS` (90) for GROBID before falling back to pdfplumber, which loses
tables.

`run-queue.sh --start-at X` now queues every *interrupted* group first, wherever it sits in
the registry (`--no-resume` to disable), skips a `failing` group — interrupted ≥3 times without
completing a drug (`--include-failing` to retry it), and re-queues once, at the end, a group
that refused to start (memory, no free host). `run_state` reports `failing` as its own state.

Each group's last log line is `ISSUES: screen_no_text=… fallback_query_cut=… vision_parse_failed=…
grobid_fallback=… proceedings_skipped=…` — the counts that used to need a grep.
`PK_SCREEN_MIN_CHARS` (400) is the text floor below which a paper is filed `no_text` without
a model call.
