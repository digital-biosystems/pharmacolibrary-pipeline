# Local pipeline dashboard

The dashboard shows the current extraction ledger, `dg-*` group status and existing logs. It can
also queue, start or gracefully stop approved script invocations within resource capacity. It does
not reimplement the pipeline: it calls `scripts/runs/dg/run-group.sh`,
`scripts/runs/dg/xcheck-group.sh` or `scripts/agents/orchestrate.sh` with validated arguments.
Those same scripts remain independently runnable by hand.

## Run

Install the project requirements, then start from the repository root:

```bash
source ~/venv/bin/activate
pip install -r requirements.txt
scripts/start_dashboard.sh
```

Open <http://127.0.0.1:8765>. The launcher follows the service log; press Ctrl-C to detach
without stopping it. Use `scripts/start_dashboard.sh status`, `attach` or `stop` to manage it.
The dashboard binds only to localhost by default. Set `PHARMACOLIB_DASHBOARD_HOST` and
`PHARMACOLIB_DASHBOARD_PORT` to override the bind address and port.

The Extraction ledger link opens the existing generated Docsify page at `/published/#/ledger`;
the generated documentation site is served read-only from the active docs output path
(`PHARMACOLIB_DOCS_DIR`, default `../pharmacolibrary-docs`). This reuses the site's ledger,
drug-page links and component bundles without recalculating KB statistics on each dashboard
visit. Refresh the site through the normal pipeline docs build when it needs updating. The group
list is read from `data/inputs/drug_groups.yaml` and status comes from `data/runs/` via
`pk.run_state`.

The group table reports cross-check state separately for popPK, PD and PGx. It uses the latest
`xcheck-<group>.log` attempt (including its `--domains` selection), or in-pipeline scholar log
markers, and shows `done`, `running`, `interrupted`, `partial`, `not done` or `n/a` for each
domain. Group rows include both `data/inputs/drug_groups.yaml` (the ATC partition) and
`data/inputs/drug_groups_rerun.yaml` (ad-hoc rerun sets such as `dg-RX-OA-*`); the table labels
which registry each group comes from.

## Job scheduling

The form supports:

- a full `dg-*` group workflow (scholar → engineer → reviewer),
- a cross-check of an existing group (selected popPK, PD and/or PGx domains), or
- the single-drug workflow (scholar → engineer → FMU payloads → reviewer → docs), or
- **one uploaded paper PDF** for a named drug: popPK, PD and PGx are extracted from that paper
  alone, then the drug's engineer, FMU payloads, reviewer and docs run as in the single-drug
  workflow.

### Paper scan page (`/scan`)

A three-step form for one paper of one drug:

1. **Drug**: a name or slug, with suggestions from the drug folders (`GET /api/drugs?q=`).
2. **Paper**: one of three sources, each with an optional DOI/PMID that names the paper:
   - a **PDF upload**;
   - a **link**: a DOI, a PMID, a PubMed or doi.org URL, a PDF URL or an article page.
     `import_manual --link` downloads the full text where an open source has it (the normal
     downloader), else keeps the abstract, and the records are then stamped abstract-only;
   - **pasted text**, either the full text (written to `papers/{stem}_abstract.txt`, read as
     the paper's plain text with no tables or figures) or the abstract only (stored as the
     metadata abstract).
3. **Run on**: e-INFRA CZ or Ollama Cloud, showing free slots, plus an LLM model from that
   endpoint's catalog (`/models`, `/api/tags`, cached for 10 minutes). The job is pinned to
   that resource and model; table images are still read by the profile's vision model.

`POST /api/scan` queues a `paper` job. The worker runs
`orchestrate.sh DRUG --backend … --model MODEL --import-pdf|--import-link|--import-text …`,
which imports the paper under the drug lock and runs the scholar on that paper alone. The page
lists recent paper scans with their status and log tail.

### Paper upload

Choose **Upload a paper PDF**, name the drug, pick the PDF (at most 64 MB) and, when the PDF
text prints neither, give its DOI or PMID. `POST /api/jobs/paper` (multipart: `file`, `drug`,
`resource_id`, optional `identifier`, `xcheck`, `allow_pool`) checks that the file starts with
`%PDF-`, stores it as `uploads/<uuid>.pdf` next to the job database (mode 600) and queues a
`paper` job. When the job starts, the worker runs
`scripts/agents/orchestrate.sh DRUG … --import-pdf FILE --import-name NAME [--import-id ID]`.
Under the drug lock, `literature.import_manual --pdf --drug` files the PDF in the drug's
`papers/`:

- it identifies the paper by the given DOI/PMID, else a DOI/PMID printed in the text, else a
  PubMed title match, else a title of one of the drug's own papers printed as one phrase in the
  first page;
- a paper the drug already lists keeps its stem and metadata, and its PDF is replaced;
- a new paper is filed as `{FirstAuthor}_{Year}` (`pdf_source: manual`, in the `type: manual`
  query block). An unidentified paper is filed under its upload file name without metadata,
  and the log warns about it.

The scholar then runs `--paper STEM`: no PubMed query, no download and no other paper.
The upload stays in `uploads/` after the job, so it can be re-run.

Each ATC-group row also has compact selectors for the full pipeline, popPK, PD, PGx or
all-domain cross-check, plus its resource selector and **Add job** button. The row shortcut adds
the selected group workflow to the same dashboard job list and dispatches it through the same
validated wrappers as the larger scheduling form.

The scheduled command is selected by the job type. Users cannot enter commands or arbitrary
arguments. Full group runs resume cached work; this MVP does not expose `--force` or paper refresh
options. Single-drug review is deterministic (`--review-backend none`); the optional scholar
cross-check is an explicit checkbox.

Jobs, stop status and log paths are recorded in SQLite outside Git at
`~/.local/share/pharmacolibrary/dashboard/jobs.sqlite3` (override with
`PHARMACOLIB_DASHBOARD_DB`). Per-job logs are next to the database under `logs/`, or at
`PHARMACOLIB_DASHBOARD_LOG_DIR`. Job history survives an app restart. Stop sends SIGTERM to the
worker; it forwards the request to the script process group, waits up to 45 seconds, then uses
SIGKILL only if the script did not stop.

Per-drug filesystem locks prevent two dashboard jobs, or a dashboard job and the wrapped manual
scripts, from writing the same drug concurrently. Each resource profile has a `capacity`
(default 1 for a private Ollama worker, 2 for Ollama Cloud/OpenAI, 4 for e-INFRA CZ). The dashboard shows
running/claimed jobs, capacity and remaining free slots. Dashboard jobs never exceed that
capacity: if no eligible slot is free, the job remains **queued**, without holding a drug or
resource lease. Manual wrappers use the same resource-slot locks; existing manual overflow
claims count against dashboard capacity. The manual `DG_ALLOW_RESOURCE_OVERLAP=1` override
is not available through the dashboard.

### Persistent queue and compatible endpoint pool

- The server dispatcher checks slots **every 60 seconds**, immediately when a job is added,
  and after a queued job is cancelled. It runs without an open browser. Set
  `PHARMACOLIB_DASHBOARD_QUEUE_INTERVAL` to change the interval in seconds.
- Queued jobs survive restarts in the existing SQLite registry. The selected resource is
  a **preference**, tried first; the job table records the assigned endpoint/model and keeps
  the original preference visible. Jobs are dispatched oldest-first. A blocked job does not
  prevent unrelated drugs from running, but later jobs on the same drugs cannot overtake it.
- **Qwen 3.8 27B / GPT-OSS 120B** jobs can use the pool of enabled private Ollama endpoints
  and e-INFRA CZ. Provider model names are translated (`qwen3.8:27b-mtp-q8_0` ↔
  `qwen3.8-27b`, `gpt-oss:120b` ↔ `gpt-oss-120b`), and the actual model tag is recorded.
  Other model families/providers remain pinned. Running jobs are never migrated mid-run.
- Every pool endpoint is checked through its read-only model catalog (`/api/tags` or
  `/models`). Unreachable endpoints are temporarily disabled in the selector and excluded
  from dispatch; they are rechecked each minute and automatically restored when reachable.
  Explicit `enabled: false` and missing credentials are respected. A candidate must offer
  all models the workflow actually needs, including vision and any second reader.
- Uncheck **Allow compatible worker/e-INFRA pool** to pin a job to the selected endpoint.
  Pooling can send paper text to the external e-INFRA API even when a private worker was selected;
  the UI asks for confirmation before scheduling such a job. API clients can send
  `allow_pool: false` to pin their job.
- Queued jobs have a **Cancel** action and queue position. Cancelling a queued job does not
  signal any process; stopping a running job retains the existing graceful-stop behavior.
- Drug locks, manual pipeline runs and concurrent dashboard reservations are checked before
  dispatch. If a manual wrapper wins a filesystem slot during launch, the dashboard worker
  waits for that slot rather than using an overflow slot or failing immediately.

For WSGI deployments, the dispatcher starts with `create_app`; a filesystem dispatcher
lock and transactional SQLite reservations prevent duplicate dispatch across workers.
`QUEUE_ENABLED=False` disables background dispatch for tests/embedded read-only deployments.

### Benchmarks page (`/benchmarks`)

The periodic e-INFRA model benchmark (`scripts/eval/benchmark-periodic.sh`, see
`scripts/runs/README.md`): the latest result per model for the staged or naive scholar and
popPK, PD or PGx (TP/FP/FN/TN, precision, recall, accuracy, F1, change since the previous run,
baseline F1 and verdict, time, tokens, calls), a trend chart per metric with a marker where the
curated truth changed, F1 against tokens, and the run list. The form starts the script with the
chosen models, slots (1–4) and overlay retention; a second start while one runs is refused
(409). Data: `GET /api/benchmarks`, read from `data/benchmarks/history.jsonl` on every request.
Runs started outside the form (`benchmark-einfracz.sh`, `benchmark-einfracz-all.sh`) appear here too:
they end with `scripts/eval/benchmark-record.sh`, which appends their scores to that file
(`scripts/runs/README.md`).

## Resources and credentials

The built-in selector offers e-INFRA CZ, public Ollama Cloud and OpenAI, in that order.
Define each private Ollama worker in your user configuration; a profile that previously
just enabled a built-in worker now needs its own `provider`, `endpoint` and `model`:

```yaml
resources:
  - id: ollama-worker
    provider: ollama
    endpoint: http://example.invalid:11434 # replace in your private file
    model: qwen3.8:27b-mtp-q8_0
    allow_pool: false # true opts into routing to compatible workers, including e-INFRA CZ
    enabled: true
```

The e-INFRA and OpenAI profiles use the models documented in this
checkout; Ollama Cloud defaults to the model used by the existing cloud benchmark script. A
local profile file overlays built-ins by ID, so add a custom profile without losing standard
choices; set `enabled: false` on a built-in profile to disable it. Copy
`resources.example.yaml` to `~/.config/pharmacolibrary/dashboard/resources.yaml` (or set
`PHARMACOLIB_DASHBOARD_RESOURCES`) to customize endpoints/models or add local Ollama and other
OpenAI-compatible resources. A custom OpenAI-compatible endpoint uses provider `openai` and its
`endpoint` becomes `OPENAI_BASE_URL`.

API keys are **not** stored in the profile or job database. Environment variables take
precedence; the pipeline also reads these private files under `~/.config/pharmacolibrary/`:

| Provider | Default key file | Environment variable |
|---|---|---|
| OpenAI / OpenAI-compatible | `openai_api_key` | `OPENAI_API_KEY` |
| e-INFRA CZ | `einfracz_api_key` | `EINFRACZ_API_KEY` |
| Ollama Cloud | `ollama_api_key` | `OLLAMA_API_KEY` |
| Anthropic | `anthropic_api_key` | `ANTHROPIC_API_KEY` |

The corresponding `*_API_KEY_FILE` environment variable can override a default path where the
pipeline supports it. A profile can set `credential_env` to map a separate environment variable
for another OpenAI-compatible service; the dashboard passes that value to the expected provider
variable only in the child process. Keep key files outside Git and restrict permissions (for
example, `chmod 600 ~/.config/pharmacolibrary/{openai_api_key,einfracz_api_key,ollama_api_key}`).
A resource without its required credential appears unavailable in the selector.

Ollama Cloud uses the compatibility settings documented by
the Ollama Cloud benchmark settings (schema in prompt, low thinking level). Its default
profile disables in-run cross-check because model availability varies by account; customize the
profile with a known second-reader model to enable it. The e-INFRA profile selects `gpt-oss-120b`
as its second reader. OpenAI starts without in-run cross-check by default; configure `xcheck_model`
if a compatible second reader is desired. Dashboard `capacity` is a hard limit from 1 to 64.
If a TLS-inspecting corporate proxy breaks Ollama Cloud
certificate validation, `insecure_ssl: true` is available as an explicit profile opt-in; it skips
certificate verification, so use it only if you accept that risk.

`dbs-summary` and its `dbs-shared.js` runtime are loaded from the reusable component build. The
default component directory is `../dbs-components/dist`; set
`PHARMACOLIB_DBS_COMPONENTS_DIR` to another built `dist/` directory if needed. The existing
`dbs-table` component is a fixed DT4PH metrics table, so this dashboard uses normal HTML tables
for dynamic run/log data rather than misusing that component.

## Paths and status

- Log directories are discovered from `RUN_LOGGED_DIR`, then the repository's `logs/` and root
  directories. This accommodates existing runs started with different log directory settings.
- The log viewer only accepts recognized job-log basenames and returns a bounded text tail. It
  does not accept arbitrary filesystem paths.
- `PHARMACOLIB_DASHBOARD_TOKEN` enables HTTP Basic authentication (use any username and this
  token as the password). A non-local `--host` is refused unless a token is set. For team use,
  put the app behind an authenticated TLS reverse proxy; do not expose Flask's development server
  directly to an untrusted network.
- `--host` and `--port` configure the local Flask server, for example:

  ```bash
  PHARMACOLIB_DASHBOARD_TOKEN='set-a-private-token' \
    python -m pharmacolib.dashboard --host 0.0.0.0 --port 8765
  ```

The group table refreshes every 15 seconds. Select a log to view its latest bounded tail.
