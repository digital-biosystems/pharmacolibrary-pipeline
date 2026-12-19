# Pharmacolibrary pipeline

A pharmaceutical knowledge base and PK/PD/PGx modelling system. It builds a per-drug
knowledge base from authoritative drug databases, enriches it with literature from PubMed and
Europe PMC, extracts structured parameters from those papers with LLMs, and exposes the result
through derived views, a docs site and a Neo4j graph.

**This repository is the pipeline.** The Modelica library the models are built against lives
in its own repository (`Pharmacolibrary`); nothing here carries a copy of it.

## What it does

```
build_kb  →  fetch literature  →  download full text  →  extract  →  engineer  →  export
```

Extraction runs as a staged agent per domain — `retrieve → relevance → screen → locate →
transcribe → interpret → validate` — in three domains that share that spine:

| domain | question | module |
|---|---|---|
| **popPK** | what compartmental/population PK model does this paper fit? | `pk/scholarv2.py` |
| **PD** | what exposure- or dose-response relationship does it report? | `pk/scholarpd.py` |
| **PGx** | how does a gene variant change PK or PD? | `pk/scholarpgx.py` |

Parameters are linked to a controlled ontology (Q-codes in
`data/inputs/pk_ontology/pk_parameters.csv`; biomarkers in `pd_endpoints.csv`), so an
extracted value carries a stable identity rather than the paper's wording alone. The ontology
is derived from the MIT-licensed PK ontology of Vicky Smith (see `data/inputs/pk_ontology/LICENSE`).

The same machinery runs over **toxins** (T3DB) in a *toxin modality*: identical stages, a
different question — harmful rather than therapeutic exposure. The wording and the PubMed
topics swap via `config/prompts.yaml`; the code does not fork.

## Layout

| path | what |
|---|---|
| `pharmacolib/` | the pipeline package — run steps as `python -m pharmacolib.<module>` |
| `knowledgebase/` | the canonical store (gitignored): `drugs/`, `drugs_non_atc/`, `toxins/`, plus derived views |
| `knowledgebase/inputs/` | shared bulk downloads: DrugBank, EMA, ClinPGx, T3DB, PubChem and anatomogram sources |
| `data/inputs/` | tracked ontologies, panel definitions and groups (WHO ATC snapshots from `pharmacolib.inputs.who_atc` are regenerated, not tracked) |
| `data/runs/` | per-checkout run summaries, scheduler state and the hosts behind a Cloudflare check, all ignored by Git |
| `scripts/runs/dg/` | group runs: `dg.sh <group>` starts one drug (`dg-*`) or toxin (`tg-*`) group, `dg.sh --list` lists them |
| `data/truth/`, `pharmacolib/evaluation/`, `scripts/eval/` | curated ground truth, scorers, the regression gate and the benchmark launchers |
| `docs/` | docsify site rendered deterministically from the KB |

Every step is a module run as `python -m pharmacolib.<module>`; `--help` and the module
docstring describe it. Longer notes: [`data/README.md`](data/README.md) (inputs and the
knowledgebase layout), [`docs/README.md`](docs/README.md) (the docs site),
[`pharmacolib/evaluation/README.md`](pharmacolib/evaluation/README.md) (regression and
benchmarks), [`scripts/runs/README.md`](scripts/runs/README.md) (run groups) and
[`pharmacolib/dashboard/README.md`](pharmacolib/dashboard/README.md).

### Private endpoints and credentials

Set service addresses in your environment or keep them outside the checkout under
`~/.config/pharmacolibrary/`. Public service defaults and loopback examples are safe to share;
private addresses and credentials are not.

| Setting | Environment | User config file |
|---|---|---|
| Default Ollama endpoint | `OLLAMA_HOST` | `ollama_host` |
| Local Ollama backend and fallback | `PK_LOCAL_OLLAMA_URL` | `local_ollama_url` |
| GROBID | `GROBID_URL` | `grobid_url` |
| OpenAI / e-INFRA CZ endpoint override | `OPENAI_BASE_URL` / `EINFRACZ_BASE_URL` | `openai_base_url` / `einfracz_base_url` |
| OpenAI / e-INFRA CZ key | `OPENAI_API_KEY` / `EINFRACZ_API_KEY` | `openai_api_key` / `einfracz_api_key` |
| Ollama Cloud / Anthropic key | `OLLAMA_API_KEY` / `ANTHROPIC_API_KEY` | `ollama_api_key` / `anthropic_api_key` |

Python uses the environment first, then a one-value file; append `_FILE` to a variable
to override its file path. Bash runners use environment variables. For group runs, use
`DG_OLLAMA_URL` to pin a worker or `DG_HOSTS` with one `URL|MODEL` entry per line to set
the pool. For the dashboard, configure private workers in its
[user resource file](pharmacolib/dashboard/README.md#resources-and-credentials).

Before committing, clear notebook outputs and run `python scripts/ops/check-public-tree.py --staged`.
CI checks tracked files for common credential patterns, internal endpoints, and notebook output.
That check does not scan Git history or replace a full secret audit.

### External knowledgebase location

The KB may live outside this repository. Set its root in the untracked project-local
file `pharmacolibrary.local.json`:

```json
{
  "knowledgebase": "/path/to/external/knowledgebase"
}
```

The root must contain `drugs/`, `drugs_non_atc/` and/or `toxins/`. Paths with spaces are
supported; relative settings resolve against this repository. `PHARMACOLIB_KB_ROOT`
overrides the local file (including for benchmark overlays). Without either setting,
the default remains this repository's `knowledgebase/`. Shared path constants select
the configured location at process startup; dynamic readers and docs functions use
`paths.kb_root()`. An explicit docs `--kb-dir` overrides the default for that invocation.
Setting the location does not copy or regenerate KB or documentation files.

### Shared source datasets

Bulk downloads live under `paths.raw_inputs_root()` (default: `<active KB>/inputs/`),
not in Git. See [data/README.md](data/README.md) for the layout, download sources,
licensing and migration from older checkouts.

You can symlink `knowledgebase/inputs/` to an external shared directory, or set:

```bash
export PHARMACOLIB_INPUTS_ROOT="/path/to/shared/knowledgebase/inputs"
```

The override takes precedence over the KB location and supports spaces and relative
paths (relative to this repository). Use it alongside `PHARMACOLIB_KB_ROOT` when
a benchmark overlay should reuse the main KB's source datasets. These files are
shared data, not credentials; share licensed sources only as their terms permit.

### About sections without DrugBank prose

Drug pages preserve existing `drug_about` summaries with their model/source labels.
Without a summary, the renderer falls back to attributed DrugBank descriptions/indications
(DrugBank's licence, which does not allow redistribution: local build only, never in the public
build), then to the first paragraph of a cached Wikipedia introduction or a cached
English Wikidata description. Wiki passages include source links and attribution
(Wikipedia: CC BY-SA 4.0; Wikidata: CC0). No network requests or LLM calls run during rendering.

Once the KB is connected, explicitly map a drug to its article/entity using `wikipedia`
(an English article title or HTTPS URL) and/or `wikidata_id` (a Q-ID) in its manifest.
The same fields inside `external_ids`, including DrugBank's imported Wikipedia reference,
are supported. The enrichment command follows only these identifiers and Wikidata's
English sitelinks; it never guesses an article from the drug's name.

```bash
# Populate sources/wikipedia.yaml and/or sources/wikidata.yaml, then rebuild:
python -m pharmacolib.inputs.wiki_about arketamine
python -m pharmacolib.docs.build arketamine --docs-dir ../pharmacolibrary-docs

# Alternatively, populate fallback caches for all non-ATC drug manifests:
python -m pharmacolib.inputs.wiki_about --non-atc
```

Existing caches are reused; `--force` refreshes them. DrugBank text is never overwritten.
Wikipedia caches hold `title`, `requested_title` (for redirects), `extract`, `revision_id`,
`wikidata_id`, `url`, `license` and `retrieved_at`. Wikidata caches hold `id`/`qid`, `description`,
`wikipedia_title`, `url`, `license` and `retrieved_at`. These are plain-text source snapshots,
not generated summaries. With only a valid reference but no cached text, “About” shows
the source links and notes that the introduction has not been cached. Missing references
leave the section absent. Disambiguation pages and conflicting entity IDs are rejected.
The summary pipeline's existing `qid` caches are supported; enrichment retains structured
facts for the same entity rather than replacing them with a description-only snapshot.

## Current state

The corpus is processed in **run groups** — ATC level-3 territories (`dg-*`, 397 defined) and
T3DB category chunks (`tg-*`, 125 defined) — each a few hours of work that can run
independently and in parallel.

| | |
|---|---|
| knowledge base | 5,182 ATC drugs · 18,506 non-ATC · 3,575 toxins |
| groups finished | 26 of 397 `dg-*` |
| drugs processed | 239, over ~68 h of extraction |
| records extracted | **163 popPK · 491 PD · 55 PGx** |

Toxin extraction is newly working and not yet trustworthy: the first groups produced records
whose driver compound was a *different molecule*, so a substance-identity gate now routes an
unmatched driver to review instead of counting it. There is no curated toxicological ground
truth yet, so toxin yields should be read as provisional.

### `ddd` — the ground-truth panel

Seven drugs carrying hand-authored truth in `data/truth`, scored by
`pharmacolib/evaluation/regression.py`. This is the panel the pipeline is measured on; every
other group is production output.

| drug | papers | full text | popPK e/r/o | PD e/r/o | PGx e/r/o |
|---|---|---|---|---|---|
| metformin | 177/38 | 27/67/0/83 | 24/10/1 | 16/6/0 | 7/0/50 |
| ibuprofen | 79/24 | 54/0/2/23 | 22/5/1 | 12/25/1 | 8/0/32 |
| amoxicillin | 64/22 | 36/16/2/10 | 26/4/2 | 3/4/1 | 0/0/0 |
| semaglutide | 72/20 | 5/43/0/24 | 13/2/0 | 43/17/2 | 0/0/4 |
| tolvaptan | 45/9 | 30/4/0/11 | 9/0/0 | 21/3/0 | 2/0/11 |
| allopurinol | 92/36 | 48/17/1/26 | 15/4/1 | 9/12/13 | 40/0/35 |
| clopidogrel | 165/60 | 16/58/0/91 | 18/2/2 | 4/22/0 | 14/0/72 |
| **total** | **694/209** | **216/205/5/268** | **127/27/7** | **108/89/17** | **71/0/204** |

`papers` is retrieved/judged-relevant; `full text` is GROBID/JATS/pdftext/abstract-only;
`e/r/o` is extracted/rejected/other. allopurinol is the one drug curated in all three domains.

**Extraction ledger** — the live per-drug ledger across every panel and run group, with
acquisition, token and timing detail, is the `ledger` routes of the pharmacolibrary-docs
site (sharded under `ledger/`: one overview plus one page per panel and run group,
rebuilt with the site by `python -m pharmacolib.docs.build_set` — `ledger.md`
is only a stub for old links). A
standalone HTML copy can still be written with:

```bash
python -m pharmacolib.pk.report_extraction --source ddd,dbs,dph,dse --html ledger.html
```

## Quick start

```bash
python3 -m venv ~/venv && source ~/venv/bin/activate
pip install -r requirements.txt
export REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt   # external API SSL

python -m pharmacolib.build_kb                        # build the canonical store
python -m pharmacolib.pk.scholar_agent_set --source ddd --backend ollama
python -m pharmacolib.evaluation.regression --deterministic --domains pk,pd,pgx
```

## Local dashboard

A local dashboard shows the existing extraction ledger, `dg-*` run status and recent logs. It can
start/stop one validated script job at a time; the same scripts remain runnable manually.

```bash
python -m pharmacolib.dashboard
```

Open <http://127.0.0.1:8765>. Details and shared-access precautions are in
[`pharmacolib/dashboard/README.md`](pharmacolib/dashboard/README.md).

## Licence

BSD 3-Clause, see [`LICENSE`](LICENSE), except the third-party files that [`NOTICE.md`](NOTICE.md)
lists: `third_party/units_normalization` and the parameter ontology in `data/inputs/pk_ontology`
(MIT, with LOINC and NCI Thesaurus credits in its README), and four data files built from the
WHO ATC/DDD Index, DrugBank's drug groups and T3DB's categories (`drug_groups.yaml`,
`drug_classes.yaml`, `eu_market_panel.yaml`, `toxin_groups.yaml`), which keep their sources'
non-commercial terms. `NOTICE.md` also lists the data and tools the pipeline uses but does not
include: the WHO ATC/DDD index, DrugBank, ClinPGx and the other downloads stay under their own
licences and are never part of this repository.
