# Data layout and shared downloads

`data/` is **not** ignored wholesale: it holds authored inputs and durable run
records needed by a fresh checkout. Large upstream datasets belong in the
gitignored knowledgebase instead.

| Location | Contents | Git policy |
|---|---|---|
| `data/inputs/` | Ontologies, PGx reference, panels and groups (the WHO ATC CSV snapshots that `pharmacolib.inputs.who_atc` writes are regenerated, not tracked; see `NOTICE.md` for the files built from third-party data) | Tracked |
| `knowledgebase/inputs/` | DrugBank, EMA, ClinPGx, T3DB, PubChem and upstream anatomogram downloads | Ignored with the KB |
| `data/adme/` | LLM-derived site annotations, rebuilt by `pharmacolib.adme_text_llm` | Whole directory ignored |
| `data/runs/*.json`, `data/runs/.*`, `data/runs/findings/` and the one-off analysis folders | Per-machine run records, queues, findings bundles, census and re-run reports | Ignored |
| `data/runs/cloudflare_hosts.yaml` | Hosts behind a Cloudflare check, per checkout | Ignored |
| `data/_templates/`, `data/graph_export/` | Diagram cache (`export.diagram --templates`); language-model rewrites of figure titles for the local graph export | Whole directories ignored |
| `data/benchmarks/history*.jsonl` | Benchmark histories every machine appends to (`merge=union`) | Tracked |
| `data/rag/`, `data/derived/` | Rebuildable indexes and parsed caches | Whole directories ignored |
| `data/runs/traces/` | Trace events and rendered reports | Whole directory ignored |
| `data/runs/.hosts/`, `.job-locks/`, `.watch/`, `.runtime/`, `.tmp/` | Machine-local locks, watcher state, queue stop flags, atomic-write scratch | Whole directories ignored |
| `data/eval/` | Query-chat evaluation reports and browser state | Whole directory ignored |

## Shared storage

`pharmacolib.paths.INPUTS` resolves tracked inputs.
`paths.RAW_INPUTS` resolves bulk downloads at process startup;
`paths.raw_inputs_root()` resolves them dynamically. The bulk default is
`paths.kb_root() / "inputs"`, so the external KB configuration described in
[README.md](../README.md#external-knowledgebase-location) also relocates sources.

To reuse sources independently of the output KB, set:

```bash
export PHARMACOLIB_INPUTS_ROOT="/shared/Pharmacolibrary/knowledgebase/inputs"
```

Relative values resolve against the repository. Alternatively, symlink the whole
`knowledgebase/inputs/` directory to an external store. Multiple users can read the
same snapshots; coordinate refresh/index builds so only one writer updates a
dataset at a time. Keep API credentials outside this store. Do not publicly share
DrugBank or any other licensed dataset unless its licence permits redistribution.

## Obtain the datasets

All paths below are relative to the shared inputs root.

| Dataset | Expected location | Source / refresh |
|---|---|---|
| DrugBank | `drugbank/full database.xml` | Download manually from [DrugBank](https://go.drugbank.com/releases/latest), under the user's applicable licence; extract the XML here. Current copy: release 2603 (file date 2026-03-06, SHA-256 `086e5c5d…e277`) |
| EMA | `ema/Medicines_output_*.json` | `python -m pharmacolib.inputs.download --source ema` ([EMA](https://www.ema.europa.eu/)) |
| ClinPGx | `clinpgx/{drugs,guidelineAnnotations,clinicalAnnotations,relationships,...}/` | `python -m pharmacolib.inputs.download --source clinpgx` ([downloads](https://www.clinpgx.org/downloads)); retain included licence files |
| T3DB | `t3db/toxins.xml` | `python -m pharmacolib.inputs.download --source t3db` ([archive](https://www.t3db.ca/system/downloads/current/toxins.xml.zip)) |
| PubChem | `pubchem/compounds.tsv.gz`, `synonyms.tsv.gz`, `pubchem.sqlite` | `scripts/data/fetch-pubchem.sh`; [subset details](../scripts/data/PUBCHEM.md), [NCBI source](https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/) |
| Anatomogram | `anatomogram/homo_sapiens.{female,male}.svg` | `python scripts/docs/prune-anatomogram.py` (and `--sex male`); downloads a pinned [EBI source](https://github.com/ebi-gene-expression-group/anatomogram) |

WHO ATC refresh still uses `python -m pharmacolib.inputs.download --source atc`
and writes small snapshots under `data/inputs/`.

## Migrate an older checkout

Set the desired KB / shared inputs location first, then run from the repository root:

```bash
python -m pharmacolib.inputs.migrate          # preview
python -m pharmacolib.inputs.migrate --apply  # move existing downloads
```

The migration moves all six dataset directories, preserving licence files and
download/index artifacts. It refuses existing destinations rather than merging or
overwriting them, and does nothing on a second run. The tracked PubChem guide now
lives in `scripts/data/PUBCHEM.md`. No legacy `data/inputs/` symlinks are necessary:
consumers and downloaders resolve the new location through `paths`.

Queue stop flags now live in `data/runs/.runtime/<queue-name>-stop` (for example,
`dg-queue-stop`); run-record temporary writes live in `data/runs/.tmp/`. Restart
queue/watchdog wrappers after upgrading: already-running shells retain their old
stop-file paths. Move old stop flags to the new directory only after those shells
are stopped. Durable run records must not be removed as part of this migration.
