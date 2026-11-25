# Website generation

The maintained site is in `../pharmacolibrary-docs`. This directory no longer holds
a duplicate frontend scaffold. Site HTML, CSS, JavaScript, authored pages and
`README-template.md` are edited in that repository.

## Generate content

```bash
python -m pharmacolib.docs.build clopidogrel
python -m pharmacolib.docs.build_set --source ddd
```

Both commands accept `--docs-dir`; the default is `../pharmacolibrary-docs`, or
`$PHARMACOLIB_DOCS_DIR`. They write generated records, navigation, statistics,
databases and model downloads. They do not install or replace frontend files.
`README.md` contains generated regions; edit the site's `README-template.md` for
the introduction. Ledger presentation is in the site's `assets/css/ledger.css`.

## Initialize a complete site

```bash
python -m pharmacolib.docs.init_site /path/to/new-site \
  --source ../pharmacolibrary-docs --ref <site-commit-or-tag>
```

Initialization clones a specific committed site revision, including its pinned
component release and content. Commit the frontend migration before initializing
from it. Use `--docs-dir /path/to/new-site` for subsequent builds. A content-only
scratch build can also write an empty directory without installing the frontend.

## Update model artifacts explicitly

`python -m pharmacolib.export.fmu --wasm` compiles template WebAssembly
and metadata directly into `$PHARMACOLIB_DOCS_DIR/assets/fmu` (same default site).
`scripts/docs/check-wasm-fmu.mjs` checks the templates served from that location.
FMU downloads in `models/fmu` are still exported from `knowledgebase/_templates/fmu`
by the set builder. These scientific model artifacts are independent of component
bundles: components accept the model URLs and per-record parameters as inputs.

The anatomogram pruning tool also writes to the configured site. It is an explicit
asset-generation tool, not a step in routine content generation.

## Component releases

Reusable component source is in `../dbs-components-dev`; releases are staged in
`../dbs-components`. The website imports them using its `scripts/update-components.py`.
Do not copy components through this repository. See the site's `CONTRIBUTING.md`
for the release, integration-check and deployment commands.
