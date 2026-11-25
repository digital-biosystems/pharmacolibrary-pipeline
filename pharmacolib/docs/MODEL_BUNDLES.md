# Model bundles — the layout the docs site reads

The **Models** tab on every record page — popPK, PD and PGx alike — lists five downloadable
bundles. The docs builder
(`pharmacolib/docs/build.py`, `_render_models_tab`) only ever *reports* what is on
disk: a format with a file gets a download link and its size, one without gets "not generated
yet". Nothing here generates a bundle, and no bundle needs registering anywhere — dropping the
file in the right place is what publishes it.

## Where the files go

One directory per record, named for the record, beside the page that links it:

```
docs/drugs/drug_<slug>/                         # the drug card
├── README.md                                   # generated
├── Tolvaptan_Lanke2019_reference.md            # generated — the record page
└── Tolvaptan_Lanke2019_reference/              # ENGINEER OUTPUT, one dir per record
    ├── Tolvaptan_Lanke2019_reference_modelica.zip
    ├── Tolvaptan_Lanke2019_reference_matlab.zip
    ├── Tolvaptan_Lanke2019_reference_matlab_simbio.zip
    ├── Tolvaptan_Lanke2019_reference_sbml.zip
    └── Tolvaptan_Lanke2019_reference_cellml.zip
```

The directory name is the record's id — the same string as the page's filename without `.md`,
and the last path segment of its URL (`#/drugs/drug_tolvaptan/Tolvaptan_Lanke2019_reference`).
A population-split popPK record carries its population, so each population gets its own
directory: `Clopidogrel_Grafeneder2024hdp_hdp/`, `Clopidogrel_Grafeneder2024hv_hv/`, and so on.

PD and PGx records work the same way, under their own ids:

```
docs/drugs/drug_clopidogrel/
├── pd_Jung_2024_PRU.md
├── pd_Jung_2024_PRU/
│   └── pd_Jung_2024_PRU_sbml.zip
├── pgx_Grafeneder_2024_CYP2C19_Q27.md
└── pgx_Grafeneder_2024_CYP2C19_Q27/
    └── …
```

A PD record is a model in its own right (sigmoid Emax, indirect turnover) and simulates
directly. A PGx record is a θ shift on a PK parameter rather than a standalone system, so what
a bundle means there is the engineer's call — most likely the parent PK model re-parameterized
per phenotype. The tab reports whatever is emitted and asserts nothing about the shape.

The five suffixes are fixed — `_modelica`, `_matlab`, `_matlab_simbio`, `_sbml`, `_cellml`
(`MODEL_FORMATS` in `build.py`). The zip name repeats the record id because that is what the
reader ends up with in their downloads folder, where `modelica.zip` says nothing about which
model it holds.

## Who writes them

`pharmacolib.pk.bundle`, which runs as the last step of the engineer and packages
whatever the emitters just wrote:

```bash
python -m pharmacolib.pk.engineer_agent tolvaptan          # emits, then bundles
python -m pharmacolib.pk.engineer_agent tolvaptan --no-bundle
python -m pharmacolib.pk.bundle --drug tolvaptan          # repackage, no engineer run
python -m pharmacolib.pk.bundle --source ddd --dry-run
```

The KB files stay where they are — `models/{modelica,matlab/ode,matlab/simbiology,sbml,cellml}/`
remains canonical, and the bundles are copies. So packaging can always be redone from disk
without re-running the engineer, which for Modelica means OpenModelica and an LLM call per
record. A format with no model file for that record simply gets no bundle, and its row reads
"not generated yet".

Bundles are byte-identical when the inputs have not changed (fixed entry timestamps, sorted
entries), so a re-run rewrites nothing and the site shows no phantom changes. Bundle
directories whose model is no longer emitted are removed; only directories containing nothing
but `.zip` files are ever touched.

## What goes inside a bundle

Three things, at the archive root — no wrapper directory, so unzipping into an empty folder
gives a runnable model:

1. **The model source** — `.mo`, `.m`, `.sbproj`, `.xml` (SBML L3V2), `.cellml`.
2. **A run script** — Python or shell, whatever suits the format's toolchain. It loads the
   model, applies the dosing the record describes, simulates, and writes or plots the
   concentration-time course. It should run unattended and say what it produced.
3. **`README.md`** — brief: what the model is (drug, paper, population, topology), what the
   script does, and how to run it, including the library and version needed.

## Two things to know before writing them here

- **`--clean` no longer removes these.** `clear_generated_drug_docs` used to `rmtree` the whole
  drug card; it now deletes only the generated `*.md` and leaves subdirectories alone, because
  hours of generated archives must not disappear on a docs rebuild that only meant to reset
  pages. The same applies to the orphan-page sweep in `build_drug_docs` — it unlinks stale
  `.md` files and never touches a directory.
- **`docs/drugs/` is gitignored.** Bundles are build artifacts like the pages beside them; they
  are published with the site, not committed.
