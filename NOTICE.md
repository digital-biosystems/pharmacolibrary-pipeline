# Notice: third-party inputs, tools and outputs

The code in this repository is licensed under the BSD 3-Clause License (see `LICENSE`). The few
third-party files kept in the repository are listed in `LICENSE`.

The pipeline also reads data and runs tools that are **not** part of this repository. Each has
its own terms. Anyone who runs the pipeline must get these inputs and tools themselves, under
their terms. Some outputs carry those terms too. This file lists them.

## Data the pipeline reads (not in this repository)

The inputs live under `knowledgebase/inputs/` (`paths.RAW_INPUTS`). They are not tracked here.

| Input | Source | Terms | What it means for the outputs |
|---|---|---|---|
| `drugbank/full database.xml` | DrugBank, https://go.drugbank.com/ | DrugBank's licence, https://go.drugbank.com/releases/latest. Get your own copy under it | Outputs derived from the full database carry DrugBank's terms: its prose, the ADME actor rows and ADME body sites, the drug groups, product names, categories, and the summary sentences written from its routes and dosage forms. The public build (`publish_profile`, the default, into `../pharmacolibrary-docs`) leaves them all out, and `docs.public_check` fails a public build that holds any. `docs.public_patch` removes them from an existing site in place. Only the local build (`PHARMACOLIB_PROFILE=local`, into `../pharmacolibrary-docs-local`, never published) keeps them. DrugBank's CC0 open data (identifiers, names, synonyms, structures and the molar masses and formulas from them) is used in both. The Zenodo research dataset leaves DrugBank files and fields out (`export/zenodo_pack.py`). |
| `clinpgx/` | ClinPGx/PharmGKB, https://www.clinpgx.org/ | CC BY-SA 4.0 | Outputs keep CC BY-SA 4.0 |
| CPIC API tables | https://cpicpgx.org/ | CC0 1.0 | none |
| `ema/` | European Medicines Agency medicine lists | EMA's terms for reuse (the legal notice on https://www.ema.europa.eu/) | Attribute the EMA |
| `t3db/toxins.xml` | T3DB, http://www.t3db.ca/ | Free for non-commercial use, with attribution | Toxin outputs are non-commercial |
| `pubchem/` | PubChem, National Library of Medicine | NLM data; some depositors set their own terms | Attribute PubChem |
| `anatomogram/` | EMBL-EBI Expression Atlas anatomogram | CC BY 4.0 | Attribute EMBL-EBI |
| `nlmixr2lib/` | nlmixr2lib, https://github.com/nlmixr2/nlmixr2lib | GPL | Records keep parameter values only. No model code or text is copied. |
| ATC codes and DDD | WHO Collaborating Centre for Drug Statistics Methodology, Oslo, https://atcddd.fhi.no/ | https://atcddd.fhi.no/copyright_disclaimer/: reference the Centre; no commercial distribution; no changes | Outputs with ATC codes or DDD keep these terms |
| Drug-interaction tables: substrates, inhibitors and inducers of CYP enzymes and transporters | FDA, https://www.fda.gov/drugs/drug-interactions-labeling/drug-development-and-drug-interactions-table-substrates-inhibitors-and-inducers | Public domain (a work of the U.S. Government). Read by `inputs/fda_ddi.py`; the public build's replacement for DrugBank's actor lists (`open_actors.py`) |
| ChEMBL drug metabolism and mechanisms (`/metabolism`, `/mechanism`, `/target`) | ChEMBL, EMBL-EBI, https://www.ebi.ac.uk/chembl/ | CC BY-SA 3.0 Unported. Read by `inputs/chembl.py`; rows derived from it are share-alike and are listed in the site's `LICENSE` section 3d |
| Wikipedia, Wikidata | Wikimedia | Wikipedia text: CC BY-SA 4.0. Wikidata: CC0 1.0 | Summaries adapted from Wikipedia are CC BY-SA 4.0 |
| Papers (PDF, XML, supplements) | Publishers, PubMed Central, Europe PMC | Each paper's licence | Full texts are redistributed only when the paper's licence allows it (`export/zenodo_pack.py`) |

## Tools the pipeline runs

| Tool | Licence | Notes |
|---|---|---|
| OpenModelica, OMPython | OSMC-PL or GPL-3.0 | Used to build FMUs and run models. Not included here. |
| Bodylight.js-FMU-Compiler, emscripten | GPL-3.0 (compiler glue); MIT/UIUC (emscripten) | Used to compile the template FMUs to WebAssembly. Not included here. |
| python-libsbml (through `simplesbml`) | LGPL-2.1 | Optional (SBML export) |
| The other Python packages in `requirements.txt` | permissive (MIT, BSD, Apache-2.0) | — |

## Outputs under other licences

- **Template FMUs and their WebAssembly builds** (`export/fmu.py`): GPL-3.0. Sixteen
  OpenModelica runtime files and the Bodylight.js-FMU-Compiler glue are compiled into them,
  and those files allow only GPL-3.0 or the OSMC-PL. They are separately licensed works and do
  not change the licence of this repository. `python -m pharmacolib.export.fmu --prune-sources`
  removes two unused runtime files, `sundials_util.h` (AGPL-3.0 or OSMC-PL 1.8) and
  `nonlinearValuesList.h` (GPL-3.0 and OSMC-PL). The FMU build does this by itself. The
  published notices are in the docs repository: `models/fmu/LICENSE.md`,
  `assets/fmu/LICENSE.md` and `licenses/OpenModelica-runtime.txt`.
- **The docs site** (`pharmacolibrary-docs`): code BSD-3-Clause, content CC BY 4.0, except
  the third-party material its `LICENSE` lists.
- **The Modelica library** (`Pharmacolibrary`): BSD-3-Clause, except the third-party material
  its `NOTICE.md` lists.
