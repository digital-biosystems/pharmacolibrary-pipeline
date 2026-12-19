# Notice: third-party inputs, tools and outputs

The code in this repository is licensed under the BSD 3-Clause License (see `LICENSE`), except
the third-party files listed below, which keep their own terms.

Authors: Tomáš Kulhánek (VITO; Charles University, First Faculty of Medicine); Gökhan Ertaylan,
Simon Denil, Burakcan Izmirli (VITO).

## Third-party files in this repository

| Path | Source | Terms |
|---|---|---|
| `third_party/units_normalization/` | https://github.com/v-smith/PKTab_Parser_and_RE, with the local changes its `README.md` lists | MIT, Copyright (c) 2025 Vicky Smith; see its `LICENSE.txt` |
| `data/inputs/pk_ontology/pk_parameters.csv` | derived from https://github.com/v-smith/PK_Parameter_Entity_Linking | MIT, Copyright (c) 2025 Vicky Smith; the licence text and our changes are in its `LICENSE` |
| `data/inputs/pk_ontology/pd_endpoints.csv` | carries LOINC codes and NCI Thesaurus codes | LOINC licence, https://loinc.org/license/; NCI Thesaurus CC BY 4.0. Credits in its `README.md` |
| `data/inputs/drug_groups.yaml`, `data/inputs/drug_classes.yaml` | built from the WHO ATC/DDD Index: ATC codes, the ATC grouping of substances and the WHO class names | WHO Collaborating Centre for Drug Statistics Methodology, Oslo, https://atcddd.fhi.no/copyright_disclaimer/: reference the Centre; no copying or distribution for commercial purposes; no changes to the classification. Not covered by the BSD licence |
| `data/inputs/eu_market_panel.yaml` | a list of drug names selected with the WHO DDD and DrugBank's approved and withdrawn groups (the file names its rule) | the selection reflects the WHO terms above and DrugBank's licence, https://go.drugbank.com/releases/latest. It holds names and counts only, no DrugBank text or fields. Not covered by the BSD licence |
| `data/inputs/toxin_groups.yaml` | toxins grouped by their T3DB category, http://www.t3db.ca/ | T3DB: free for non-commercial use, with attribution. Not covered by the BSD licence |

Anyone who regenerates these files from their sources (`pharmacolib.drug_groups --build`,
`pharmacolib.eu_market`) gets them under the same source terms.

These terms apply to these files in every commit of this repository's history, including the
commits made before this list existed, whose `LICENSE` named the BSD 3-Clause License for all
files.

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
| `fda_ddi/` — drug-interaction tables: substrates, inhibitors and inducers of CYP enzymes and transporters | FDA, https://www.fda.gov/drugs/drug-interactions-labeling/drug-development-and-drug-interactions-table-substrates-inhibitors-and-inducers | Public domain (a work of the U.S. Government). Read by `inputs/fda_ddi.py` | none. Part of the public build's replacement for DrugBank's actor lists (`open_actors.py`) |
| `openfda_labels/` — the prose of FDA product labels (the openFDA drug-label API) | openFDA, U.S. Food and Drug Administration, https://open.fda.gov/apis/drug/label/ | CC0 1.0 Universal, https://open.fda.gov/license/. Read by `inputs/openfda_labels.py`; the API key is read from `OPENFDA_API_KEY`, else from the private file `OPENFDA_API_KEY_FILE` names (default `~/.config/pharmacolibrary/openfda_api_key`, mode 600, outside the repository) and goes only into the request parameters, never into a snapshot, a log line or an error message | none. Rows whose evidence is `openfda_label` come from a rule-based reading of the label text; `openfda_label_llm` rows were read by a language model, which the `source` column names. Part of the replacement for DrugBank's actor lists |
| `rxclass/` — the mechanism-of-action classes that name a drug an inhibitor or inducer of an enzyme or transporter | RxClass, U.S. National Library of Medicine, https://mor.nlm.nih.gov/RxClass/; the MED-RT and FDASPL class types | Public domain (a work of the U.S. Government). No licence is needed for the RxNav APIs except for their SNOMED CT content, which this project does not read (the `DISPOS` class type is excluded, as are the WHO-licensed ATC class types). Read by `inputs/rxclass.py` | Publishing the rows requires NLM's notice, which the site carries in `LICENSE` section 3d, `THIRD_PARTY_NOTICES.md` and `data.md`: "This product uses publicly available data from the U.S. National Library of Medicine (NLM), National Institutes of Health, Department of Health and Human Services; NLM is not responsible for the product and does not endorse or recommend this or any other product." |
| `chembl/` — drug metabolism and mechanisms (`/metabolism`, `/mechanism`, `/target`) and measured activities against ADME enzymes and transporters (`/activity`) | ChEMBL, EMBL-EBI, https://www.ebi.ac.uk/chembl/ | CC BY-SA 3.0 Unported. Read by `inputs/chembl.py` and `inputs/chembl_activity.py` | Rows derived from it are share-alike: evidence `chembl_metabolism`, `chembl_mechanism` and `chembl_activity`, all listed in the site's `LICENSE` section 3d |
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
