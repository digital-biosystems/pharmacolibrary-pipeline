# Scholar agents — end-to-end workflow (PK · PD · PGx)

This file documents the **full implemented workflow**: PubMed retrieval,
full-text acquisition, and the three sibling extractors — **PK** (`scholarv2.py`),
**PD** (`scholarpd.py`), **PGx** (`scholarpgx.py`) — plus review-secondary extraction
(`review_params.py`) and the hand-off to the engineer (`engineer_agent.py`). The per-function
specs below (`locate`/`transcribe`/`interpret`/`validate`/`second_cross_check`) describe the PK
detail; `scholarpd`/`scholarpgx` reuse that skeleton and have their own sections
("PD extractor" / "PGx extractor"). All six PK stages, the two-model cross-check, and the PD/PGx
extractors are fully implemented — the specs are kept in sync with the code, and where the code
deviates from the original spec the difference is called out inline.

## Orchestration

`pk/scholar_agent.py` (`scholar_agent_extract()`) runs the whole pipeline for ONE drug;
`pk/scholar_agent_set.py` runs it across a source set (`--source dbs|pgx|atc|combinations|all`).
Per drug, `scholar_agent_extract()` runs a **repeat-until loop** (up to `--max-iterations`,
default 3; widening `--max-results` each pass) that stops as soon as PK params are found:

1. **check_sources** — `knowledgebase/drugs/drug_{slug}/sources/*.yaml` must exist (built by
   `build_kb`); returns `None` and exits if missing.
2. **check_papers** — if `papers/` has no PDFs/abstracts (or `--refresh-papers`): run
   `literature.fetch_pubmed` (all query types, `pgx=True`) → `papers/pubmed_results.yaml`; if a
   query returns ≤ `_LOW_RESULTS_THRESHOLD` (2) articles, generate an LLM **fallback query**
   (synonyms/brands/working names) and re-fetch; run `literature.download`; inject ClinPGx
   guideline citations; queue high-probability un-downloaded PD/PGx papers into `_wanted_pdfs.yaml`.
3. **relevance pre-screen** (`screen_papers`) — cheap popPK-relevance score per paper →
   `papers/_pk_relevance.yaml`; gates extraction to papers scoring ≥ `--screen-threshold`
   (default 5). Skip with `--no-screen`. This is distinct from scholarv2's own `screen()` (which
   is compound/topology screening, step 4 below).
4. **check_extracted** — `extract.run.extract_documents` writes GROBID/JATS-TEI evidence per
   relevant paper into `papers/extracted/{stem}_{fulltext,figures,tables,chart_data}.json`.
   Reused by default; only `--force-extract-pdf` re-extracts.
5. **PK** (`scholarv2.extract_pk_params_variant`) on the `population_pk` paper set → the six
   `papers/_{screen,locate,transcribe,interpret,validate,xcheck}v2.yaml` caches; canonical
   parameters live in `_interpretv2.yaml`. (Legacy path: `--legacy-pk` → `extract_pk_params()`
   → `pk/{stem}_pk.yaml`.)
   - **5a review-secondary** (`review_params`): reference values from review + descriptive-PD
     papers → `papers/_review_params.yaml`; build validate-gated review models and gap-fill
     primaries (primary always wins). Env `PK_SCHOLAR_REVIEW`, flag `--no-reviews`.
   - **5b PD** (`scholarpd.scholarpd_agent_extract`) on the `pkpd_modeling`/`pd_effect` set →
     `papers/_interpretpd.yaml`. Env `PK_SCHOLAR_PD`, flag `--no-pd`.
   - **5c PGx** (`scholarpgx.scholarpgx_agent_extract`) on the `pharmacogenomics`/`pgx_*` set →
     `papers/_interpretpgx.yaml`. Env `PK_SCHOLAR_PGX`, flag `--no-pgx`.
6. **engineer hand-off** — records left `status: extracted`, `route_to: engineer_replication`
   in `_interpretv2.yaml`/`_validatev2.yaml` are built + simulated by `pk/engineer_agent.py`
   (Modelica/SBML/MATLAB). `_accepted_pk_records()` reads them via `engineer_agent.check_pk_params`.

**Shared stage skeleton** (each extractor): retrieve → relevance → screen → locate → transcribe
→ interpret → validate → second_cross_check, caching per stage to `papers/_*.yaml`. Per-record
isolation (one bad paper never aborts the drug); artifacts are resume points; skip-if-exists
unless a `--force*` flag re-runs that stage.

**Query-type → extractor** (mapped by `_is_{poppk,poppd,pgx}_query` against each paper's
`{stem}_metadata.yaml`): PK ← `population_pk` + `fallback_pk*`/`fallback_custom`;
PD ← `pkpd_modeling`, `pd_effect`, `fallback_pd*`; PGx ← `pharmacogenomics`, `pgx_poppk`,
`pgx_pk_effect`, `clinpgx_citations`, `fallback_pgx*`.

**Key flags/toggles:** `--force` (re-run the modelling YAML stages, reuse evidence),
`--force-extract-pdf` (re-extract GROBID/vision evidence), `--force-screen` (rewrite
`_screenv2.yaml`), `--only-rejected` (re-run only papers whose prior `validate()` was
`rejected`), `--no-pk` (PD/PGx-only against cached `_interpretv2.yaml`), `--no-pd`, `--no-pgx`,
`--no-reviews` (env `PK_SCHOLAR_PD/PGX/REVIEW/XCHECK=0`), `--no-judge`, `--no-screen`,
`--screen-threshold`, `--legacy-pk`, `--benchmark`/`--repeats` (isolated `out_dir`, cross-check
auto-disabled), `--refresh-papers [--redownload]` (re-send every query and re-download, then
exit without extracting).

## Retrieval — PubMed search (`literature/fetch_pubmed.py`)

Each query is `{drug alias term} AND ({topic})`. The alias term ORs the generic name + synonyms
+ brands (from `manifest.yaml`). `pubmed_results.yaml` holds one `queries[]` entry per type;
each extractor runs on the DOWNLOADED stems of ITS query types (mapped by
`scholar_agent._is_{poppk,poppd,pgx}_query` via each paper's `{stem}_metadata.yaml`).

| query type | topic | feeds |
|---|---|---|
| `population_pk` | pop/compartmental-PK vocabulary | **PK** |
| `pkpd_modeling` | PK/PD-model concept, **title-restricted** (precise) | **PD** |
| `pd_effect` | same concept in **abstract+title** (recall) — Emax/EC50/exposure-response/dose-response/… | **PD** |
| `pharmacogenomics` | broad PGx (pharmacogen*/gene symbols/genotype∧drug-response) | **PGx** |
| `pgx_pk_effect` | genotype/gene **AND** a measured PK/PD effect (catches NCA genotype→exposure papers) | **PGx** |
| `pgx_poppk` | genotype **AND** popPK vocabulary (fitted-covariate-model papers) | **PGx** |
| `clinpgx_citations` | ClinPGx/PharmGKB guideline-cited primary papers (PMID+DOI, no API cost) | **PGx** |
| `fallback_{pk,pd,pgx,custom}` | requeries when a primary query returns 0 (LLM-reformulated for synonyms/working names) | matching domain |

PGx queries use a higher result floor (`PGX_MAX_RESULTS`, default 20) — a genotype×PK paper
often ranks below reviews/GWAS. The narrow `pkpd_modeling` alone yields almost nothing (few
papers say "PK/PD" in the *title*), so `pd_effect` is what actually populates the PD set.

## Acquisition — full text (`literature/download.py`, `extract/jats.py`)

**Lawful source chain** (per paper, first hit wins): Semantic Scholar → Unpaywall → Europe PMC
(OA) → OpenAlex → CORE → publisher-direct (on-IP only) → `FALLBACK_DOWNLOAD_URL/{doi}` (opt-in
last resort). Failed sources are remembered; `restricted/` stays unshippable.

**JATS priority over GROBID.** For an Open-Access paper, `extract/jats.py` fetches the
publisher's JATS/NLM XML (Europe PMC `fullTextXML`, NCBI `efetch db=pmc` fallback) and converts
it to the SAME TEI shape the parsers consume (`figure[@type=table]` with real `row/cell` grids,
`div/head/p` sections). Used instead of GROBID-on-PDF when available (cleaner tables/sections);
GROBID→pdfplumber is the fallback. Disable with `PK_DISABLE_JATS=1`.

**Wanted-PDF queue** (`papers/_wanted_pdfs.yaml`). Metadata-only papers never reach the
full-text screen, so relevant-but-inaccessible ones would vanish. `scholar_agent` scores every
un-downloaded PK/PD/PGx article from its title+abstract (a named pharmacogene + PK context for
PGx; an Emax/exposure-response model for PD; popPK relevance for PK) and queues the
high-probability ones, tagged `domain: poppk|pd|pgx`. `literature/fetch_wanted.py` then retries
each via `FALLBACK_DOWNLOAD_URL/{doi}` and saves hits so a re-run extracts from them.

---

## Why decomposition, concretely

Everything that broke in the two papers we did lived in three separable acts — screen, locate, transcribe — and each has a different failure mode and a different check. Fusing them into one prompt means one bad screening decision silently corrupts the transcription, with no place to catch it. So: a pipeline of narrow steps, each with a validator between them.

## The workflow

**Step 0 — structured text, not raw PDF.** Use GROBID (you already named it) to get TEI-XML, which gives you *tagged* tables and sections. Feed the model GROBID's table structure, not a flattened PDF dump — popPK parameters live in tables, and a flattened table is where transcription errors are born. Keep the table cell coordinates; you'll want them for provenance.

**Step 1 — screen (cheap, one call).** "Is this a popPK paper reporting a final model for drug X? Return `{is_poppk, drug, software, structure_hint, has_control_stream}`." If it's not popPK, or it's a metabolite/co-drug study, stop here. Don't spend extraction calls on papers that fail the gate.

**Step 2 — locate (one call, returns pointers not values).** "Which table holds the *final* model parameters? Which figure/text holds bioavailability and half-lives? Return table IDs and section anchors." Papers report base, intermediate, and final models; extracting the wrong table is a whole class of error this step isolates.

**Step 3 — transcribe, one parameter block at a time.** This is the key move: **don't ask for the whole YAML at once.** Ask for one table's rows as a flat list of `{label_verbatim, value, unit_verbatim, rse}` — no interpretation, no restructuring, just "copy this cell, and the cell next to it." Constrain the output with a JSON schema (grammar-constrained decoding — llama.cpp, vLLM, and TGI all support GBNF/JSON-schema grammars, and it's the single biggest reliability lever for open-weight models; it makes malformed output *impossible* rather than unlikely).

**Step 4 — interpret, deterministically, in code.** This is where the earlier errors get prevented, and **none of it should be the LLM's job.** Given the flat transcribed rows, your Python assembles the YAML: maps `V_c/F` → `Vc/F` with the "central not Vss" flag, recognizes `(Dose/30)^−0.111` as a `power_of_dose` bioavailability form, splits the covariate equation into `power` + `additive_shift` effects. The LLM extracts *facts*; code imposes *structure*. A model that never has to decide "is this apparent?" can't get it wrong.

**Step 5 — validate, deterministically, and route failures.** The consistency checks that caught real bugs, run automatically (implemented as the closed-form C0–C8 suite in `validate_paper()`; full detail in the `validate()` spec below):
- `ln2·V/CL` (or the 2C eigenvalue half-lives) vs the reported half-life — this alone caught the tolvaptan reference-weight class of error in my check above (`C1_half_life`, ±25%);
- reference individual recovers the tabulated typical values (the round-trip test that passed above — `C2_reconstruct`/`C2_reference`);
- `D/AUC` vs reported CL where AUC is given (`C3_cl_dose_auc`);
- CL below hepatic blood flow unless flagged (`C6_cl_magnitude`);
- unit/dimension sanity via pint (a clearance where a rate constant belongs — `C5_dimension`);
- apparent-parameter coherence (no mixing V/F with V — `C7_apparent`) and compartment reachability (`C8_topology`).

Outcomes map to `provisional_status`: a structural failure (C0 empty model, C5/C7/C8, negative CL/V) → `rejected`; a soft failure (C1/C2/C3/C6, or a NIL/ontology-gap or nonlinear topology) → `needs_review`; all pass → `status: extracted` with `route_to: engineer_replication` (never `curated` — that stays human-only).

**Step 6 — second-model cross-check (implemented, high value).** `second_cross_check()` re-runs the LLM-dependent sub-steps (screen topology, transcribe spans, interpret link/covariate-form) with a *second, independent* open-weight model (default primary `qwen3.6:27b-q8_0`, secondary `qwen3.5:9b-q8_0`), caching the secondary run to `_*v2__xcheck.yaml` and the field-by-field verdict to `_xcheckv2.yaml`. The comparison is deterministic arithmetic, not a third LLM judging: agreement across both models `elevate`s confidence to "confirmed"; a descriptive-field disagreement `flag`s; a *structural* disagreement (dose/analyte, links, structural Q-code, covariate form) `block`s → "unconfirmed". Disable with `PK_SCHOLAR_XCHECK=0`; auto-skipped in benchmark (`out_dir`) mode.

## The shortcut that beats all of this when available

When the paper ships a **NONMEM control stream** in its supplement (Vora's did; Van Wart's used ADVAN13 and may), parse *that* instead of the prose. `$SUBROUTINES ADVAN13`, `$THETA`, `$OMEGA` are a grammar, not natural language — `ADVAN2 TRANS2` tells you "1C + absorption, parameterized by CL/V" with zero ambiguity about structure or apparent-ness, and `$THETA`/`$OMEGA` give parameters and IIV at full precision instead of a rounded table. Route control-stream papers down a separate, higher-confidence path, and let them start at a higher `status`. This is your single highest-leverage extraction source and it's pure parsing, no LLM judgment.

## What to hold onto

Calibrate the whole pipeline on the 14 DBS drugs where you have hand-curated truth *before* running the 18,000 — measure per-field precision/recall, and tune the validators until they catch the errors you already know about. The LLM is the weakest link and should do the least load-bearing work: extract verbatim facts under a grammar, and let deterministic code do structuring, interpretation, and every check that can be arithmetic. The reason the tolvaptan YAML is correct isn't that a model produced it — it's that a validator reproduced the paper's own numbers from it and would have rejected it otherwise. Build the pipeline so that reproduction-or-reject is automatic, and the open-weight model's occasional confident wrongness becomes a flagged record instead of a silent corruption.

## `locate()` — specification

### Purpose
Given a parsed paper and the compound map from `screen()`, return **pointers** to the regions that hold the final model's parameters, covariate equations, bioavailability, and validation targets. `locate()` returns *locations only* — never values. Transcription reads those regions afterward. A wrong pointer silently corrupts everything downstream, so the function must return a `confidence` and route low-confidence cases to human review rather than guess.

### Inputs
- `grobid_tei`: GROBID TEI-XML of the full text, with tables (caption, footnotes, cell grid, element IDs) and body sections as addressable elements.
- `screen_result`: the flat-YAML output of `screen()`, including `compounds[]`, `links[]`, `dose_compound`, `primary_analyte`, `has_control_stream`.
- `supplement_files`: list of supplementary file paths (for the control-stream branch).

### Output (flat, one manifest per paper)
```yaml
final_model_source:            # primary source of structural parameters
  kind: table | control_stream
  id: <table element id or supplement filename>
  confidence: high | medium | low
  reason: <one line: why this was chosen>
per_compound_sources:          # one entry per modelled compound from screen()
  - compound: <name>
    parameter_table: <element id>          # table holding this compound's params
covariate_equations:
  kind: table_footnote | text | none
  ids: [<element ids>]
bioavailability_source:
  kind: table | figure | text | none
  ids: [<element ids>]
random_effects_source:
  kind: same_table | separate_table | none
  id: <element id>
validation_targets:            # NOT parameters — for validate() later
  ids: [<element ids>]
  quantities: [t_half_alpha, t_half_beta, cmax, tmax, ...]
control_stream:                # populated only if has_control_stream
  present: true | false
  final_run_file: <filename or null>
ambiguous: true | false        # true => route to human review
```

### Algorithm

**Step A — enumerate candidate tables (deterministic).**
From `grobid_tei`, collect every table. Keep only *parameter-bearing* candidates: caption, headers, or a column label contains any of `{CL, clearance, V, Vd, Vc, volume, ka, Q, F, theta, θ, OMEGA, Ω, estimate, %RSE, %SEM, %CV, IIV, IOV}`. Discard demographics/study-design tables. Retain each candidate's id, caption, footnotes, and header row.

**Step B — score each candidate as the FINAL model (deterministic rules).**
Score with these signals; higher = more likely the final parameter table:
- caption contains `final` / `final model` / `final population` → strong positive.
- caption/nearby text contains `base` / `structural` / `univariate` / `step N` / `run N` → negative (intermediate model).
- table has an uncertainty column (`%RSE` / `%SEM` / `%CV` / `CI`) → positive (it's a fitted-parameter table, not a summary).
- body text references this table id near phrases `final model` / `parameter estimates` / `shown in Table N` → positive.
- among tables sharing the same base parameters, the one with the **most covariate rows** → positive (final covariate model over base).

Pick the top-scored table as `final_model_source.kind=table`. Set `confidence`: `high` if one clear winner, `medium` if a winner but weak signals, `low`/`ambiguous=true` if two candidates tie.

**Step C — LLM tie-break only when needed (narrow, small input).**
Only if Step B leaves ≥2 near-tied candidates: send the LLM **just the captions + header rows** of the finalists (never the whole paper) and ask which is the final model and why. Use its answer to break the tie; keep `confidence=medium`. If it can't decide, set `ambiguous=true`.

**Step D — map tables to compounds (uses `screen_result`).**
For each compound in `screen_result.compounds` with `has_parameters=yes`, assign the parameter table whose caption/columns name that compound. If a single table has separate columns per compound (e.g. allopurinol vs oxypurinol), record the same table id for each compound — transcription will split by column. **Do not merge compounds into one blob.** Bind by `screen_result`, not by re-reading captions independently.

**Step E — locate auxiliary regions (deterministic keyword search).**
- **Covariate equations:** scan the chosen table's footnotes and nearby body text for equation patterns (`(WT/`, `^`, `**`, `= θ`, `1 +`, additive-shift phrasing). Record ids.
- **Bioavailability:** search figure captions and text for `bioavailability`, `relative F`, `(Dose/`, `F =`. Record ids and `kind`.
- **Random effects:** if `%CV`/`ω²`/`IIV`/`IOV` rows are in the main table → `same_table`; if in a separate table → that id.
- **Validation targets:** search Results prose for reported `t½`, `half-life`, `Cmax`, `Tmax`, `AUC` *typical values*. Tag as validation targets (for `validate()`), NOT as parameters. List the quantity names found.

**Step F — control-stream override.**
If `screen_result.has_control_stream=true`: search `supplement_files` for NONMEM files (`.mod/.ctl/.lst`, or NONMEM is embedded in supplement `.pdf` as content, content signature `$PROBLEM`/`$THETA`/`$SUBROUTINES`). Prefer `.lst` (has final estimates + SEs) over `.mod`. Disambiguate multiple runs (`run1…runN`) by matching `$THETA` values against the Step-B table; pick the file that agrees. Set `final_model_source.kind=control_stream`, `id=<that file>`, and demote the table to a cross-check (still recorded under `validation_targets` / `per_compound_sources`). Populate `control_stream.final_run_file`.

### Rules and guardrails
- Return **pointers only**; never extract or transcribe values here.
- Every output carries a `confidence`. `low` or `ambiguous=true` → set `ambiguous=true` and stop; do not guess a table. A mislocated final model is the failure this function exists to prevent.
- Prefer deterministic rules (Steps A, B, D, E, F). Use the LLM **only** for Step C tie-breaks, on captions/headers alone — never feed it the full paper.
- Parameters may be split across table + footnote + figure + text. Return multiple typed sources; do not force everything into one table id.
- Multi-compound papers return one `parameter_table` per modelled compound, keyed to `screen_result` — never a merged pointer.
- Do not re-derive compound identity from captions; trust `screen_result` (multi-drug caption assignment is a known failure mode).

### Definition of done
`locate()` returns the manifest above for a paper; for the two reference papers it must yield: Van Wart → `final_model_source` = the "Final population PK model parameters" table, covariate equations from its footnotes, bioavailability from the figure+text, validation targets = α/β half-lives; Vora → per-compound sources for allopurinol and oxypurinol, `control_stream.present=true` if the supplement stream is provided. Ambiguous papers must set `ambiguous=true` rather than emit a low-confidence guess.

## `transcribe()` — specification

### Purpose
Given the region pointers from `locate()`, extract the **verbatim contents** of those regions as flat, typed records — one per reported value. `transcribe()` copies; it does **not** interpret, convert units, restructure equations, map labels to canonical names, or decide whether a value is apparent. All of that is `interpret()`'s job. The guiding rule: every output field is either copied directly from the source or is a coordinate pointing at the source. If a value cannot be read confidently, it is omitted, never guessed.

### Inputs
- `locate_manifest`: the pointer manifest from `locate()`.
- `grobid_tei`: the parsed paper (to resolve table/section element ids to content).
- `supplement_files`: for the control-stream branch.
- `screen_result`: the compound map (to tag each record with which compound it belongs to).

### Output (flat list of records, one per reported value)
```yaml
records:
  - label_verbatim: <exact cell/row label, e.g. "CL/F (l/h)">
    value: <number exactly as printed, or null if the cell is an expression>
    value_expression: <string if the cell is a formula, e.g. "(Dose/30)^-0.111", else null>
    unit_verbatim: <exact unit string as printed, or "">
    uncertainty_value: <number or null>          # the RSE/SE/CI/SD number as printed
    uncertainty_label_verbatim: <"%RSE" | "%SEM" | "95% CI" | "SD" | "" >
    compound: <name from screen_result this value belongs to>
    is_covariate_term: <true|false>              # is this a shift/power on another parameter?
    parent_parameter_verbatim: <label of the parameter it modifies, or null>
    role_hint: <"structural" | "covariate" | "random_effect" | "bioavailability"
                | "validation" | "unknown">      # from which locate() region it came
    source: <element id + row/col coordinate, e.g. "tab_2:row9:col2">
extraction_notes:
  - <free text: anything unreadable, ambiguous, or skipped, with its source id>
```

### Algorithm

**Step 0 — one region at a time.**
Iterate over the sources in `locate_manifest` separately: the final-model table, the covariate-equation footnote, the bioavailability figure/text, the random-effects region, the validation-target prose. **Never concatenate regions into one LLM call.** Each region is transcribed independently and tagged with its `role_hint` from the manifest.

**Step 1 — table regions: parse structure deterministically first.**
For a table pointer, use the GROBID cell grid (not a flattened text dump). Resolve, in code:
- multi-span header cells and their coverage over each numeric column,
- row labels (leftmost non-numeric cells),
- footnote markers attached to cells.
This yields, for each numeric cell, a `(row_label, column_header, value_text, footnote_refs, coordinate)` tuple. Deterministic parsing of geometry is preferred over asking a model "what's in this table," because table geometry is where transcription errors are born.

**Step 2 — numeric-format parsing (deterministic).**
For each numeric cell, normalise and split the printed text into a central value and an optional uncertainty, preserving the printed form:
- normalise `+/-` → `±`, strip thousands separators, protect decimals (`.927` → `0.927`).
- `"16.0 (7.56)"` → value `16.0`, uncertainty `7.56` (paren-single = deviation/RSE).
- `"3.6–10.0"` or `"(1.5-6)"` → range (two numbers, dash) — record both endpoints, mark as range.
- `"(Dose/30)^-0.111"` or any cell containing operators/variables → put the whole string in `value_expression`, leave `value` null.
Copy digits exactly; do not round, scale, or unit-convert. This is where the `WT/80`-not-`70` and dropped-exponent errors are prevented — by never transforming the number.

**Step 3 — LLM span extraction, only where geometry is insufficient, grammar-constrained.**
Cell text and prose sometimes need span-level reading the grid can't give (e.g. a footnote sentence, a prose half-life, a label that must be copied verbatim). For these, call the LLM with **one region's text** and a **JSON-schema/GBNF grammar** that forces the exact record shape above. The prompt instructs: copy verbatim, do not interpret or convert, output only records matching the schema, omit anything unreadable. Grammar-constrained decoding is mandatory — it makes malformed output impossible rather than unlikely, which matters for open-weight models.

**Step 4 — tag each record.**
Set `role_hint` from the source region. Set `compound` from `screen_result`: bind each parameter table (or table column) to the compound `locate()` assigned it. For multi-compound tables, use the column-to-compound mapping — never label everything with `dose_compound`. Set `is_covariate_term`/`parent_parameter_verbatim` when the record came from a covariate region or is a shift/power row.

**Step 5 — control-stream branch (if `final_model_source.kind = control_stream`).**
Do not read prose tables as primary. Parse the NONMEM file:
- `$THETA`, `$OMEGA`, `$SIGMA` → values with full precision, as positional lists (record the index).
- `$SUBROUTINES` / `$MODEL` → structure tokens (`ADVAN`, `TRANS`) verbatim.
- `$PK` / `$DES` / `$ERROR` → copy the code blocks verbatim into `value_expression` records tagged `role_hint: covariate` (their meaning is `interpret()`'s job).
Record each with `source` = filename + block + index. The `THETA(n)`→meaning binding is **not** done here; transcribe emits the raw `$THETA` list and the raw `$PK` code separately.

### Rules and guardrails
- **Copy, never transform.** No unit conversion, no rounding, no scaling, no canonicalising labels, no evaluating expressions. Verbatim strings only.
- **Omit, never guess.** Unreadable or ambiguous cells go to `extraction_notes` with their source id; they do not produce a record.
- **Every record carries a `source` coordinate.** A value with no traceable cell/line is invalid and must be dropped.
- **One region per LLM call**, grammar-constrained, extraction-only prompt.
- **Prefer deterministic parsing** (Steps 1, 2, 5) over the LLM (Step 3); the model is the fallback for spans geometry can't resolve.
- **Bind compound from `screen_result`**, not by re-reading captions.
- Do not merge central and deviation values that sit in separate columns/rows — emit them as separate records with matching `label_verbatim`; `interpret()` merges them.

### Definition of done
For the two reference papers, `transcribe()` must emit (among others):
- Van Wart → records for `CL/F`=16.0 (RSE 7.56), `Vc/F`=111 (6.80), `ka`=0.832, `Tlag`=0.154, `CLd/F`=2.93, `Vp/F`=31.2, each covariate shift as its own record (`-6.69`, `-44.5`, weight powers `0.372`/`0.678` with `value_expression`), the bioavailability record `value_expression="(Dose/30)^-0.111"`, and half-lives tagged `role_hint: validation` — all with `unit_verbatim` and `source` coordinates, all `compound: tolvaptan`.
- Vora with control stream → raw `$THETA`/`$OMEGA` lists and raw `$PK` code blocks, per-compound tagging for allopurinol vs oxypurinol, no interpretation applied.

A record set where any number has been unit-converted, any equation evaluated, any label canonicalised, or any value lacks a `source` fails the contract.

## `interpret()` — specification

### Purpose
Convert the verbatim, source-tagged records from `transcribe()` into a single validated, structured model description in the target YAML schema — resolving labels to canonical parameters, recognizing covariate forms, binding NONMEM `THETA` indices to meaning, and flagging the apparent-parameter and compound-identity distinctions. This is the stage where **meaning is assigned**. It is deterministic wherever possible; an LLM is used only for bounded label/equation classification, never to produce numbers. `interpret()` does **not** validate physics (that is `validate()`); it produces the structured object that `validate()` then checks.

### Inputs
- `records`: the flat verbatim list from `transcribe()` (each with `label_verbatim`, `value`/`value_expression`, `unit_verbatim`, `uncertainty_*`, `compound`, `role_hint`, `is_covariate_term`, `parent_parameter_verbatim`, `source`).
- `screen_result`: compound map (`compounds[]`, `links[]`, `dose_compound`, `primary_analyte`).
- `locate_manifest`: for `final_model_source.kind` (table vs control_stream) and per-compound source mapping.
- `pk_ontology`: canonical parameter vocabulary + synonym map (the entity-linking resource).
- `unit_canonicalizer`: the deterministic unit-normalization function (adopt the thesis's).

### Output
One structured model record per the target schema (the tolvaptan/Vora YAML shape): `parameters[]` (each with `value_kind` scalar|equation|not_reported, and — when equation-defined — a verbatim `equation`/`equation_refs`), generic `equation variable` (Q900) rows carrying covariate coefficients/θ terms (`symbol`/`value`/`role_hint`/`appears_in` + structured `form`/`covariate`/`center`), `bioavailability`, `covariate_definitions`, `residual_error`, `covariance`, `iiv`/`iov`, `validation` targets, `provenance`, and — for parent-metabolite cases — a `metabolite`/`links` block. Plus an `interpretation_flags` list recording every non-trivial decision for downstream review.

### Algorithm

**Step 1 — canonicalize units (deterministic).**
Run `unit_canonicalizer` on every `unit_verbatim`. Produce a normalized unit and a canonical SI magnitude *without discarding the original* — store both (`unit_verbatim`, `unit_canonical`, `value_si`). Do not convert the value the pipeline reports to the user; canonical SI is for validation and emission only. A unit that fails to canonicalize → flag, keep verbatim, do not silently drop.

**Step 2 — link labels to canonical parameters (deterministic first, LLM fallback).**
For each record, map `label_verbatim` → canonical parameter via `pk_ontology` synonym match (`CL/F`→apparent clearance, `Vc/F`→apparent central volume, `ka`→absorption rate, `CLd/F`/`Q`→inter-compartmental clearance, `Vp/F`→peripheral volume, `ω²`/`%CV`→IIV, `σ²`→residual). Exact/fuzzy string match handles most. Only unresolved labels go to a **bounded** LLM call: "which ontology entry is `<label>`? choose from {list} or NIL." Never let the LLM invent a parameter not in the ontology. Unresolved → `NIL`, flagged.

**Step 3 — detect apparent-ness and attach it to the right compound.**
Determine `parameterization` per compound: if any linked label contains `/F` → `apparent` (V/F, CL/F); if `/Fm` → apparent-w.r.t.-Fm (metabolite case). Set `parameterization: apparent|mechanistic` on the model, and record `measured_compound` from `screen_result.primary_analyte`. **Assertion to emit into the record:** if `apparent`, then downstream `F` and `Fm` must be 1 and no molar correction applies — carry this as a schema invariant, not a comment. This is the single highest-consequence interpretation; flag it explicitly.

**Step 4 — assemble structural parameters.**
Group records by canonical parameter and compound. Merge central/deviation pairs (a value record + its uncertainty record with matching parameter/unit) into one parameter entry with `value` + `rse_percent`/`ci`. Attach `iiv`/`iov` records to their parameter. Produce `parameters[]` typical values with uncertainty and random effects.

**Step 5 — interpret covariate effects into the closed form vocabulary.**
For records with `role_hint: covariate` or `is_covariate_term=true`, classify each into the covariate schema: `form ∈ {categorical_fractional, linear_fractional, power, additive_shift, exponential}`, with `theta`, `center`, `reference_category`. Sources are either a table shift row (`−6.69 L/h for NYHA 1/2` → `additive_shift`, theta −6.69) or an equation (`(WT/80)^0.372` → `power`, center 80, theta 0.372). Parsing the *structure* of an equation string may use a bounded LLM call constrained to emit the schema, but **theta/center values come from the transcribed numbers, never from the LLM**. Bind each effect to its `parent_parameter` (canonicalized) and its `covariate` (add to `covariate_definitions` with reference value). Record `combination: sum|product` per parameter. Emit the reconstructed `expression` as documentation only.

**Step 6 — control-stream binding (if `final_model_source.kind = control_stream`).**
This is the highest-risk interpretation. Bind positional `$THETA(n)` / `$ETA(n)` to meaning by following the transcribed `$PK` code: e.g. `CL = THETA(4)*(WT/80)**THETA(5)` binds `THETA(4)`→CL typical, `THETA(5)`→weight power on CL. Attach the matching `$OMEGA` diagonal/block to the right ETA. Read `$SUBROUTINES ADVAN/TRANS` → structure and parameterization (rate-constant vs CL/V). **Off-by-one in the theta vector misassigns everything — this binding must be checked in Step 8.** For `$DES`, test linearity: all `DADT` linear in amounts → linear template (record structure); any Michaelis-Menten / product / time-varying term → set `route_to_review = true` (nonlinear, outside template set).

**Step 7 — parent-metabolite / topology assembly.**
Using `screen_result.links`: if a link exists and the metabolite has its own parameters, build a `metabolite` block and record the `link_parameter` (`Kfm`/`Fm`/formation clearance) as a typed field — never fold it into an unrelated clearance. Map the topology to a template id: 0 links/1 compound → 1C/2C/3C; link + metabolite params → parent-metabolite; ≥3 linked compounds or interconversion → `route_to_review`. Ensure each parameter is tagged with the compound it belongs to (allopurinol vs oxypurinol), never merged.

**Step 8 — internal-consistency pre-checks (deterministic; hand off failures to validate()).**
Before emitting, run cheap structural checks and record results (do not fix values):
- reference individual (all covariates at reference) reproduces the tabulated typical values (round-trip);
- `$THETA` values match the paper's final-table values (control-stream cross-check) — mismatch ⇒ wrong run or theta misbinding;
- units are dimensionally sensible for the canonical parameter (a clearance in `L`, or a rate constant in `L/h`, is a linking error);
- covariate `reference` values recover typical parameters.
Attach outcomes to `interpretation_flags`; genuine physics validation (half-life, CL vs blood flow, back-simulation) is `validate()`'s job.

### Rules and guardrails
- **Deterministic by default.** Unit canonicalization, parameter grouping, central/deviation merge, THETA binding, covariate value assignment are all code. The LLM is used only for (a) unresolved label→ontology linking and (b) classifying a covariate equation's *form* — both bounded, both value-free.
- **Never let the LLM produce or alter a number.** All values come from `transcribe()`.
- **Preserve provenance.** Every emitted parameter keeps its `source` coordinate(s) and both verbatim and canonical units.
- **Apparent-ness and compound identity are load-bearing** — always emitted explicitly, always flagged, never inferred silently.
- **Fail loud.** Unresolved labels (`NIL`), un-canonicalizable units, unbindable THETA indices, or `route_to_review` topologies set flags and, where structural, block promotion past `status: extracted` — they do not get guessed.
- **Emit `expression` strings as documentation only**; the structured `effects[]` are authoritative.

### Definition of done
For the two reference papers, `interpret()` must produce:
- **Van Wart:** one model, `parameterization: apparent`, `measured_compound: tolvaptan`; `parameters[]` = ka/Tlag/CL-F/Vc-F/CLd-F/Vp-F with RSE and IIV; CL/F and Vc/F each carrying a `power` weight effect (center **80**) plus `additive_shift` disease effects with the correct thetas; `bioavailability` as `power_of_dose` theta −0.111; `covariance` and `residual_error` populated; reference individual reproduces 16.0 / 111 / 9.31 / 66.5 etc.; the two Child-Pugh thresholds (≥6 for CL/F, ≥10 for Vc/F) kept distinct.
- **Vora (control stream):** `THETA` bound to named parameters via `$PK`, `$THETA` values matching the paper's table, per-compound parameter blocks for allopurinol and oxypurinol, and the `allopurinol→oxypurinol` link with `Kfm` typed as the link parameter; `parameterization` apparent-w.r.t.-Fm on the metabolite.

An output where a covariate effect is stored as an unparsed string, a value was produced by the LLM, apparent-ness or `measured_compound` is missing, or a THETA index is bound without the Step-8 cross-check passing, fails the contract.

## `interpret()` — ontology-bound revisions

The `interpret()` spec is *structurally* compliant — it has an entity-linking step (Step 2) in the right place — but it's written generically ("map to canonical parameter via pk_ontology") and never binds to this CSV's actual shape: the `parameter_id` Q-codes, the JSON synonym arrays, the units template, and the deliberate apparent/non-apparent pairs. Three things in the current Step 2/3/8 need to be made concrete against this file. Here is the repaired specification for those parts.

### Ontology contract (as implemented)
`pk_ontology` is the CSV at `data/inputs/pk_ontology/pk_parameters.csv`, columns `category_id, category_name, parameter_id, parameter_name, parameter_synonyms (JSON array), parameter_description, units`. `_load_ontology()` (LRU-cached) builds these indices at first use:
- `by_name`: normalized `parameter_name` → `parameter_id` (`_norm`: NFKC, lowercased, µ→u, whitespace-folded).
- `by_syn`: each parsed synonym (JSON-decoded, normalized) → `parameter_id`. **The synonym cell is parsed as JSON**, not as a string — it is a list.
- `dim`: `parameter_id` → the `units` template string, mapped to a pint dimensionality by `_ontology_pint_dim` for the C5 check.
- `apparent`: the APPARENT set (see Step 3, below), derived at load.
`NIL_ID = "Q100"` is the explicit no-match target (the CSV's NIL row).

### Step 2 (REVISED) — link `label_verbatim` → `parameter_id`, tiered
`link_parameter()` resolves each record to a Q-code, most-deterministic first (after `_norm_label_token` drops the column suffix, unit parens, and unicode-superscript footnote markers):
0. **Split-OCR special cases** — deterministic patterns for labels split by table OCR (`Cl 2 /F` → `Q69`, `Qp 2 /F` → `Q80`, `Cl 2` → `Q30`) resolved *first*, so they never collapse to CL/CL/F via fuzzy/substring matching.
1. **Exact** canonical/synonym match on the normalized label against `by_name` then `by_syn` (+ a subscript-fold retry so `CL_d/F` → `Q69`, not `Q22`). (`CL/F`→Q27, `Vc`→Q63, `Vp`→Q64.)
2. **Boundary-exact** substring match with a word-boundary constraint (bans the `cl` ⊂ `cl_d/f` hijack), then **fuzzy** match (`difflib`, cutoff 0.9) for typographic/unicode variants.
3. **Bounded LLM link** for residuals only: prompt = the verbatim label + its `role_hint`/unit + the full `{parameter_id: name}` list; the model must return one id **from the list or `Q100`**. Never free-form, never a value.
4. **`Q100` (NIL)** otherwise, flagged.
Emit per record: `parameter_id`, `parameter_name`, `category_id`, `class`, `link_method ∈ {special_case, exact, boundary, fuzzy, llm, nil}`, `link_confidence`, and **retain `label_verbatim`**. The verbatim label is never discarded — a mislink must remain auditable.

### Step 3 (REVISED) — derive apparent-ness from the linked Q-code, not the string
The ontology separates apparent from non-apparent: `CL`=Q22 vs `CL/F`=Q27; `V1`=Q63 vs `V1/F`=Q290; `V2`=Q64 vs `V2/F`=Q82; `Q`=Q30 vs `Q/F`=Q69; `V`=Q61 vs `V/F`=Q76. The apparent set is **derived at ontology load**, not hand-maintained: `apparent = {pid for pid, row in id_row if parameter_name endswith "/f" or "apparent" in parameter_name}`. Set the model's `parameterization` from **which id linked**: if any structural parameter linked to an apparent id → `parameterization: apparent`. This replaces string-sniffing for `/F` with an ontology-grounded decision, and it is the highest-consequence flag, so also emit it to `interpretation_flags`. The related C7 coherence check uses the equivalent `_STRUCTURAL_IDS`/apparent split. (Metabolite apparent-w.r.t.-Fm remains a separate note, since the ontology has no `/Fm` variants — see gaps.)

### Step 8 (REVISED) — add the ontology dimension check
After unit canonicalization, for each linked record compare the canonical unit's **dimension** to `dimension_of[parameter_id]`. Mismatch (e.g. a value linked to `CL/F`=Q27 but carrying `L`, not `L/time`) ⇒ flag as `unit_dimension_mismatch` — it signals either a bad link or a bad transcription. This is a free, deterministic validator the CSV's `units` column enables; add it alongside the existing round-trip and THETA cross-checks.

### Unchanged but reaffirmed
- Linking lives in `interpret()`, never `transcribe()`. `transcribe()` may carry only a non-binding `ontology_hint`; it never emits a Q-code in place of the verbatim label.
- The LLM never produces or alters a number and never links outside the ontology's id set.
- NIL / `unit_dimension_mismatch` / low `link_confidence` set flags and block promotion past `status: extracted`; they are not guessed.

---

## `validate()` — specification (as implemented)

### Purpose
Closed-form sanity checks on each `interpret()` model — **no simulation, no ODE solving**, only arithmetic, eigenvalues, dimension and reachability checks. `validate_paper()` runs the C0–C8 suite, assigns a `provisional_status`, and routes failures. Reported target values (half-lives, AUC, Cmax) come from the `transcribe()` cache, not re-read from the PDF. Writes `papers/_validatev2.yaml`.

### The C0–C8 checks
- **C0 `C0_has_structural_params`** — buildable gate: ≥1 numeric, ontology-linked structural parameter (clearance/volume/rate/lag). Fail ⇒ nothing to build.
- **C1 `C1_half_life` / `_alpha` / `_beta`** — reported terminal (and distribution) half-life vs `ln2·V/CL` for 1C, or the 2C matrix eigenvalues. Skipped if no V/CL or no reported half-life.
- **C2 `C2_base_sign` / `C2_sign_*` / `C2_reference` / `C2_reconstruct` / `C2_center_consistency`** — base CL/V > 0; each covariate scenario stays positive; reference individual (all covariates at reference) reproduces the tabulated typical values (round-trip).
- **C3 `C3_cl_dose_auc`** — reported CL vs `Dose/AUC` where AUC is given.
- **C5 `C5_dimension`** — pint dimensionality of each structural parameter's canonical unit vs its ontology `units` class (a clearance carrying `L`, a rate constant where a clearance belongs). Per-body-weight (`/kg`, `/70 kg`) is stripped first so per-kg CL/V are not falsely flagged.
- **C6 `C6_cl_magnitude`** — CL below hepatic blood flow (~90 L/h) unless flagged extrahepatic.
- **C7 `C7_apparent`** — apparent-parameter coherence: if `parameterization: apparent`, all structural params must be apparent (no V/F mixed with V — the double-correction bug).
- **C8 `C8_topology`** — reachability: no orphan peripheral compartment (Vp needs Q), central volume present for multi-compartment models, metabolite `link_parameter` is ontology-linked (not NIL).

Numeric identity band is `_TOL = 0.25` (±25%).

### Scores + status + routing
`scores` = `provenance_completeness` (fraction of structural params with a `source`), `internal_consistency` (passed / applicable checks), `unlinked_fraction` (NIL structural params / total).

`provisional_status` (never promoted above `extracted`, never `curated`):
- **`rejected`** — C0 fail (empty model), or a structural failure: C5 dimension mismatch, C7 apparent-coherence, C8 orphan/unlinked metabolite, or negative CL/V (`C2_*_sign`). `route_to: human_review`.
- **`needs_review`** — soft failure: C1/C2_reconstruct/C2_reference/C3/C6 fail, OR `nil_n > 0` structural NIL (`route_to: ontology_gap`), OR nonlinear topology (`route_to: manual_model_class`), else `route_to: human_review`.
- **`extracted`** — all applicable checks pass → `route_to: engineer_replication` (the scholar's success ceiling).

> **Known triage rule** (repo memory): a model whose C0 fails (no numeric structural params) is auto-triaged `rejected` + `human_review`, *not* `needs_review`/`manual_model_class` — it is an extraction/evidence miss, not a model-classification task.

## `second_cross_check()` — specification (as implemented)

### Purpose
Extraction redundancy. Re-run only the **LLM-dependent** sub-steps (screen topology, transcribe spans, interpret link/covariate-form) with a genuinely different open-weight model, then reconcile deterministically. Deterministic steps (GROBID/JATS parsing, numeric/unit canonicalization, `validate()`) are *not* re-run — they are identical for the same paper. The reconciliation is arithmetic, never a third LLM judging.

### Mechanics
- Models: `DEFAULT_PRIMARY_MODEL = "qwen3.6:27b-q8_0"`, `DEFAULT_SECONDARY_MODEL = "qwen3.5:9b-q8_0"` (both overridable). The secondary run writes to `_screenv2__xcheck.yaml` / `_transcribev2__xcheck.yaml` / `_interpretv2__xcheck.yaml` (the `__xcheck` suffix never clobbers the primary caches); the verdict goes to `papers/_xcheckv2.yaml`, and the primary `_interpretv2.yaml` records are stamped with the cross-check reliability.
- Field agreement (`_numeric_agreement`, rounding-aware): `exact` (equal or same to the fewer sig-figs) / `within_tolerance` (rel diff ≤ 1%) / `mismatch` / `only_one_extracted`.
- `status_effect`: **`elevate`** (all compared fields agree → reliability `confirmed`); **`flag`** (only descriptive fields — RSE, non-structural — disagree); **`block`** (a *structural* field disagrees: dose_compound, primary_analyte, links, a structural Q-code in `_STRUCTURAL_IDS`, or a covariate form → reliability `unconfirmed`).
- Toggle: `PK_SCHOLAR_XCHECK=0` disables it; auto-skipped when `out_dir` is set (single-model benchmark). Force on with `cross_check=True`.

## PD extractor — `scholarpd.py`

Mirrors the PK skeleton on the `pkpd_modeling` / `pd_effect` paper set. Entry point
`scholarpd_agent_extract(drug, ...)` returns `{stem::response_abbrev: model}` (one model per
biomarker). Stages and caches:

| stage | function | output | notes |
|---|---|---|---|
| retrieve | `retrieve_pd` | (uses `pubmed_results.yaml`) | ensures the PD paper set |
| relevance | `score_pd_relevance` | `_pd_relevance.yaml` | LLM 0–10 relevance + extractability |
| screen | `screen_pd` | `_screenpd.yaml` | `is_poppd`, `model_family`, `effect_direction/form`, `driver_compound`, `responses[]` |
| locate | `locate_pd` | `_locatepd.yaml` | `pd_block`, `pd_equation_source`, `driver_source` |
| transcribe | `transcribe_pd` | `_transcribepd.yaml` | verbatim PD grid; `fixed: true` when stated fixed (no RSE) |
| interpret | `interpret_pd` | `_interpretpd.yaml` | keyed `{stem}::{response_abbrev}`; resolves the PK driver from `_interpretv2.yaml`; tags each parameter's `unit_system` (EC50 → driver concentration, E0/R0 → response) |
| validate | `validate_pd` | `_validatepd.yaml` | closed-form P1–P12; **structural** P6 (EC50 dimension == driver concentration) and P11 (driver resolvable) |
| cross-check | `second_cross_check_pd` | `_crosscheckpd.yaml` | blocking set: driver_compound, effect_form/direction, model_family, EC50 unit_system |

Parameters use PD ontology Q-codes: `Q320` Emax, `Q321` EC50, `Q322` IC50, `Q324` E0/baseline,
`Q325` Hill, `Q326` Ke0, `Q327` Kin, `Q328` Kout, `Q331` KD, `Q336` R0. Model families:
`emax`, `sigmoid_emax`, `linear`, `log_linear`, `effect_compartment`, `indirect_response_i–iv`,
`transduction`, `tolerance`, `disease_progression`, `tmdd`, `tte`, `categorical` — the last two
route to `route_to_review` (no closed-form template). PD endpoint vocabulary is linked via
`data/inputs/pk_ontology/pd_endpoints.csv`. CLI: `--backend/--model/--secondary-model/--ollama-url/
--grobid-url/--stages/--screen-threshold/--force`.

## PGx extractor — `scholarpgx.py`

Mirrors the skeleton on the `pharmacogenomics` / `pgx_poppk` / `pgx_pk_effect` /
`clinpgx_citations` set. Entry point `scholarpgx_agent_extract(drug, ...)` returns
`{stem::gene::parameter_id: effect}` (safety alleles keyed `{stem}::{gene}::safety`).

| stage | function | output | notes |
|---|---|---|---|
| retrieve | `retrieve_pgx` | (+ `sources/cpic.yaml`) | injects ClinPGx citations, publishes the CPIC reference |
| relevance | `score_pgx_relevance` | `_pgx_relevance.yaml` | relevance + `quantitative` flag (fitted effect vs association-only) |
| screen | `screen_pgx` | `_screenpgx.yaml` | `is_pgx`, `genes[]` (gene/variants/mechanism/affected_process/target_parameter_hint), `effect_basis`, `guideline_ref` |
| locate | `locate_pgx` | `_locatepgx.yaml` | `effect_table` (drug-PK by genotype), `evidence_only_tables`, `genotype_phenotype_source` |
| transcribe | `transcribe_pgx` | `_transcribepgx.yaml` | per-phenotype θ rows; identifies `reference_phenotype` (θ=0 / "ref") |
| interpret | `interpret_pgx` | `_interpretpgx.yaml` | keyed `{stem}::{gene}::{parameter_id}`; attaches `categorical_fractional` θ per phenotype to the matching PK/PD parameter (family-aware); AUC/Cmax exposure inverted to a CL effect; resolves `phenotype_map` (paper-defined / standardized CPIC / genotype-defined / unresolved); **safety alleles (HLA-*) → `safety_flags`, never a θ** |
| validate | `validate_pgx` | `_validatepgx.yaml` | closed-form G1–G9; **structural** G2 (target Q-code exists), G7 (phenotype map resolved), G8 (safety allele carries no θ covariate) |
| cross-check | `second_cross_check_pgx` | `_crosscheckpgx.yaml` | blocking: mechanism, target_parameter_id, reference_category, applies_to, safety-vs-covariate |

Mechanism routing: metabolism/transport/formation → a PK parameter; target → a PD parameter;
safety_allele → `safety_flags`. CLI matches scholarpd.

## Review-secondary extraction — `review_params.py`

A review is not a population model, so `screen()` rightly drops it — but reviews and descriptive
papers *consolidate* literature reference values that can gap-fill a primary model. Two entry
points:

- **`extract_review_params(drug, ...)`** — verbatim `{parameter, value, unit}` extraction (LLM,
  `_REVIEW_SYSTEM`, ontology-linked via `v2.link_parameter`) from **review papers** (title matches
  a review/monograph/"pharmacology of" regex) **plus descriptive-PD papers** (PD-set stems where
  `is_poppd != yes`). Writes `papers/_review_params.yaml`, keyed by stem, tagged
  `provenance: review-secondary` / `pd_descriptive-secondary`.
- **`consolidate_review_models(drug, ...)`** — `build_review_pk_model()` assembles a validate-gated
  1C/2C model from the review values (derives V from CL and t½: `V = CL·t½/ln2`; apparent vs
  mechanistic from whether CL/F or CL was reported), then **gap-fills** the primary
  `_interpretv2.yaml` records family-by-family (CL, V, V2, Q, KA, TLAG), *skipping any family the
  primary already has*. Gap-filled params are tagged `link_method: review_gapfill`.

**Primary always wins.** After gap-fill the model is re-validated; if a stem that was `extracted`
drops below `extracted`, the gap-fills for that stem are stripped and it is re-validated
("reverted — primary wins"). Re-runs are idempotent: prior `review-secondary` models and
`review_gapfill` params are removed before rebuilding. CLI:
`--backend/--model/--ollama-url/--grobid-url/--force`.

---

## Ontology gaps that will force NIL — fix these or the model params won't link

The CSV covers NCA metrics and standard popPK disposition well. Of the four *model-level* parameters flagged in the original spec, two are now resolved and two remain a gap (NIL is `Q100`):

- **`ka` (absorption rate)** — RESOLVED. Has its own id `Q49` (synonyms `ka`, `ka/f`); linked as `class: rate`.
- **`Tlag` (absorption lag)** — RESOLVED. Has its own id `Q83` (synonyms `tlag`, `t lag`, `alag`, `lag time`); linked as `class: time`. Both `Q49` and `Q83` are in `_DISPOSITION_IDS` (build-able structural set).
- **`Kfm` / formation rate constant** — STILL a gap. The parent→metabolite link parameter has no Q-code; a metabolite `link_parameter_id` that lands on NIL is caught by the C8 topology check (`route_to: ontology_gap`).
- **`Fm` (fraction metabolized)** — verify/extend; distinct from `fe`.

Until `Kfm`/`Fm` get codes, parent-metabolite link parameters NIL and route to `ontology_gap`; single-analyte disposition, absorption and lag now link cleanly.

## Net

These revisions are now implemented: the tiered link against `parameter_id` with retained verbatim labels and split-OCR special cases (`link_parameter()`, Step 2); apparent-ness derived from the load-time apparent set (Step 3); and the dimension check via pint against the `units` column (the C5 validate check, Step 8). `ka` (`Q49`) and `Tlag` (`Q83`) now have their own ids; the remaining ontology gap is `Kfm`/`Fm` for parent-metabolite links, which NIL to `Q100` and route to `ontology_gap` until coded.


## unit normalization — vendored third-party library (as implemented)

`interpret()` loads the vendored normaliser at `third_party/units_normalization/units_normalisation.py` via `_unit_normaliser()` (LRU-cached `importlib` load of `normalise_unit_with_split`), and uses **pint** separately for dimensional validation (`_ureg()`, `_unit_pint_dim`, `_ontology_pint_dim`). The two are distinct concerns and the code keeps them separate — string equality for the aggregation key vs. dimensional class for the C5 check.

Behaviour and guards in the current code:
- **Malformed-result guard.** `_bad_canonical()` rejects an empty result or one leaving a stray operator token (`[.]`/`[·]`/`[*]`/`[x]`/`[×]`); on failure the pipeline falls back to the verbatim unit rather than dropping the value. This covers the original "stray operator token" and shredded-compound-unit failure modes.
- **Unit pre-normalisation.** `_prenormalize_unit()` runs before tokenising; `_norm()` folds `µ→u`, en/minus dashes, and `·`, so ASCII micro forms (`ug`, `um`, `ul`) and unicode variants normalise consistently.
- **Per-body-weight stripping.** `_unit_pint_dim()` strips a `/kg` / `/70 kg` suffix before the dimension check, so weight-normalised `ml/h/kg` (clearance) and `l/kg` (volume) are not falsely flagged as a `[mass]` error (`engineer_agent` recovers the absolute value via the reference weight).
- **Dimension source.** `_ontology_pint_dim()` maps the ontology `units` template words (`concentration`, `volume`, `mass`, `time`, `amount`, `area`, …) to pint base dimensions; when the CSV `units` cell is blank for an apparent param (e.g. `CL/F`) it infers the class from the name (`clearance → volume/time`). Empty/`%`/ratio/IU → dimensionless → C5 skipped.

**Retained invariant:** `mg·h/l` and `h·mg/l` canonicalise to the same string, so `unit_canonical` is a stable cross-study aggregation key. Known limitation (not blocking): the `sample_units_*` helpers in the vendored file pull in **pandas**; only the stdlib-`re` core (`standardise_unit_string`, `normalise_unit_with_split`) is on the hot path.

## `interpret()` — unit-handling revisions

> **As implemented:** design rationale for wiring in the vendored unit normaliser. In the code the `dimension_of_unit` role is filled by **pint** (`_unit_pint_dim` / `_ontology_pint_dim`), not a bespoke resolver — see the "unit normalization" section above for the current-code behaviour.

 `interpret()` spec to wire in the vendored unit normaliser.

### New dependency
Add `unit_normaliser` (vendored `units_normalisation.py`, patched per its checklist) and `dimension_of_unit` (a separate dimension resolver — pint or a small map). These are two distinct tools: the normaliser gives **canonical-string equality**, the dimension resolver gives **dimensional class**. `interpret()` needs both.

### Step 1 (REVISED) — canonicalize AND dimension-check units
For every record, from `unit_verbatim` produce three fields, all retained:
- `unit_canonical` = `unit_normaliser.normalise_unit_with_split(unit_verbatim)` — the bracketed canonical string, used for equality/aggregation across studies.
- `unit_dimension` = `dimension_of_unit(unit_verbatim)` — e.g. `volume/time`, `(mass*time)/volume`, `1/time`, `mass/volume`.
- keep `unit_verbatim` unchanged (never discard the printed form).

Guards:
- If `normalise_unit_with_split` returns a malformed result (stray operator token, empty, or a known-bad pattern) → flag `unit_normalisation_failed`, keep verbatim, do not drop.
- If `dimension_of_unit` cannot resolve → flag `unit_dimension_unknown`.

Do **not** convert the value the pipeline reports to the user; canonical/dimension forms are for matching and validation only.

### Step 2 (unchanged placement) — linking still uses verbatim label
Linking maps `label_verbatim` → `parameter_id`; the normaliser is not involved in linking. But pass `unit_dimension` as an **extra signal** to the bounded LLM link fallback (a value in `volume/time` is more likely a clearance than a volume) — advisory only, never overriding an exact label match.

### Step 8 (REVISED) — ontology dimension check now concrete
After linking, compare `unit_dimension` against the ontology's `units` template for the linked `parameter_id` (`dimension_of[parameter_id]`, parsed from the CSV `units` column):
- match → pass.
- mismatch (e.g. linked to `CL/F`=Q27 but `unit_dimension` = `volume`, not `volume/time`) → flag `unit_dimension_mismatch` — signals a bad link *or* a bad transcription; route to review.
- ontology template empty (variance components, dimensionless PD params) → skip the check, no flag.

This is the free deterministic validator the CSV's `units` column enables, and it now has a concrete dimension to compare because Step 1 produces `unit_dimension`.

### New: cross-study aggregation key
When emitting a parameter, store `unit_canonical` as the **aggregation key** so the same parameter reported as `mg·h/l` and `h·mg/l` collapses to one bucket downstream. This is the normaliser's equality guarantee put to use — record it, don't recompute it later.

### Guardrails (additions)
- The normaliser is deterministic code; it never touches values, only unit strings.
- Both `unit_verbatim` and `unit_canonical` are always retained per parameter (verbatim for audit, canonical for matching).
- `unit_normalisation_failed`, `unit_dimension_unknown`, and `unit_dimension_mismatch` are flags that route to review; a structural parameter with a dimension mismatch blocks promotion past `status: extracted`.
- Normaliser output is a canonical *string*, not a dimension — never use it for the ontology dimension check; that's `dimension_of_unit`'s job. (This separation is the one integration mistake to avoid.)

### Definition of done (unit portion)
For the two reference papers: `CL/F` in `l/h` → `unit_canonical=[l]/[h]`, `unit_dimension=volume/time`, matches Q27's template `volume/time` (pass); `Vc/F` in `L` → dimension `volume`, matches Q290 (pass); a deliberately corrupted `CL/F` carrying `L` → `unit_dimension_mismatch` flagged. `mg·h/l` and `h·mg/l` for the same AUC produce identical `unit_canonical`.


## `validate()` (scholar agent) — specification

> **As implemented:** this is the design rationale; the concise "`validate()` — specification (as implemented)" section above is the current-code summary. In `scholarv2.validate_paper()` the checks are named `C0`–`C8` (C0 = the buildable gate added on top of the C1–C8 below), the numeric band is `_TOL = 0.25` (±25%), and results cache to `papers/_validatev2.yaml`. Statuses (`extracted`/`needs_review`/`rejected`) and routes (`engineer_replication`/`human_review`/`ontology_gap`/`manual_model_class`) match this spec.

### Purpose
Given the structured, ontology-linked model record from `interpret()`, judge its trustworthiness using **only closed-form arithmetic on the extracted parameters** — no model is built and no ODE is simulated. `validate()` computes checks, attaches results, assigns a provisional verification status, and routes failures. Simulation-based replication (Cmax/Tmax/VPC) is explicitly **out of scope** and deferred to the engineer agent. `validate()` never modifies extracted values; it reads and judges. This stage catches the error classes that closed-form identities can expose — the half-life/covariate-reference errors (`WT/70`) and the apparent-parameter double-correction (`Fm=0.2`) — before the record leaves the scholar agent.

### Inputs
- `model_record`: `interpret()` output — parameters with values, canonical units + dimension, covariate effects, IIV/residual, `parameterization`, `measured_compound`, links, template id, provenance, `interpretation_flags`.
- `reported_values`: quantities the paper itself tabulated (typical parameter values, reported half-lives, reported AUC/CL, reference-individual values), each with source coordinate. From `locate()`/`transcribe()`.
- `ontology`: for structural-parameter classification and dimension templates.

### Output
```yaml
scholar_validation:
  checks:
    - id: <name>
      status: pass | fail | skipped
      expected: <value|null>
      obtained: <value|null>
      ratio: <obtained/expected|null>
      tolerance: <band>
      source: <where expected came from>
      note: <one line>
  scores:
    provenance_completeness: <0-1>
    internal_consistency: <0-1>
    unlinked_fraction: <0-1>
  provisional_status: extracted | needs_review | rejected
  blocking_reasons: [<...>]
  route_to: none | human_review | ontology_gap | manual_model_class | engineer_replication
```

### Checks (all closed-form; none build or simulate a model)

**C1 — Half-life vs V and CL (eigenvalue form, no simulation).**
- 1C: `t½ = ln2 · V / CL`.
- 2C/3C: assemble the small rate matrix from V/CL/Q (all in one parameterization — use `interpret()`'s normalized values), compute its eigenvalues with `numpy.linalg.eigvals` (2×2 or 3×3 — linear algebra, not an ODE), take `t½ = ln2/|λ|` per phase.
- Compare to any reported half-life in `reported_values`. Fail beyond tolerance. If none reported → `skipped`.
*(This is the check that fails on the `WT/70` covariate-reference error.)*

**C2 — Reference-individual round-trip.**
Evaluate every covariate equation at its reference covariate values; result must reproduce the parameter's typical value. Pure arithmetic on the covariate schema. Fail → covariate-form or reference-value error.

**C3 — CL vs Dose/AUC (only if both reported).**
If the paper tabulates both AUC∞ and CL (or CL/F): assert `CL ≈ F·Dose/AUC∞` (definitional identity, no decay assumption). Fail → transcription error in one of them. If AUC not reported → `skipped`.

**C4 — AUC∞ closed-form sanity.**
`AUC∞ = F·Dose/CL` is exact for any linear structure and any absorption (oral included) — absorption changes AUC's shape, not its total. Compute it; if the paper also reports AUC∞, compare. **Do not** approximate Cmax or partial AUC by single-exponential decay — that is wrong for 2C/3C (α-phase dominates early exposure) and is out of scope here; those belong to the engineer's simulation.

**C5 — Dimension check.**
Each parameter's `unit_dimension` matches the ontology `units` template for its linked `parameter_id`. Mismatch on a structural parameter → likely link/transcription error.

**C6 — Clearance magnitude sanity.**
A *true* (non-apparent) clearance above hepatic blood flow (~90 L/h) without an extrahepatic-elimination flag → flag. Apparent clearance (`/F`) is exempt (F unknown).

**C7 — Apparent-parameter coherence.**
If `parameterization=apparent`, assert `F==1`, `Fm==1`, and no molar correction present in the record. Violation → the double-correction error. *(Catches `Fm=0.2` with pure flag logic, no model.)*

**C8 — Topology/link completeness (static, no simulation).**
Every compartment reachable from the dosing compartment (graph reachability on the edge list); no orphan compartments; if a metabolite block exists, its `link_parameter` (Kfm/Fm/formation clearance) is present and linked. Nonlinear topology (flagged `route_to_review` upstream) → `route_to: manual_model_class`.

### Scoring
- `provenance_completeness`: fraction of parameters sourced vs assumed vs generated (from `interpret()` flags).
- `internal_consistency`: fraction of applicable C1–C8 checks passed (skipped checks excluded from denominator).
- `unlinked_fraction`: NIL/known-gap parameters over total.
Keep separate; collapse only for ranking, always expose components.

### Status assignment and routing
- **`rejected`** — a structural closed-form check fails such that the model is wrong: apparent-coherence violation (C7), dimension mismatch on a structural parameter (C5), unreachable compartment (C8).
- **`needs_review`** — half-life identity fails (C1), reference round-trip fails (C2), CL/AUC disagree (C3), NIL on a structural parameter, or clearance-magnitude flag (C6). Route: NIL-on-known-gap → `ontology_gap`; nonlinear topology → `manual_model_class`; otherwise → `human_review`.
- **`extracted`** — all applicable closed-form checks pass. This is the scholar's success ceiling. Set `route_to: engineer_replication` so the engineer runs simulation-based validation next.

The scholar never assigns `curated` or `curated_candidate` — those require the engineer's replication and a human, both downstream.

### Rules and guardrails
- **No model construction, no ODE simulation.** Every check is a closed-form identity, an eigenvalue of a ≤3×3 matrix, a graph-reachability test, or a flag comparison.
- **Never mutate extracted values.**
- **Deterministic only** — no LLM decides pass/fail.
- **Do not gate on AUC agreement** — AUC∞ = F·Dose/CL is definitional, so it validates CL↔AUC consistency (C3/C4) but is not a discriminating fidelity metric; never score fidelity here (that's the engineer's job).
- **Do not approximate Cmax/Tmax/partial-AUC** by exponential decay; defer to the engineer.
- Every check records `expected`/`obtained`/`ratio`/`source`; `skipped` checks record a reason.
- A structural-check failure blocks promotion; a descriptive-metric issue flags without blocking.
- Always set `route_to: engineer_replication` on `extracted` records so simulation-based validation is not lost — the scholar's pass is provisional, not final.

### Definition of done
- **Van Wart (correct):** C1 passes (eigenvalue t½ 3.55/9.99 h vs reported 3.6/10.0); C2 reproduces 16.0/111/9.31/66.5; C7 satisfied (apparent, F=Fm=1); `provisional_status: extracted`, `route_to: engineer_replication`.
- **Van Wart with `WT/70` injected:** C2 fails (CL/F ≠ 16.0 at reference), C1 likely fails; `needs_review`, blocking_reason names the covariate-reference mismatch.
- **Vora with `Fm=0.2`:** C7 fails; `rejected`, double-correction cited.
- **Nonlinear `$DES` paper:** C8 routes `manual_model_class`, not scored as low consistency.

A scholar-side validation that builds a model, runs a simulation, approximates Cmax by exponential decay, gates on AUC, mutates a value, or assigns `curated` fails the contract.


## `second_cross_check()` (scholar agent) — specification

 > **As implemented:** the concise "`second_cross_check()` — specification (as implemented)" section above is the current-code summary. In `scholarv2` the internal verdict field is `status_effect ∈ {elevate, flag, block}` (mapped to reliability `confirmed`/`unconfirmed`); defaults are `DEFAULT_PRIMARY_MODEL="qwen3.6:27b-q8_0"` / `DEFAULT_SECONDARY_MODEL="qwen3.5:9b-q8_0"`; the secondary run caches to `_*v2__xcheck.yaml` and the verdict to `papers/_xcheckv2.yaml`; toggle `PK_SCHOLAR_XCHECK=0`.

 `second_cross_check()` — extraction redundancy across two open-weight models.


### Purpose
Run the extraction independently with a second model and reconcile the two results, so that disagreements on **what the paper says** are surfaced before the record leaves the scholar agent. This is extraction redundancy — "did we read the numbers right" — not model validation and not replication. Two independent extractions disagreeing is the cheapest available detector of transcription and linking errors, and open-weight models are cheap enough to run twice.

**Mandatory.** The cross-check runs on every modelled paper by default (disable only via the `PK_SCHOLAR_XCHECK=0` escape hatch; auto-skipped in the single-model benchmark). It does not gate promotion.

**Operator policy on the verdict (this overrides the earlier "never auto-resolve" stance):**
- **Agree** → mark the model reliability **`confirmed`** — the extraction is corroborated by two independent models.
- **Disagree** → the **first (primary) extraction is kept authoritative** (it is the more plausible reading; the second check simply *did not confirm* it). Mark reliability **`unconfirmed`** and record the disagreeing fields (path + both values). The disagreement is a *retry signal*, not a rejection: a **separate/downstream agent** consumes the `unconfirmed` records + their disagreeing fields to revise the scholar process or prompts and re-attempt the popPK extraction.
- **Secondary run unavailable/failed** → reliability **`unchecked`**; the primary extraction stands.

Reliability never changes the primary parameters nor the `validate()` status, and never reaches `curated` (that still needs the reviewer + a human).

### Models
- **Primary:** `qwen3.6:27b-q8_0` (already used by `transcribe()`/`interpret()`).
- **Secondary:** `qwen3.5:9b-q8_0`.
- Both configurable; defaults as above. The two must be *genuinely different* models (different family/size), not two runs of one — shared weights defeat the purpose.

### Scope
`second_cross_check()` re-runs only the **LLM-dependent** sub-steps of the pipeline, not the deterministic ones:
- the bounded LLM calls in `transcribe()` (span extraction where table geometry was insufficient),
- the bounded LLM calls in `interpret()` (label→ontology linking fallback; covariate-equation *form* classification),
- the compound-topology `screen()` output (dose vs analyte, links).
Deterministic steps (GROBID parsing, numeric-format parsing, unit canonicalisation, closed-form `validate()`) are **not** re-run — they're reproducible by construction, so a second pass adds nothing.

### Inputs
- `primary_result`: the full scholar output (records + interpreted model) produced with the primary model.
- `paper_artifacts`: the same GROBID text/tables and `locate_manifest` the primary pass used (identical inputs — only the model differs).
- `models`: `{primary, secondary}` identifiers.
- `tolerances`: numeric agreement bands (see below).

### Output
```yaml
cross_check:
  models: {primary: qwen3.6:27b-q8_0, secondary: qwen3.5:9b-q8_0}
  fields:                      # one entry per compared field
    - path: <record field, e.g. parameters[CL/F].value>
      primary: <value/label>
      secondary: <value/label>
      agreement: exact | within_tolerance | mismatch | only_one_extracted
      note: <one line>
  summary:
    n_compared: <int>
    n_agree: <int>
    n_mismatch: <int>
    agreement_rate: <0-1>
  status_effect: elevate | flag | block     # internal agreement verdict
  routes: [<disagreeing field paths>]        # retry hints for the downstream agent
```

The verdict is then folded onto the interpreted model (stored in `_interpretv2.yaml`) as:
```yaml
cross_check:
  reliability: confirmed | unconfirmed | unchecked
  authoritative: primary                     # first extraction wins on disagreement
  secondary_model: <id>
  agreement_rate: <0-1>
  disagreements:                             # empty when confirmed
    - path: parameters[CL/F].value
      primary: <value/label>
      secondary: <value/label>
      agreement: mismatch | only_one_extracted
```

### Algorithm

**Step 1 — second extraction.**
Re-run the LLM-dependent sub-steps with the secondary model on the *identical* inputs, producing `secondary_result` in the same schema as `primary_result`. Same prompts, same grammars, same ontology — only the model changes.

**Step 2 — align fields.**
Match records between the two results by a stable key: `(compound, linked parameter_id, source coordinate)` — not by list position, which can differ. Unaligned records (present in one, absent in the other) → `only_one_extracted`.

**Step 3 — compare, per field type.**
- **Numeric values** (parameter values, thetas, RSE): agree if equal, or within tolerance. Tolerance is *rounding-aware* — treat as agreement if they match to the smaller number of significant figures reported (e.g. `16.0` vs `16.00`), and `within_tolerance` if relative difference ≤ a small band (default 1%). Larger → `mismatch`.
- **Ontology links** (`parameter_id`): agree if same Q-code. Different Q-codes → `mismatch`. One NIL, one linked → `mismatch` (flag, don't auto-take the linked one).
- **Covariate form** (`categorical_fractional`/`power`/`additive_shift`/…): exact string match required; different form → `mismatch` (this determines the equation semantics, so it must agree).
- **Compound topology** (dose_compound, primary_analyte, links): exact match on names/relations; disagreement here is high-severity (it's the dose≠analyte distinction).
- **Apparent-ness** (`parameterization`): must match exactly — a disagreement means one model read `V/F` and the other `V`, which is the highest-consequence flag.

**Step 4 — classify each field's agreement** into `exact | within_tolerance | mismatch | only_one_extracted`.

**Step 5 — determine the agreement verdict, then the reliability.**
Internal `status_effect` (from the compared fields):
- **`elevate`** — all compared fields `exact` or `within_tolerance`.
- **`flag`** — any `mismatch`/`only_one_extracted` on a **descriptive** field only.
- **`block`** — any `mismatch` on a **structural/high-consequence** field (structural value, apparent-ness, compound topology, covariate form).

Map the verdict to the model's reliability (operator policy):
- `elevate` → **`confirmed`**.
- `flag` or `block` → **`unconfirmed`**, primary kept authoritative, disagreeing fields recorded as retry hints.
No verdict blocks promotion or rewrites the primary values — `flag`/`block` only distinguish *how severe* the unconfirmed disagreement is, for the downstream agent to prioritise.

### Rules and guardrails
- **On disagreement, keep the FIRST (primary) extraction authoritative** — it is the more plausible reading; the secondary merely failed to confirm it. Record both values and the disagreeing paths as a *retry signal* for a downstream agent (revise process/prompt, re-extract); never silently discard the mismatch, and never reject the primary on it.
- **Re-run only LLM-dependent steps.** Deterministic outputs are identical by construction; comparing them wastes calls.
- **Align by stable key, never by position.**
- **Rounding-aware numeric comparison** — do not flag `16.0` vs `16` as a mismatch.
- **Severity is informational.** Structural/apparent/topology mismatch → `block` verdict → `unconfirmed`; descriptive mismatch → `flag` verdict → `unconfirmed`. Neither gates promotion; both keep the primary authoritative.
- **Agreement raises confidence but is not proof.** Two models sharing a blind spot can agree and both be wrong; `confirmed` improves confidence but never reaches `curated` (that needs the reviewer + human).
- The check is **deterministic in its comparison logic** — the models extract, but the agreement verdict is arithmetic and rule-based, not a third LLM judging.

### Definition of done
- **Van Wart, both models correct:** all fields `exact`/`within_tolerance`; `status_effect: elevate`; `reliability: confirmed`; agreement_rate 1.0.
- **One model drops the `^−0.111` bioavailability exponent:** `bioavailability.theta` is `mismatch` (high-consequence) → `block` verdict → `reliability: unconfirmed`, primary's `−0.111` kept, the field logged in `disagreements` for the downstream agent.
- **One model links `Vc/F` to Q290, other to NIL:** `mismatch` on a structural link → `unconfirmed`, primary link kept authoritative.
- **Models disagree on a minor reported AUC subtype (descriptive):** `flag` verdict → `unconfirmed`, primary kept, low-priority retry hint.
- **One model reads dose_compound=allopurinol/analyte=oxypurinol, other collapses to one:** topology `mismatch` → `unconfirmed`, primary topology kept, flagged for the downstream agent.
- **Secondary model unavailable:** `reliability: unchecked`, primary stands, run does not abort.

A cross-check that auto-picks one model's value on mismatch, re-runs deterministic steps, aligns by position, flags `16.0` vs `16` as disagreement, or promotes to `curated` on agreement fails the contract.

# `scholarpd.py` — specification

> **As implemented:** the concise "PD extractor — `scholarpd.py`" section above is the current-code summary. This section is the fuller design rationale and Vora walkthrough. NIL is `Q100` (not `G100`); the PD parameter ontology ids in the code are the `Q320`–`Q336` range (`_interpretpd.yaml` keyed `{stem}::{response_abbrev}`), and the PD endpoint vocabulary lives in `data/inputs/pk_ontology/pd_endpoints.csv`.

## Purpose and relationship to `scholarv2.py`

`scholarv2.py` extracts **population PK** for a drug: retrieve papers → score relevance → `screen()` (compound topology) → `locate()` (final-model table) → `transcribe()` (verbatim rows) → `interpret()` (ontology linking, SI, covariates) → `validate()` (closed-form checks) → `second_cross_check()` (two-model agreement), writing `_*v2.yaml` per stage keyed by paper stem.

`scholarpd.py` extracts **population PD** from the same corpus with the same skeleton and the same guardrails. It is **not** a copy with a different noun: PD adds a mandatory dependency on a PK driver, an open-ended response variable, an unstandardised model-family set, and two coexisting unit systems.

**Hard DAG dependency:** `scholarpd` requires `scholarv2` to have run for the same drug — `interpret_pd()` cannot resolve `driver` without `_interpretv2.yaml`.

## CLI / API

```python
def scholarpd_agent_extract(
    drug: str, *,
    kb_dir: Path = Path("./knowledgebase"),
    backend: str = "ollama",
    model: str = "qwen3.6:27b-q8_0",          # primary
    secondary_model: str = "qwen3.5:9b-q8_0",     # cross-check
    stages: list[str] | None = None,           # subset; default all
    force: bool = False,
) -> dict
```
```bash
python -m scholarpd tolvaptan [--kb-dir ./knowledgebase] [--stages screen,locate] [--force]
```

Per-record error isolation (one bad paper never aborts the drug); skip-if-exists unless `--force`; artifacts are the resume points.

## Paths and outputs

Reads/writes under `{kb}/drugs/drug_{slug}/`:

| file | key | note |
|---|---|---|
| `papers/pubmed_results.yaml` | flat | **extend, don't duplicate** — append a `queries[]` entry with `type: population_pd` |
| `papers/_pd_relevance.yaml` | stem | mirrors `_pk_relevance.yaml` |
| `papers/_screenpd.yaml` | stem | |
| `papers/_locatepd.yaml` | stem | |
| `papers/_transcribepd.yaml` | stem → `records[]`, `extraction_notes[]` | |
| `papers/_interpretpd.yaml` | **`{stem}::{response_abbrev}`** | one paper may model several biomarkers |
| `papers/_validatepd.yaml` | `{stem}::{response_abbrev}` → `pd_validation:` | |
| `papers/_crosscheckpd.yaml` | `{stem}::{response_abbrev}` | |

The `::` keying mirrors `_review_params.yaml`'s `{stem}`-scoped records. PK keys by stem because one paper yields one PK model; **PD keys by stem+biomarker** because one paper can model SUA *and* blood pressure from the same driver.

## Reused unchanged from `scholarv2.py`

Import, don't fork: lawful acquisition chain (OA → Unpaywall → proxy → abstract-only; `restricted/` stays unshippable), GROBID TEI parsing and table-grid extraction, numeric-format parser, vendored `units_normalisation` + `dimension_of_unit`, the ontology loader (`by_name`/`by_synonym`/`dimension_of`), grammar-constrained LLM calls, per-record isolation, artifact caching.

## Stage deltas

**`retrieve()` — reuse, new query type.** Same PubMed machinery; add `type: population_pd` with PD terms (`pharmacodynamic*`, `PK/PD`, `PKPD`, `exposure-response`, `Emax`, `E-R`, `concentration-effect`, `indirect response`, `turnover`) AND'd with the drug's alias set. Papers overlap heavily with the PK query (Vora is one paper with both) — dedupe by PMID, reuse already-downloaded PDFs.

**`score_pd_relevance()` — new, mirrors `_pk_relevance`.** Emits `relevance`, `extractability`, `verdict`, `reason`, `scored_at`. Gate: `relevant: false` → stop.

**`screen_pd()` — new.** Flat YAML, pipe-delimited lists, `unknown` sentinel (same conventions as `screen()`). Emits:
```yaml
is_poppd: yes
model_family: emax | sigmoid_emax | linear | log_linear | effect_compartment |
              indirect_response_I|II|III|IV | transduction | tolerance |
              disease_progression | tmdd | tte | categorical
effect_direction: inhibition | stimulation
effect_form: additive | proportional | unknown
sequential_fit: yes | no | unknown
driver_compound: oxypurinol        # MAY DIFFER from the dosed compound
driver_unit_verbatim: ng/ml
responses:                          # one per line: name | abbrev | unit | type
  - serum uric acid | SUA | mg/dl | continuous
```
Prompt rule to state explicitly: *the driver may be a metabolite, not the dosed drug* (allopurinol dosed → oxypurinol drives). This is the PD analogue of `dose_compound ≠ primary_analyte`.

**`locate_pd()` — reuse `locate()` scoring, three additions.**
1. **Sub-table splitting.** PD parameters frequently share a table with PK (Vora Table 3 has a `PK model` block and a `PK/PD model` block). Select by **sub-header**, not whole table; emit `pd_block: {table_id, row_range}`.
2. **`pd_equation_source`** — the PD structural equation is far more often in prose/footnote than PK's. Locate it; without it `effect_form` is undecidable.
3. **`driver_source`** — pointer to the driver's PK parameters (same table, or a citation).

**`transcribe_pd()` — reuse `transcribe()` contract verbatim.** One addition: `fixed: true` when a value is stated as fixed rather than estimated (Vora `Emax = 1`, no RSE) — otherwise downstream will flag a missing uncertainty that doesn't exist.

**`interpret_pd()` — new linking + two new resolutions.**
- Link labels via the **PD parameter Q-codes** (`Q320`–`Q336`: Emax, EC50/C50, IC50, E0/baseline, Hill, ke0, kin, kout, KD, R0, …), extending toward slope, ktol, transduction, disease-progression, placebo, TTE and categorical params as the ontology grows. Same tiered exact → boundary → fuzzy → shortlisted-LLM → `Q100 NIL`.
- **`resolve_driver()`** — the critical new function:
  ```
  1. same-paper PK: _interpretv2.yaml[stem] exists?
     - driver_compound == parent           → link parameters[]
     - driver_compound == metabolite name  → link metabolite block   ← Vora
  2. cited PK paper: that stem in the KB?  → kind: cited_pk, resolved
  3. otherwise                             → kind: not_resolved  (blocks)
  ```
- **Tag each parameter's unit system** — `unit_system: driver_concentration | response`. `EC50` is in the *driver's* units (2590 ng/mL oxypurinol); `E0`/baseline is in the *response's* (4.61 mg/dL SUA). Never merge them.
- Set `effect_form`/`effect_direction`; `model_family` → `template_id`.
- Covariate effects use the **same closed form vocabulary** as PK (`categorical_fractional`, `linear_fractional`, `power`, `additive_shift`) — no new machinery.

**`validate_pd()` — closed-form only, no simulation.** The PK identities have no PD analogue; these replace them:

| id | check |
|---|---|
| P1 | `E(C=0) == E0`/baseline (round-trip) |
| P2 | `E(C=EC50) == E0 ± Emax/2` — also **discriminates `effect_form`** |
| P3 | `E(C→∞) → E0 ± Emax` |
| **P4** | **`R0 == kin/kout`** — turnover baseline identity; the PD analogue of `t½=ln2·V/CL`, and the one with real teeth |
| P5 | `t½,eq = ln2/ke0` vs any reported equilibration time |
| **P6** | **EC50 dimension == driver's concentration dimension**, not the response's |
| P7 | baseline covariate round-trip at reference covariates |
| P8 | direction coherence (inhibition lowers, stimulation raises) |
| P9 | positivity: `EC50>0`, `Hill>0`, `kout>0`; `Emax` sign matches direction |
| P10 | EC50 within the driver's observed concentration range → else flag extrapolation (advisory) |
| **P11** | **driver resolvable** |
| P12 | response unit dimension matches the biomarker vocabulary template |

**P6 and P11 are structural** — failure ⇒ `rejected`. `tte`/`categorical` families ⇒ `manual_model_class`. Statuses and routing identical to `validate()`: `extracted` + `route_to: engineer_replication`.

**`second_cross_check()` — reuse mechanism, new blocking set.** Re-run only LLM-dependent sub-steps with `qwen3.5:9b-q8_0`; align by `(response_abbrev, parameter_id, source)`; never auto-resolve a mismatch. Add to the **blocking** mismatch set: `driver_compound`, `effect_form`, `effect_direction`, `model_family`, EC50's `unit_system`. These change the model's meaning exactly as `parameterization` does in PK.

## Ontology prerequisite

The core Emax/turnover PD parameters (`Q320`–`Q336`) exist in `data/inputs/pk_ontology/pk_parameters.csv`. **Extend before running** for the families still uncoded — `slope`, `ktol`, `ktrans`, `n_transduction`, `alpha_progression`, `placebo_Emax` (transduction/tolerance/disease-progression), and `lambda_hazard`, `weibull_shape`, `logit_intercept`, `proportional_odds` (TTE/categorical) — else they NIL to `Q100`. The **PD endpoint vocabulary** is a separate axis (`data/inputs/pk_ontology/pd_endpoints.csv`: `id, name, synonyms, unit_template, LOINC`) — endpoints must not be forced into parameter Q-codes.

## Guardrails

- LLM confined to relevance, screen, label→ontology fallback, equation-*form* classification. Never produces a number.
- **Never infer `effect_form` from a table alone** — additive and proportional are indistinguishable there; require the equation, else flag `unknown`.
- **Never assume driver == dosed compound.**
- `fixed: true` params must not be flagged for missing RSE.
- A PD record with `driver.kind: not_resolved` is never `extracted`.
- Verbatim labels always retained; every value carries a `source` coordinate.

## Definition of done — `tolvaptan` and `Vora_2021`

For the allopurinol KB, `_interpretpd.yaml['Vora_2021::SUA']` carries `model_family: emax`, `effect_direction: inhibition`, `effect_form: proportional`, `driver{kind: pk_record, pk_stem: Vora_2021, driver_compound: oxypurinol, resolved_via: metabolite_block, driver_unit_verbatim: ng/ml, sequential_fit: true}`, `response{name: serum uric acid, abbrev: SUA, unit_verbatim: mg/dl, type: continuous}`; parameters `Q320 Emax=1 [fixed]`, `Q321 C50=2590 ng/ml [RSE 11.6, unit_system: driver_concentration]`, `Q324 baseline_SUA=4.61 mg/dl [RSE 5.64, IIV 13.3%, unit_system: response]` with `genotype categorical_fractional {CC:0, CA:0.354, AA:0.244}` + `SCr linear_fractional {center:0.78, theta:0.488}`, `residual proportional 7.67% CV`.

`_validatepd.yaml`: P7 reference (CC, SCr 0.78) → 4.61 ✓, CA → 6.24, AA → 5.73, SCr 1.78 → 6.86 (matching the paper's +35.4%/+24.4%/+48.8%); P6 C50 dimension = mass/volume = oxypurinol's ✓ (not mg/dL); P11 resolved, `driver_compound ≠ dose_compound` ✓; `provisional_status: extracted`, `route_to: engineer_replication`.

A run that links EC50 to the response's units, assumes the driver is the dosed compound, emits `extracted` with an unresolved driver, or keys `_interpretpd.yaml` by stem alone (losing multi-biomarker papers) fails the contract.

# `scholarpgx.py` — specification

> **As implemented:** the concise "PGx extractor — `scholarpgx.py`" section above is the current-code summary. This section is the fuller design rationale. NIL is `Q100`; PGx effects are keyed `{stem}::{gene}::{parameter_id}` (safety alleles `{stem}::{gene}::safety`); the diplotype→phenotype and safety-allele reference lives at `data/inputs/pgx/pgx_reference.yaml` (bundled CPIC/PharmVar subset), published per drug as `sources/cpic.yaml`.

## Purpose and relationship to `scholarv2.py` / `scholarpd.py`

`scholarv2.py` extracts population **PK**, `scholarpd.py` population **PD**. `scholarpgx.py` extracts **how a pharmacogene's variant CHANGES a PK or PD parameter**. Structurally this is **covariate extraction**: the output is a set of θ modifiers on named parameters, expressed in the SAME closed-form covariate vocabulary (`categorical_fractional` / `additive_shift` / `power`) already used by `interpret()`/`interpret_pd()`. It introduces **no new algebra**. What it adds:

- a **gene identity + diplotype→phenotype mapping layer** (per-gene, reusable across drugs);
- a **`mechanism` tag** that decides which parameter the θ attaches to and whether it is PK or PD (metabolism/transport/formation → PK; target → PD);
- **safety-allele handling** — HLA-type alleles predict hypersensitivity, not a parameter change → routed to `safety_flags`, never a θ.

**Hard DAG dependency:** `scholarpgx` requires `scholarv2` (and `scholarpd` for target-mechanism effects) to have run for the drug — an extracted θ must **attach to a parameter that already exists** in `_interpretv2.yaml` / `_interpretpd.yaml`. A θ on a non-existent parameter is `route_to_review` (blocks). If `_interpretv2.yaml` is missing the run aborts with a "run scholarv2 first" message.

## CLI / API

```python
def scholarpgx_agent_extract(
    drug: str, *,
    kb_dir: Path = Path("./knowledgebase"),
    backend: str = "ollama",
    model: str = "qwen3.6:27b-q8_0",          # primary
    secondary_model: str = "gpt-oss:120b",     # cross-check
    stages: list[str] | None = None,           # subset; default all
    screen_threshold: int = 5,
    cross_check: bool | None = None,           # None → env PK_SCHOLAR_XCHECK
    only_stems: set[str] | None = None,        # restrict to the pharmacogenomics paper set
    force: bool = False,
) -> dict
```
```bash
python -m pharmacolib.pk.scholarpgx warfarin [--stages screen,locate] [--force]
```

Returns `interpret_pgx` records keyed `{stem}::{gene}::{parameter_id}`. Per-record error isolation (one bad paper never aborts the drug); skip-if-exists unless `--force`; artifacts are the resume points.

## Paths and outputs

Reads/writes under `{kb}/drugs/drug_{slug}/`:

| file | key | note |
|---|---|---|
| `papers/pubmed_results.yaml` | flat | append a `queries[]` entry with `type: pharmacogenomics` (fetch_pubmed native `pgx=True`) + injected ClinPGx/PharmGKB citations |
| `sources/cpic.yaml` | — | read-only pointer to the bundled diplotype→phenotype + safety-allele reference (per-gene, reused across drugs) |
| `papers/_pgx_relevance.yaml` | stem | mirrors `_pk_relevance.yaml`, adds a `quantitative` flag |
| `papers/_screenpgx.yaml` | stem | `is_pgx`, `genes[]`, `effect_basis`, `guideline_ref` |
| `papers/_locatepgx.yaml` | stem | `effect_table`, `evidence_only_tables`, `genotype_phenotype_source`, `affected_parameter_source` |
| `papers/_transcribepgx.yaml` | stem → `records[]`, `extraction_notes[]`, `reference_phenotype` | |
| `papers/_interpretpgx.yaml` | **`{stem}::{gene}::{parameter_id}`** (safety: `{stem}::{gene}::safety`) | one paper → several gene×param effects (warfarin CYP2C9-on-CL AND VKORC1-on-EC50) |
| `papers/_validatepgx.yaml` | `{stem}::{gene}::{parameter_id}` → `pgx_validation:` | |
| `papers/_crosscheckpgx.yaml` | `{stem}::{gene}::{parameter_id}` | |

PK keys by stem (one paper → one PK model); PGx keys by **stem+gene+parameter** because one paper can carry CYP2C9→CL *and* VKORC1→EC50 from the same table.

## Reused unchanged from `scholarv2.py` / `scholarpd.py`

Import, don't fork: lawful acquisition chain, GROBID TEI parsing and table-grid extraction, numeric-format parser, the ontology loader and the tiered `link_parameter()`, grammar-constrained LLM calls, per-record isolation, artifact caching; plus `scholarpd`'s IO/format helpers (`_load_cache`, `_persist`, `_now`, `_flat_yaml`, `_int`, `_chk`).

## Stage deltas

**`retrieve_pgx()` — reuse, PGx query + reference publish.** Same PubMed machinery; the PGx corpus is `fetch_pubmed`'s native `pharmacogenomics` query (`pgx=True`, built there from the drug aliases AND genotype/phenotype/gene vocabulary). Papers overlap heavily with PK/PD — dedupe by PMID, reuse downloaded PDFs. Two extras: copy the bundled diplotype→phenotype + safety-allele reference into `sources/cpic.yaml` (read-only), and inject **ClinPGx/PharmGKB guideline-cited** primary papers into `pubmed_results.yaml` (curated PGx evidence, mostly disjoint from query hits, no extra API cost).

**`score_pgx_relevance()` — new, mirrors `_pk_relevance`.** Emits `relevance`, `extractability`, `verdict`, `reason` **plus `quantitative`** (yes/no — a *fitted* effect size θ vs an association only, e.g. "PMs had higher AUC"). Gate: `relevance ≥ threshold`.

**`screen_pgx()` — new.** Flat YAML, pipe-delimited, `unknown` sentinel. Emits:
```yaml
is_pgx: yes
genes:                       # one gene effect per line
  - gene | variants | mechanism | affected_process | target_parameter_hint
effect_basis:   phenotype | diplotype | allele_carrier | activity_score
guideline_ref:  CPIC | DPWG | PharmGKB | none
```
`mechanism ∈ {metabolism, transport, formation, target, safety_allele, unknown}`. Prompt rules stated explicitly: metabolism/transport/formation → a **PK** parameter, target → a **PD** parameter, `safety_allele` → **not a parameter** (HLA-B\*57:01); and *a prodrug's genotype effect is on FORMATION, not elimination* — don't assume elimination.

**`locate_pgx()` — new, score the effect table.** `_score_effect_table()` scores every gene-related table as the **drug-PK-by-genotype** effect source: rewards drug PK metrics (AUC/Cmax/CL/half-life/…) + a genotype stratification, and **penalises endogenous CYP-activity marker tables** (4β-hydroxycholesterol / cholesterol / vitamin-D — these report the phenotype *probe*, not the drug's exposure). Best-scoring table that actually carries a drug PK metric → `effect_table`; endogenous/descriptive tables → `evidence_only_tables`. Also locates `genotype_phenotype_source` (methods prose or a cited CPIC table). This fixes the failure mode of picking a CYP3A-activity table over the drug's own exposure table.

**`transcribe_pgx()` — reuse `transcribe()` contract, genotype-stratified path first.** `_parse_genotype_stratified_table()` recovers per-genotype **median** values from a transposed table (genotypes as column headers, values as `median (IQR)`) that the plain grid parser drops; it falls back to `_rows_to_records` for non-stratified tables. Captures `reference_phenotype` explicitly (θ=0 or a row labelled reference/baseline — a sign error follows from mis-identifying it). `fixed: true` for fixed-not-estimated effects.

**`interpret_pgx()` — attach θ, resolve phenotype map, route by mechanism.** One record per (gene, target parameter).
- **Safety alleles** (`mechanism=safety_allele` or gene starts `HLA`) → a `safety_flags` block (gene/allele/outcome/guideline from the bundled reference), keyed `{stem}::{gene}::safety`, `status: extracted`, `route_to: safety_context` — **never a θ**.
- **Parameter covariate.** `mechanism` → `applies_to` (metabolism/transport/formation → `pk`; target → `pd`).
  - **Primary path — genotype-stratified θ** (`_genotype_stratified_theta`): builds a real fractional θ per genotype vs a reference genotype (the most-populous stratum). For an **exposure** metric (AUC/Cmax ∝ 1/CL) the θ is **inverted to a clearance effect** and the target set to the CL family. Metric ranking: direct clearance > the *parent* drug's exposure > any exposure > volume (a metabolite's exposure and NIL non-PK metrics are last).
  - **Fallback — CPIC metabolizer rows**: normalize each row's phenotype label (`UM/RM/NM/IM/PM`, or a diplotype via the gene's `diplotype_phenotype` map) and read θ per phenotype.
- **Family-aware attachment** (`_family_attach`): a `CL/F`(Q27) or AUC-derived effect attaches to whichever clearance the drug's model actually carries (CL Q22 for IV, CL/F Q27 for oral); likewise V. Checked against `_existing_param_ids()` (the Q-codes present in `_interpretv2.yaml`/`_interpretpd.yaml`).
- **`resolve_phenotype_map()`** → `kind ∈ {paper_defined, standardized (CPIC diplotype→phenotype), genotype_defined (plain genotype/carrier labels — legitimate for transporter/association genes), partial, unresolved}`.
- Emits `form: categorical_fractional`, `reference_category`, `theta{}`, `exposure_inverted`, `phenotype_system`, `phenotype_map`, `combination: product`, `quantitative`, `attachment_resolved`.
- **Status (ordering matters):** no θ → `evidence_only` (never a fabricated θ); a SNP→adverse-**outcome** association (hepatotoxicity/ADR/susceptibility, detected by `_paper_outcome`) → `evidence_type: risk_association`, `route_to: safety_context`; a real θ that cannot attach → `route_to_review`.

**`validate_pgx()` — closed-form only, G1–G9.**

| id | check |
|---|---|
| G1 | reference phenotype has θ=0 (definitional) |
| **G2** | **target Q-code exists in the drug's PK/PD record** (structural) |
| G3 | mechanism ↔ target coherence (metabolism→CL/formation legal; target→PD potency/effect) |
| G4 | direction plausibility (a PM lowers metabolic clearance) |
| G5 | round-trip — skipped unless the paper tabulates per-phenotype parameter values |
| G6 | phenotype-set completeness vs the gene's standard categories |
| **G7** | **genotype→phenotype map resolved** (structural) |
| **G8** | **a covariate must not be a safety allele** (structural) |
| G9 | θ dimensionless for `categorical_fractional` |

**G2/G7/G8 are structural** → `rejected` + `human_review`. Soft failures (G1/G3/G4/G6) → `needs_review`. `evidence_only` stays `evidence_only`. All pass → `extracted` + `route_to: engineer_replication`. Safety-flag records: only G8 applies (it must be absent from `covariate_effects`).

**`second_cross_check_pgx()` — reuse mechanism, new blocking set.** Re-run only the LLM-dependent sub-steps (screen/transcribe/interpret) with `gpt-oss:120b` (suffix `__xpgx`); align by `{stem}::{gene}::{parameter_id}`; never auto-resolve a mismatch. **Blocking** mismatch set: `mechanism`, `target_parameter_id`, `reference_category`, `applies_to`, and safety-vs-covariate. Same operator policy as PK/PD (`elevate`→`confirmed`; `flag`/`block`→`unconfirmed`, primary authoritative; missing→`unchecked`). Toggle `PK_SCHOLAR_XCHECK=0`.

**`fold_pgx_pd_covariates()` — PGx→PD, unique to this module.** After validation, fold every *reliable* genotype→PD θ (`applies_to == pd`, `provisional_status == extracted`) into the drug's PD model(s) as a `covariate_effect` on the family-matched PD parameter (POTENCY: EC50↔IC50↔KD, EMAX, BASELINE…): a genotype-dependent sensitivity is exactly a covariate on potency/effect, and folding it is what carries it to the engineer. **Validate-gated and idempotent** — strips prior `source: pgx` effects first; if adding a covariate drops any PD model out of `extracted`, that model's pgx effects are reverted (the **primary PD model always wins**). Toggle `PK_SCHOLAR_FOLD_PD=0`.

## Ontology prerequisite

Reuse the same `data/inputs/pk_ontology/Data.csv` — no separate PGx parameter ontology, because a PGx effect *attaches* to an existing PK/PD Q-code rather than defining a new parameter. Attachment is **family-aware** (`_PARAM_FAMILY`): PK families `CL` (Q22/Q27/…), `Q`, `V`, `V2`, `FORM` (Q305/Q45), `KA` (Q49), `F`; PD families `POTENCY` (Q321 EC50 / Q322 IC50 / Q331 KD), `EMAX` (Q320/Q323), `BASELINE` (Q324 E0 / Q336 R0), `HILL`, `KE0`, `KIN`, `KOUT`. The **gene/phenotype axis is separate** — `data/inputs/pgx/pgx_reference.yaml` (bundled CPIC/PharmVar subset: `phenotypes`, per-gene `diplotype_phenotype` maps, `safety_alleles`), giving controlled phenotype ids `UM/RM/NM/IM/PM` (metabolizer) and `NS/SS` (target). The `Kfm`/`Fm` formation gap (see the PK ontology-gaps section) still applies to formation-mechanism effects.

## Guardrails

- LLM confined to relevance, screen, and the label→ontology fallback — it **never produces a number** (θ comes from transcribed table values or the deterministic genotype-ratio arithmetic).
- **Safety alleles → `safety_flags`, never a covariate θ** (enforced by G8).
- **Never fabricate a θ** — no per-genotype values ⇒ `evidence_only` (or `risk_association` for an adverse-outcome SNP paper).
- A θ must attach to an **existing** parameter (family-aware); an unattachable real θ ⇒ `route_to_review`, never `extracted`.
- The **reference category (θ=0) is never inferred** — it must be captured; missing ⇒ flag.
- A **prodrug's** genotype effect is on **formation**, not elimination.
- **Endogenous CYP-activity marker tables** (4β-OHC/cholesterol/vitamin-D) are `evidence_only`, never the drug-PK effect source.
- An **AUC/Cmax** genotype ratio is **inverted to a clearance effect** (∝1/CL) and flagged; a **multi-gene** genotype table flags the genotype→gene assignment as unverified.
- Verbatim labels always retained; every value carries a `source` coordinate.

## Definition of done — `warfarin` (CYP2C9 / VKORC1)

For the warfarin KB, `_interpretpgx.yaml` carries, from one paper, both `Warfarin_20xx::CYP2C9::Q22` — `mechanism: metabolism`, `applies_to: pk`, θ attached to the model's clearance family (`{NM: 0, IM: -0.30, PM: -0.55}`, `reference_category: NM`, `phenotype_map.kind: standardized`) — and `Warfarin_20xx::VKORC1::Q321` — `mechanism: target`, `applies_to: pd`, θ on the PD potency family, `phenotype_system: genotype`. An `HLA-B*57:01`-style row on any drug produces `{stem}::{gene}::safety` with a `safety_flags` entry and **no θ**. `_validatepgx.yaml`: G2 passes (both targets exist in the PK/PD records), G7 resolved, G8 satisfied → `extracted` + `route_to: engineer_replication`; a genotype→PD effect then folds into the PD model as a `source: pgx` covariate (reverted if it would drop that model below `extracted`).

A run that emits a θ on a parameter absent from the drug's PK/PD record as `extracted`, writes a safety allele into `covariate_effects`, fabricates a θ from an association-only paper, infers the reference category, or picks an endogenous-marker table as the effect source fails the contract.