"""export/data_dictionary.py — DATA_DICTIONARY.md and data_dictionary.yaml of the research release.

What is generated from code (so it follows the pipeline):
  * the screen answers' fields and defaults — the pydantic schemas of `pk.screen_schema`;
  * allowed values — `status_vocab`, the PD model families and PGx mechanisms of the scholars,
    the paper classes of `scholarv2`;
  * the reviewer and validate check ids — scanned from the sources that emit them
    (`check_ids_in_code`), and a test fails when one has no definition here;
  * the Q parameter ids with canonical name, category and SI-dimension — the ontology CSV the
    pipeline reads (`data/inputs/pk_ontology/pk_parameters.csv`);
  * the flat tables' columns and types — `export.release_tables`.
What is authored here: the meaning of each field, units and the naming convention.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import yaml

from pharmacolib import paths, status_vocab
from pharmacolib.export import release_tables as rt

SRC = Path(__file__).resolve().parents[1] / "pk"

LAYOUT = {
    "roots": {"drugs/drug_<slug>/": "drugs with a WHO ATC code",
              "drugs_non_atc/drug_<slug>/": "drugs without one (investigational compounds, ions …)"},
    "slug": "'drug_' + the lower-cased generic name with every run of non-alphanumerics replaced by '_'",
    "folder": {"manifest.yaml": "names, synonyms, brands, ATC codes and database identifiers",
               "_stage_stamps.yaml": "per stage (scholar, engineer, reviewer): finished_at, git and git_url "
                                     "(the commit of the pipeline repository the stage ran on; a stage "
                                     "that ran before that repository began names its first commit), "
                                     "development_commit (only then: the commit of the retired "
                                     "development history, '+dirty' when the working tree differed), model",
               "papers/": "pubmed_results.yaml, `<Author>_<Year>[_<n>]_metadata.yaml` (bibliographic record "
                          "and licence evidence of each paper) and the stage files below",
               "models/": "generated simulation models (Modelica, SBML, CellML, MATLAB, FMU), the scripts "
                          "that run them (Python, MATLAB) and their parameter payloads; BSD-3-Clause",
               "sim/": "simulation results of the generated models",
               "extracted/": "chart readings (`<paper>_figure_<n>_chart_data.json`)",
               "sources/": "cpic.yaml, pubchem_molar_mass.yaml"},
    "stage_file_name": "`_<stage><scope>[__<reader>].yaml`",
    "scope_suffixes": {
        "v2": "popPK, staged scholar version 2 (screen → locate → transcribe → interpret → validate)",
        "pd": "pharmacodynamic (PD) models; the same stages, plus `_pd_summaries`, `_pd_relevance`",
        "pgx": "pharmacogenomic (PGx) gene effects; the same stages, plus `_pgx_relevance`",
        "biomarker": "biomarker-turnover review (`_reviewbiomarker.yaml`)"},
    "reader_suffixes": {
        "__xcheck": "the popPK stage re-run by the SECOND reader model (cross-check): `_screenv2__xcheck`, "
                    "`_transcribev2__xcheck`, `_interpretv2__xcheck`",
        "__xpd": "the same for PD (`_screenpd__xpd`, `_transcribepd__xpd`, `_interpretpd__xpd`)",
        "__xpgx": "the same for PGx (`_screenpgx__xpgx` …)",
        "__ix": "drug-interaction records (`pk.interactions`), a separate locate/transcribe run",
        "(none)": "the primary reader (the extraction model named in _stage_stamps.yaml)"},
    "verdict_files": {
        "_xcheckv2.yaml": "popPK cross-check verdicts (primary vs second reader), per paper/record",
        "_crosscheckpd.yaml": "PD cross-check verdicts", "_crosscheckpgx.yaml": "PGx cross-check verdicts",
        "_crosstruth.yaml": "comparison with hand-curated truth, for the curated panels only"},
}

_UNIT = "unit"
# stage file → spec: stage, produced_by, key, fields[(name, type, unit, allowed, description)]
STAGES = [
    {"file": "pubmed_results.yaml", "stage": "retrieve", "produced_by": "literature.fetch_pubmed",
     "key": "query name (population_pk, pkpd_modeling, pgx …)",
     "fields": [("hits", "list", "", "", "PubMed hits of the query: pmid, title, doi, year, rank"),
                ("total", "int", "", "", "hits PubMed reports for the query")]},
    {"file": "_pk_relevance.yaml", "stage": "relevance", "produced_by": "pk.screen (full-text popPK relevance)",
     "key": "`<paper>` = `<Author>_<Year>[_<n>]`",
     "fields": [("score", "int", "0–10", "", "relevance of the paper to popPK of this drug"),
                ("extractability", "int", "0–10", "", "how readable the parameter table is"),
                ("verdict", "str", "", "relevant | irrelevant", "decision"),
                ("reason", "str", "", "", "one sentence (cut for papers without a redistribution licence)"),
                ("species", "str", "", "human | animal | …", ""), ("p_nonhuman", "float", "0–1", "", "")]},
    {"file": "_screenv2.yaml", "stage": "screen", "produced_by": "scholarv2.screen",
     "key": "`<paper>`", "schema": "PopPKScreen",
     "fields": [("compounds", "list[dict]", "", "", "name, role (parent|metabolite|…), dosed, measured, has_parameters (yes|no|unknown)"),
                ("links", "list[dict]", "", "", "from, to, relation (metabolism|…), link_parameter"),
                ("n_subjects", "int | 'unknown'", "", "positive integer", "analysed subjects; never free text — a value that is not a count is 'unknown' (pk.leak_guard)"),
                ("screened_at", "str", "ISO 8601 UTC", "", "")]},
    {"file": "_locatev2.yaml", "stage": "locate", "produced_by": "scholarv2.locate",
     "key": "`<paper>`",
     "fields": [("final_model_source", "dict", "", "kind: table|text|none", "the table (id, confidence, reason) holding the final model's parameters"),
                ("per_compound_sources", "list", "", "", "parameter table per compound"),
                ("covariate_equations", "dict", "", "", "where covariate equations are printed"),
                ("random_effects_source", "dict", "", "", "where the variability estimates are"),
                ("validation_targets", "dict", "", "", "reported values the model is replicated against"),
                ("ambiguous", "bool", "", "", "the locator could not choose between tables")]},
    {"file": "_transcribev2.yaml", "stage": "transcribe", "produced_by": "scholarv2.transcribe (table parser; LLM only for prose)",
     "key": "`<paper>`",
     "fields": [("records", "list[dict]", "", "", "one verbatim cell/prose value each"),
                ("records[].label_verbatim", "str", "", "", "row label as printed, `row — column` for multi-column tables"),
                ("records[].value", "str", "as printed", "", "the number as printed; never converted"),
                ("records[].unit_verbatim", "str", "as printed", "", ""),
                ("records[].role_hint", "str", "", "structural | covariate | table_statistic | observation | validation", ""),
                ("records[].statistic", "str", "", "estimate | uncertainty | interval | expression | diagnostic | …", "role of the printed column"),
                ("records[].source", "str", "", "", "locator `<table id>:row<r>:col<c>` or a prose pointer"),
                ("table_evidence", "list", "", "", "which representation of each table was read")]},
    {"file": "_interpretv2.yaml", "stage": "interpret", "produced_by": "scholarv2.interpret",
     "key": "`<paper>` or `<paper>::<scenario>` (a covariate population of the same paper)",
     "fields": [("stem", "str", "", "", "the paper"), ("measured_compound", "str", "", "", "molecule the concentrations are of"),
                ("population", "str", "", "", ""),
                ("study_population", "dict", "", "", "label, age_class, n_subjects, condition, species"),
                ("topology_template", "str", "", "1C | 2C | 3C | parent_metabolite | …", "compartment structure"),
                ("parameterization", "str", "", "apparent | true | mechanistic", "apparent = per bioavailability (CL/F, V/F)"),
                ("parameters", "list[dict]", "", "", "see the parameter fields below"),
                ("iiv", "list[dict]", "", "", "inter-individual variability entries not attached to a parameter: target, value, statistic, rse_percent"),
                ("iov", "list[dict]", "", "", "inter-occasion variability"),
                ("residual_error", "list[dict]", "", "", "residual-error model terms"),
                ("covariance", "list[dict]", "", "", "correlations/covariances between random effects"),
                ("covariate_definitions", "dict", "", "", "covariate → reference and units"),
                ("metabolites", "list", "", "", "name, formed_from, site, n_cmt (PK_3M models)"),
                ("molar_masses", "dict", "g/mol", "", "per molecule: g_per_mol, source, evidence"),
                ("template_fit", "dict", "", "", "which Pharmacolibrary template the record fits"),
                ("status", "str", "", "see `statuses`", "provisional status (from validate)"),
                ("provenance", "dict", "", "", "source (table|abstract-only|review-secondary|…), model, modality"),
                ("interpretation_flags", "list[str]", "", "", "human-readable notes on what interpret did"),
                ("cross_check", "dict", "", "", "see the cross_check fields below")],
     "parameter_fields": [
         ("parameter_id", "str", "", "Q-code of the ontology; Q100 = no link, Q900 = equation variable", "canonical identity of the parameter"),
         ("parameter_name", "str", "", "", "canonical name of the Q-code"),
         ("name", "str", "", "", "display name"),
         ("category_id", "str", "", "G1…", "ontology category"),
         ("label_verbatim", "str", "", "", "the printed label, cut for closed papers if long"),
         ("compound", "str", "", "", "molecule the value belongs to ('' = the parent)"),
         ("value", "float | null", "as printed (`unit_verbatim`)", "", "reported value; null when only an expression is given"),
         ("value_expression", "str", "", "", "formula or value with its unit as printed"),
         ("value_kind", "str", "", "scalar | equation | not_reported", ""),
         ("unit_verbatim", "str", "as printed", "", ""),
         ("unit_canonical", "str", "display unit (L/h, L, 1/h, h …)", "", "canonical display unit; NOT SI"),
         ("unit_dimension", "str", "", "", "dimension class used for conversion"),
         ("unit_source", "str", "", "column | label | inferred_convention | inferred_* | inline", "where the unit came from"),
         ("value_si", "float | null", "SI (m3/s, m3, 1/s, s, kg/m3 …)", "", "value converted to SI; null when conversion failed"),
         ("dimension_ok", "bool | null", "", "", "unit dimension agrees with the Q-code's (null = not checked)"),
         ("iiv", "dict | null", "", "", "inter-individual variability of this parameter: value, statistic (SD when the column is a standard deviation; absent when the table says ω², CV or %), rse_percent, source"),
         ("rse_percent", "float | null", "%", "", "relative standard error of the estimate; only when the table says RSE"),
         ("uncertainty", "dict | null", "", "kind: RSE|SE|SD|CV|unspecified", "uncertainty as printed"),
         ("interval/ci_low/ci_high/interval_kind", "…", "same as value", "CI|IQR|range|percentile", "interval printed with the estimate"),
         ("link_method", "str", "", "exact | synonym | llm | space_fold | review_gapfill | …", "how the label was linked to its Q-code"),
         ("link_confidence", "float", "0–1", "", ""),
         ("source", "list[str]", "", "", "locators of the cells the value came from"),
         ("covariate_effects", "list", "", "", "covariate terms bound to this parameter"),
         ("origin_stem", "str", "", "", "the paper the value came from (differs from the record's for borrowed values)")]},
    {"file": "_validatev2.yaml", "stage": "validate", "produced_by": "scholarv2.validate (deterministic rules)",
     "key": "`<paper>`",
     "fields": [("scholar_validation.checks", "list[dict]", "", "", "id, status (pass|fail|skipped|advisory), expected, obtained, ratio, tolerance, source, note"),
                ("scholar_validation.scores", "dict", "0–1", "", "provenance_completeness, internal_consistency, unlinked_fraction"),
                ("scholar_validation.provisional_status", "str", "", "see `statuses`", ""),
                ("scholar_validation.blocking_reasons", "list[str]", "", "", ""),
                ("scholar_validation.route_to", "str", "", "", "which stage should look at it"),
                ("rules_version / interpret_hash", "str", "", "", "the rules and the interpret record the verdict is for")]},
    {"file": "_xcheckv2.yaml / _interpretv2.yaml::cross_check", "stage": "cross-check",
     "produced_by": "scholarv2.second_cross_check, review_params.second_cross_check_review",
     "key": "`<paper>` / `<paper>::<scenario>`",
     "fields": [("cross_check.reliability", "str", "", "confirmed | unconfirmed | unchecked", "single word every consumer reads"),
                ("cross_check.combined", "dict", "", "verdict: confirmed|majority|partial|disputed|unchecked", "verdict over DISTINCT reader models (n_readers), n_agree = readers that agree on everything, models = canonical model ids"),
                ("cross_check.agreement_rate", "float", "0–1", "", "fraction of compared fields the newest reader agrees on"),
                ("cross_check.primary_model / secondary_model", "str", "", "canonical id (`pk.model_ids`)", "the extraction model and the newest second reader"),
                ("cross_check.readers", "dict", "", "key = canonical model id", "per reader: status_effect (elevate|flag|block|secondary_empty|…), agreement_rate, n_compared, n_agree, checked_at, backend (serving service), model_raw (spellings seen), fields (the disagreeing ones)"),
                ("cross_check.disagreements", "list[dict]", "", "", "path (`values[Q315]`, `parameters[<label>].value`, `screen.primary_analyte` …), primary, secondary, agreement"),
                ("fields[].agreement", "str", "", "exact | within_tolerance | mismatch | only_one_extracted | skipped", "numbers are compared after normalising type, rounding, units and a relative tolerance; two equal values are never a mismatch")]},
    {"file": "_reviewv2.yaml", "stage": "review", "produced_by": "pk.reviewer_agent",
     "key": "`<paper>::<scenario>` (scenario `reference` for the base record)",
     "fields": [("review.review_schema_version", "int", "", "2", "version of this entry's layout; 2 added severity, units on checks, public_status, nullable replication_fidelity and the unsourced counts"),
                ("review.final_status", "str", "", "see `statuses`", "the reviewer's verdict (internal name)"),
                ("review.public_status", "str", "", "a `statuses.public_terms` label", "the public wording of final_status; reviewer_guidance.summary and review_narrative are written from it and never contradict it"),
                ("review.checks", "list[dict]", "", "ids in `check_ids`", "id, kind (identity|replication|covariate|construction|deviation|cross_check), status (pass|fail|skipped|not_run|reported_not_gated|advisory), severity (blocking|advisory), expected, obtained, expected_unit / obtained_unit (the unit of a numeric expected / obtained; T1 values are SI: kg/m3 for concentrations, h for times), ratio, tolerance, scenario, source, reason (machine-readable cause of a skipped / not_run entry), note, blocking_reason"),
                ("review.check_counts", "dict", "", "", "passed, blocking_fail, advisory_fail, skipped, not_run, reported_not_gated — a failure that can set a status is counted apart from one that cannot"),
                ("review.scores", "dict", "0–1", "", "provenance_completeness, internal_consistency, extraction_agreement (= cross_check.agreement_rate), replication_fidelity (null = not applicable: no value of the paper could be compared), construction_fidelity, _unsourced_fraction = unsourced_numerator / unsourced_denominator, taken over the structural disposition parameters T3_param_coverage counts plus the parameters the engineer defaulted that the record has no row for"),
                ("review.artifacts", "dict", "", "", "model, deviation, sim file names; targets = reference values that were actually compared (T1 / T2 pass or fail), targets_extracted = all reference values the scholar transcribed"),
                ("review.blocking_reasons / advisory_reasons", "list[str]", "", "", ""),
                ("review.route_to", "str", "", "scholar | engineer | none | …", ""),
                ("review.reviewer_guidance", "dict", "", "", "summary, detail, generated_by (template|model)"),
                ("review.restamped", "dict", "", "", "from, at, rule — a stored verdict re-stated by a later rule (no_paper_replication, identity_subject, xcheck_disputed)"),
                ("review.input_hash", "str", "", "", "the record and validation the verdict is for")]},
    {"file": "_interpretpd.yaml / _validatepd.yaml / _reviewpd.yaml", "stage": "PD", "produced_by": "scholarpd(_v3), reviewer_pd",
     "key": "`<paper>::<response>`",
     "fields": [("model_family", "str", "", "emax | sigmoid_emax | linear | log_linear | effect_compartment | indirect_response_i … iv | transduction | tolerance | disease_progression | tmdd | tte | categorical", ""),
                ("effect_form", "str", "", "", "additive | proportional | …"), ("effect_direction", "str", "", "stimulation | inhibition", "the drug's action"),
                ("driver", "dict", "", "kind: pk_record | cited_pk | conc_no_pk | dose_only", "what drives the effect"),
                ("response", "dict", "", "", "name, abbrev, unit, type"), ("pd_tier", "str", "", "fitted | descriptive", ""),
                ("parameters", "list[dict]", "", "", "same fields as the popPK parameters"),
                ("pd_validation", "dict", "", "", "checks P1…P12, status")]},
    {"file": "_interpretpgx.yaml / _validatepgx.yaml", "stage": "PGx", "produced_by": "scholarpgx",
     "key": "`<paper>::<gene>::<target Q-code>`",
     "fields": [("gene", "str", "", "HGNC symbol", ""), ("mechanism", "str", "", "metabolism | transport | formation | target | …", ""),
                ("applies_to", "str", "", "pk | pd", "which model the effect modifies"),
                ("target_parameter_id", "str", "", "Q-code", "parameter the genotype scales"),
                ("phenotype_map", "dict", "", "phenotype → coefficient", "relative to the reference phenotype"),
                ("reference_category", "str", "", "", "the phenotype the typical value is for"),
                ("form", "str", "", "", "multiplicative | additive | …"), ("status", "str", "", "extracted | evidence_only | route_to_review | …", "only `extracted` records are findings"),
                ("evidence_type", "str", "", "", "")]},
    {"file": "<paper>_metadata.yaml", "stage": "metadata", "produced_by": "literature.fetch_pubmed, literature.license",
     "key": "one file per paper",
     "fields": [("title, authors, year, journal, doi, pmid, pmcid", "str", "", "", "bibliographic record"),
                ("license", "str", "", "cc-by | cc-by-nc | … | none | unknown", "licence of the article"),
                ("license_evidence", "dict", "", "", "file_license (licence of the copy), basis (how it was matched), version, file_source"),
                ("license_checked", "str", "date", "", "when the licence was looked up"),
                ("oa_status", "str", "", "gold | hybrid | green | bronze | closed", "")]},
]

# definitions of check ids (prefix match when the id carries a suffix); scanned ids without an
# entry fail the test
CHECK_DEFS = {
    "C0_has_structural_params": "validate: at least one structural parameter was extracted",
    "C0b_disposition_core": "validate: a volume and a clearance/elimination parameter are present",
    "C0c_disposition_complete": "validate: the peripheral and metabolite parameters the topology needs are present",
    "C1_half_life": "validate: the half-life implied by CL and V agrees with a reported half-life (_alpha, _beta variants)",
    "C2_": "validate: covariate categories reconstruct (reference value, sign and centre of covariate effects)",
    "C3_cl_dose_auc": "validate: CL ≈ dose/AUC∞ when AUC is reported",
    "C4_auc_closed_form": "validate: closed-form AUC against the reported AUC",
    "C5_dimension": "validate: each structural parameter's unit has the dimension of its Q-code",
    "C5_unit_missing": "validate: a structural parameter has no unit",
    "C6_cl_magnitude": "validate: clearance is not above a physiological bound (apparent CL/F exempt)",
    "C7_apparent": "validate: apparent parameterisation is coherent (F = Fm = 1, no molar correction)",
    "C8_topology": "validate: every compartment is reachable and links are present",
    "C8b_metabolite_complete": "validate: each metabolite has a volume, a clearance and a formation parameter",
    "C9_phys_window": "validate: values lie in a physiological window",
    "T0_analyte_identity": "review: the record's V and CL are THIS drug's: fails for a biomarker's kinetics, or when the paper's subject is another drug and this one is a co-medication or covariate",
    "T0_driver": "PD review: the driver compound is the drug, a synonym or a metabolite",
    "T1_": "review: replication — the simulation against a value the paper reported (Cmax, Cmin,ss, Tmax, half-lives within ±25 %; AUC is reported, never gated; closed form and FMU for PD). Always present: a paper with no reference value gets one `not_run` entry (T1_replication, reason 'no reference values'); a value that cannot be compared is `skipped` with its precise reason",
    "T1b_fmu": "PD review: the template FMU reproduces the closed form",
    "T2_": "review: covariate scenarios exercised by the engineer, direction of effects (advisory)",
    "T3_": "review: construction — parameters covered, template matches topology, output is the measured compound, apparent parameters not double-corrected, rate constants converted, plausibility",
    "T4_defaults": "PD review: parameters left at convention defaults",
    "T6_deviations": "review: every deviation of the built model from the extracted record is documented and quantified",
    "X1_cross_check": "review: a second reader model does not contradict the extraction. skipped: no reader answered; fail: a reader contradicts a value (still different after numeric normalisation) and fewer readers back the first reading than contradict it, or the lowest reader's agreement (agreeing / compared fields) is below `xcheck_min_agreement` (0.5); pass: at least one reader answered, none contradicts, agreement reaches the threshold. pass (majority): readers contradict, but at least as many back the first reading (no contradiction, agreement at the threshold) and outvote them. A field only one reader extracted lowers the agreement but is not a contradiction. `obtained` reads: verdict; agreement (agreeing of compared fields, fields extracted by one reader only); readers without a contradiction of readers (models)",
    "B4_": "biomarker-turnover review: steady state and effect checks",
    "P": "PD sweep review: baseline, plateau, equilibration, direction, positivity, driver and response dimension (P1…P12)",
    "G": "PGx validate: reference, target existence, mechanism, direction, phenotype map and completeness, round trip, safety, θ dimension (G1…G9)",
}
CHECK_SOURCES = ("reviewer_agent.py", "reviewer_pd.py", "biomarker_turnover.py", "scholarv2.py",
                 "scholarpd.py", "scholarpgx.py")
_ID_RE = re.compile(r"\"((?:T[0-9]+[a-z]?|C[0-9]+[a-z]?|B[0-9]+|X[0-9]+|P[0-9]+|G[0-9]+)_[A-Za-z0-9_]+)\"")


def check_ids_in_code() -> list[str]:
    ids: set[str] = set()
    for f in CHECK_SOURCES:
        ids.update(_ID_RE.findall((SRC / f).read_text(encoding="utf-8")))
    return sorted(ids)


def check_definition(cid: str) -> str | None:
    for key, text in sorted(CHECK_DEFS.items(), key=lambda kv: -len(kv[0])):
        if cid.startswith(key):
            return text
    return None


def undefined_check_ids() -> list[str]:
    return [c for c in check_ids_in_code() if check_definition(c) is None]


def qcodes() -> list[dict]:
    path = paths.INPUTS / "pk_ontology" / "pk_parameters.csv"
    if not path.is_file():
        return []
    out = []
    with path.open(encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            if (r.get("parameter_id") or "").strip():
                out.append({"parameter_id": r["parameter_id"].strip(), "name": r.get("parameter_name"),
                            "category": r.get("category_name"), "category_id": r.get("category_id"),
                            "units": r.get("units")})
    out.sort(key=lambda r: int(re.sub(r"\D", "", r["parameter_id"]) or 0))
    return out


def screen_fields() -> dict:
    """Fields and defaults of the screen answers, from the pydantic schemas."""
    from pharmacolib.pk import screen_schema as ss
    out = {}
    for name in ("PopPKScreen", "PDScreen", "PGxScreen"):
        cls = getattr(ss, name, None)
        if cls is not None:
            out[name] = {f: {"type": str(fi.annotation).replace("typing.", ""),
                             "default": (None if fi.is_required()
                                         else fi.get_default(call_default_factory=True))}
                         for f, fi in cls.model_fields.items()}
    return out


def table_columns(collector=None) -> dict:
    desc = {
        "id": "record id (row number; `parameter.record_id` etc. refer to it)",
        "slug": "drug folder name", "kb_root": "drugs | drugs_non_atc", "generic_name": "", "atc_codes": "comma-separated",
        "drugbank_id": "DrugBank id (CC0 open data)",
        "paper_key": "doi:<doi> else pmid:<pmid> else stem:<stem>", "stem": "paper stem `<Author>_<Year>[_<n>]`",
        "license": "licence of the article", "file_license": "licence of the copy of the paper",
        "reviewer_status": "pk.reviewer_agent final_status (popPK) or reviewer_pd (PD); empty for PGx",
        "reviewer_label": "public wording of reviewer_status", "validate_status": "scholar validation status",
        "status_label": "public wording of validate_status (the status BEFORE review)",
        "final_status": "the status the project's website counts: reviewer_status where there is one, else validate_status",
        "final_label": "public wording of final_status",
        "record_key": "the website's id of the record this row belongs to: popPK `paper::scenario`, PD `paper::response`, PGx one id per paper and gene (a gene's effects are one record); empty for a row the website does not list on its own (a phenotype supplement is shown on its model's record)",
        "counted": "1 when the website counts this row as a record: it has a record_key and its final_status is not Rejected and has a public wording (PGx evidence_only, guideline_estimate, a record without a status are not counted); a row with an empty record_key is a phenotype supplement (a genotype scenario shown on its model's record) and is never counted, whatever its status. The headline counts in RELEASE.json `numbers` are the distinct (drug, domain, record_key) with counted = 1",
        "xcheck_verdict": "combined cross-check verdict: confirmed | majority (a contradicting reader outvoted) | partial | disputed | unchecked",
        "xcheck_agreement_rate": "0–1", "xcheck_n_readers": "distinct second-reader models",
        "xcheck_models": "canonical ids, ';'-separated",
        "value_verbatim": "value as printed", "unit_verbatim": "unit as printed",
        "unit_canonical": "display unit", "value_si": "value in SI (m3/s, m3, 1/s, s …); empty when not converted",
        "unit_si": "the SI unit `value_si` is in", "iiv_value": "inter-individual variability estimate",
        "iiv_statistic": "SD when the source column is a standard deviation", "iiv_rse_percent": "%",
        "rse_percent": "% relative standard error of the estimate", "source": "cell locators, ';'-separated",
        "doi": "", "pmid": "", "model_id": "id of the generated model in models/",
    }
    return {t: [{"name": c, "type": rt.SQL_TYPES.get(c, "TEXT"), "description": desc.get(c, "")}
                for c in cols] for t, cols in rt.TABLES.items()}


def build() -> dict:
    return {
        "layout": LAYOUT,
        "stage_files": [{**{k: v for k, v in s.items() if k not in ("fields", "parameter_fields")},
                         "fields": [dict(zip(("name", "type", "unit", "allowed", "description"), f))
                                    for f in s["fields"]],
                         **({"parameter_fields": [dict(zip(("name", "type", "unit", "allowed", "description"), f))
                                                  for f in s["parameter_fields"]]}
                            if "parameter_fields" in s else {})} for s in STAGES],
        "screen_schemas": screen_fields(),
        "statuses": {"public_terms": {k: {"label": v[0], "definition": v[2]}
                                      for k, v in status_vocab.TERMS.items()},
                     "internal_to_public": status_vocab.STATUS_TERM,
                     "order": list(status_vocab.ORDER)},
        "check_ids": [{"id": c, "definition": check_definition(c)} for c in check_ids_in_code()],
        "check_statuses": {"pass": "the check ran and passed", "fail": "the check ran and failed",
                           "skipped": "the check applies but could not be made (reason on the entry)",
                           "not_run": "the check does not apply because the input does not exist (T1: no reference value in the paper)",
                           "reported_not_gated": "a value is reported but never judged (AUC)",
                           "advisory": "PD only: a convention default that never sets a status"},
        "check_severity": {"blocking": "a failure can set or cap a status",
                           "advisory": "a failure is recorded and scored but never sets a status "
                                       "(T2 covariates of a popPK record, molar-mass notes, a reported-but-ungated metric)"},
        "reviewer_rules": {
            "needs_review cap": "a record whose cross-check is 'disputed', or whose agreement is below "
                                "`xcheck_min_agreement` (config/thresholds.yaml, 0.5), is at most needs_review "
                                "(X1_cross_check)",
            "majority vote": "a reader that contradicts the first reading is outvoted when at least as many "
                             "other readers back it (no contradiction, agreement at the threshold): the "
                             "cross-check is then 'majority' and passes X1",
            "reproduces needs a comparison": "curated_candidate / accepted_with_caveats only with a passed T1 "
                                             "replication check against a numeric value the paper reported; "
                                             "otherwise simulated",
            "status mapping": "rejected → Rejected; model_quarantined (built, but a core parameter stayed at its "
                              "library default, not shipped) → Needs review; needs_review, route_to_review → Needs "
                              "review; not_modelled (never built), not_simulated, engineer_replication, extracted "
                              "→ Not simulated; simulated → Simulated; accepted_with_caveats → Reproduces with "
                              "caveats; curated_candidate → Reproduces paper; curated → Curated (human only). "
                              "Quarantined records count as Needs review, not-built records as Not simulated; "
                              "both are counted records unless Rejected",
            "T0 subject": "T0 fails when the paper's subject is another drug: the title never names this drug and the "
                          "screen / relevance verdict says it is only a co-medication or covariate, or the record "
                          "measures a compound that is neither this drug nor one of its metabolites. A paper with no "
                          "metadata file is judged from the screen's words alone"},
        "parameter_ids": qcodes(),
        "tables": table_columns(),
        "units": {"verbatim": "as printed in the paper", "canonical": "display unit per parameter class "
                  "(L/h, L, 1/h, h, mg/L …)", "si": "SI base units: clearance and flow m3/s, volume m3, "
                  "rate constant 1/s, time s, concentration kg/m3; dimensionless values as they are; "
                  "`value_si` is empty when the unit could not be converted"},
    }


def to_markdown(dd: dict) -> str:
    L = ["# Data dictionary — Pharmacolibrary research dataset", "",
         "Generated by `pharmacolib.export.data_dictionary` from the pipeline's schemas and "
         "enumerations; `data_dictionary.yaml` holds the same content in machine-readable form.", "",
         "## 1. Folder layout and file names", ""]
    lay = dd["layout"]
    L += [f"* `{k}` — {v}" for k, v in lay["roots"].items()]
    L += [f"* Slug: {lay['slug']}.", "", "Per drug folder:", ""]
    L += [f"* `{k}` — {v}" for k, v in lay["folder"].items()]
    L += ["", f"**Stage file names:** {lay['stage_file_name']}", "", "Scope suffix (after the stage name):", ""]
    L += [f"* `{k}` — {v}" for k, v in lay["scope_suffixes"].items()]
    L += ["", "Reader suffix:", ""] + [f"* `{k}` — {v}" for k, v in lay["reader_suffixes"].items()]
    L += ["", "Verdict files:", ""] + [f"* `{k}` — {v}" for k, v in lay["verdict_files"].items()]
    L += ["", "## 2. Stage files", ""]
    for s in dd["stage_files"]:
        L += [f"### `{s['file']}` — {s['stage']}", "", f"Produced by `{s['produced_by']}`. Top-level key: {s['key']}.", "",
              "| Field | Type | Unit | Allowed values | Meaning |", "|---|---|---|---|---|"]
        for f in s["fields"]:
            L.append(f"| `{f['name']}` | {f['type']} | {f['unit']} | {f['allowed']} | {f['description']} |")
        if s.get("parameter_fields"):
            L += ["", f"Fields of each entry of `parameters` in `{s['file']}`:", "",
                  "| Field | Type | Unit | Allowed values | Meaning |", "|---|---|---|---|---|"]
            for f in s["parameter_fields"]:
                L.append(f"| `{f['name']}` | {f['type']} | {f['unit']} | {f['allowed']} | {f['description']} |")
        L.append("")
    L += ["### Screen answers (from the pydantic schemas)", ""]
    for name, fields in dd["screen_schemas"].items():
        L += [f"* `{name}`: " + ", ".join(f"`{k}` ({v['type']}, default {v['default']!r})" for k, v in fields.items())]
    L += ["", "## 3. Units", ""] + [f"* **{k}** — {v}" for k, v in dd["units"].items()]
    L += ["", "## 4. Statuses and checks", "", "Public terms:", ""]
    L += [f"* **{v['label']}** (`{k}`) — {v['definition']}" for k, v in dd["statuses"]["public_terms"].items()]
    L += ["", "Internal status → public term: " + ", ".join(f"`{k}`→{v}" for k, v in
                                                            dd["statuses"]["internal_to_public"].items()), "",
          "Check statuses: " + "; ".join(f"`{k}` {v}" for k, v in dd["check_statuses"].items()), ""]
    L += [f"* {k}: {v}" for k, v in dd["reviewer_rules"].items()]
    L += ["", "| Check id | Definition |", "|---|---|"]
    L += [f"| `{c['id']}` | {c['definition']} |" for c in dd["check_ids"]]
    L += ["", "## 5. Parameter ids (Q-codes)", "",
          "| Id | Name | Category | Units (dimension) |", "|---|---|---|---|"]
    L += [f"| {q['parameter_id']} | {q['name']} | {q['category']} | {q['units']} |" for q in dd["parameter_ids"]]
    L += ["", "The same table is the `qcode` table of the SQLite database.", "",
          "## 6. Flat tables (CSV and SQLite)", "",
          "Built from the cleaned stage files in the shards; counts are checked against them. "
          "`parameter.record_id`, `pd_record.record_id` and `pgx_record.record_id` refer to `record.id`.", ""]
    for t, cols in dd["tables"].items():
        L += [f"### `{t}`", "", "| Column | Type | Meaning |", "|---|---|---|"]
        L += [f"| `{c['name']}` | {c['type']} | {c['description']} |" for c in cols]
        L.append("")
    return "\n".join(L)


def write(out: Path, collector=None) -> dict:
    dd = build()
    (out / "data_dictionary.yaml").write_text(
        yaml.safe_dump(dd, allow_unicode=True, sort_keys=False, default_flow_style=False), encoding="utf-8")
    (out / "DATA_DICTIONARY.md").write_text(to_markdown(dd), encoding="utf-8")
    return dd
