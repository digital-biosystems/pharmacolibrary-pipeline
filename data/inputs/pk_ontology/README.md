## Provenance and licence

`pk_parameters.csv` started on 14/07/2026 from the PK ontology of
<https://github.com/v-smith/PK_Parameter_Entity_Linking> (`pk_ontology/pk_kb.csv`, also offered at
<https://www.pkpdai.com/pk_ontology>), MIT licence, Copyright (c) 2025 Vicky Smith; the licence text and
the list of our changes are in [`LICENSE`](LICENSE). The upstream project asks for no citation yet
(its README says "tbc"); cite it when it gives one.

`pd_endpoints.csv` carries codes from external vocabularies, used with their credits:
- LOINC codes: this material contains content from LOINC (<https://loinc.org>). LOINC is copyright
  Regenstrief Institute, Inc. and the Logical Observation Identifiers Names and Codes (LOINC)
  Committee, and is available at no cost under the license at <https://loinc.org/license/>.
- NCI Thesaurus codes (`ncit`): NCI Thesaurus, National Cancer Institute, used under CC BY 4.0
  (<https://creativecommons.org/licenses/by/4.0/>).

Changes to the upstream file:

- fixed lambda1, lambda2 unit = 1/time
- added PD, random-effect and residual-error parameter names
- extended from 76 to 162 parameters (metabolite, peripheral-compartment, dialysis, toxicokinetic codes)

## pd_endpoints.csv — PD response-variable vocabulary (v2, domain-decade scheme)

Resolved by `pharmacolib.pk.scholarpd.link_biomarker` (exact name/synonym → fuzzy →
`B0` when unknown; B0 is "unrecognised", never invented). A `_interpretpd.yaml` record's
`response.biomarker_id` points here.

Columns: `biomarker_id,name,category,synonyms,unit_template,loinc,ncit,direction`
- `category` — domain (cv_hemodynamic, renin_ace, metabolic_glycemic, metabolic_lipid, renal,
  hepatic, hematology_coag, inflammation, endocrine, oncology_readout, pain, antiviral,
  respiratory, oxidative_stress, anesthesia, physiologic, cv_ecg, renal_metabolic).
- `synonyms` — JSON array; matched case/space-insensitively.
- `unit_template` — dimension the response magnitude must match.
- `loinc` — LOINC code (labs/vitals/measurements) where applicable.
- `ncit` — NCI Thesaurus code. **Column added; values to be curated** from the NCIt browser
  (covers the non-lab endpoints — oncology readouts, pain, physiology — that LOINC does not).
- `direction` — `increase_is_benefit` / `decrease_is_benefit` (for interpreting the PD effect sign).

### ID scheme (v2)
Domain-grouped by tens; `B1–B9` kept for the most-used (uric acid, SBP, DBP, MAP, HR, QT,
glucose, HbA1c, LDL). New decades: `B10–B19` CV hemodynamics, `B20–B29` renin–ACE, `B40` lipids,
`B50` renal, `B60` hepatic, `B70–B79` hematology/coag, `B80` inflammation, `B90–B99` endocrine,
`B100–B119` oncology readouts, `B120–B129` pain, `B130` antiviral, `B140` respiratory, `B160`
oxidative stress, `B170–B179` anesthesia/physiologic. Overflow continues at `B100–B199` etc.

### v1 → v2 migration
`biomarker_id_map.yaml` maps only the old `B10–B18` (INR/ANC/platelets/creatinine/ALT/CRP/
prolactin/pain/FEV1) to their new domain ids; `B1–B9` and `B0` are unchanged. Sources `{B10..B18}`
and targets `{B50,B60,B70,B71,B72,B80,B90,B120,B140}` are disjoint, so
`python -m pharmacolib.pk.migrate_biomarkers` is idempotent (re-runnable, and picks up
records a still-running scholarpd writes with the old ids). Add `--benchmarks` to migrate the
benchmark overlays too.

NOTE: migration remaps already-matched ids only. Records currently at `B0` (unrecognised under
v1's small ontology) are NOT reclassified — re-run scholarpd so `link_biomarker` re-resolves them
against the expanded v2 vocabulary.
