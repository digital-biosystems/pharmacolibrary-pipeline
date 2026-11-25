# Open-access papers to curate as ground truth (ddd panel)

Generated 2026-11-22 from `knowledgebase/` with `zenodo_pack.open_stems(allow_nc=False)` (licence class
`redistribute` / `redistribute-nd`) and the stage outputs of the current KB. "open" = the full text ships in the
redistributable corpus. A benchmark on a machine with only that corpus can score only these papers.

## Where the panel stands

| drug | papers | open | truth papers | open truth |
|---|---|---|---|---|
| allopurinol | 179 | 19 | 4 | 0 |
| amoxicillin | 173 | 24 | 5 | 1 positive (Dubbelboer_2025) + Zhang_2025, a negative control (`expected: none`, imipenem paper) |
| brexpiprazole | 76 | 10 | 0 (draft only, closed paper) | 0 |
| clopidogrel | 203 | 22 | 1 | 0 |
| ibuprofen | 164 | 17 | 2 | 0 |
| metformin | 229 | 53 | 3 | 1 (Nikolaidis_2026) |
| semaglutide | 122 | 28 | 1 | 0 |
| tolvaptan | 135 | 10 | 1 | 0 |

Result: 2 positive open truth papers in the whole panel. 6 of 8 drugs have no open positive truth at all.

## Candidates per drug (priority order; domain = what to curate)

Priority A = curate first (human popPK/PK-PD with a parameter table, or a clear PD/PGx effect).
B = usable, narrower. C = only if the drug has nothing better.

### allopurinol (no open popPK paper exists in the folder)
- A  PGx  Fanning_2024 — MOCOS variants and inadequate response (1 PGx record extracted)
- A  PGx  Campbell_2025 — HLA-B*58:01 and allopurinol SCAR (nothing extracted yet; screen it first)
- B  PK/PGx  Meloche_2024 — GWAS of oxypurinol concentrations (never screened; oxypurinol exposure effects)
- C  PGx  Božina_2026 (ABCG2 review), Toksvang_2022 (ALL maintenance review), Pereira_2025 (case report)
- skip  Leander_2021 (verinurad model, allopurinol only a comparator)

### amoxicillin
- A  PK  van_2026 — child dispersible amoxicillin/clavulanate popPK, Table 2 (pipeline produced no record: gap)
- A  PK  Vegas_2021 — IV amoxicillin+clavulanate popPK (extracted, 4 IIV terms)
- A  PK  Wolie_2026 — IV amoxicillin for OPAT popPK (extracted, 4 IIV terms)
- A  PK  DAgate_2020 — neonatal sepsis popPK (extracted, 7 IIV terms)
- B  PK/PD  Lacampagne_2026 — pig popPK in drinking water (route_to_review, 5 PD records)
- B  PD  Cattrall_2019 — oral antibiotics for pyelonephritis, PK-PD target attainment (2 PD records)
- C  Franck_2021, Zhang_2023 (PK/PD of combinations), Zwart_2025 (external evaluation of a published model), Kang_2026 (fish, NCA)

### brexpiprazole
- A  PK+PD  Wong_2021 — PET D2/D3 occupancy, Phase 1 (PK table + occupancy Emax; 2 PD records)
- B  PGx  Vasiliu_2023 (review, 11 records), Korošec_2024 (case report, 6 records)
- C  PK  Tao_2023 — rat PK of an in situ gel (formulation)
- Gap: no open human popPK. The existing truth is a draft on a closed paper.

### clopidogrel
- A  PK  Grafeneder_2024 — popPK in haemodialysis patients (clopidogrel + active metabolite)
- A  PGx  Wei_2025 — Chinese cohort, 10 PGx records
- B  PGx  Ganoci_2024 (CYP2C haplotype), Ruedlinger_2017 (CYP2C19*2), Alvitigala_2020 (PK/PD/PGx assays)
- B  PK  Ma_2014 — rat PK of the acid metabolite with a CES1 interaction
- C  Zhang_2017 (review), Liu_2020 (vicagrel, not clopidogrel), Orr-Burks_2021 (antiviral in vitro)

### ibuprofen
- A  PGx  Bagher_2023 — CYP2C9*3 / CYP2C8*3 and ibuprofen-induced upper GI bleeding
- A  PD  Lyngstad_2021 — ibuprofen 400/600/800 mg dose-response on acute pain (10 PD records)
- B  PK  Millecam_2019 — piglet PK of ibuprofen and enantiomers, compartmental (Table 2 garbled in text: check the PDF)
- B  PGx  Ali_2023 (paediatric pain), Krasniqi_2016 (review)
- C  Roberts_2024 (in vitro), Bravo_2021 (PDA trial), Camara_2024 (allele frequencies)

### metformin
- A  PK  Ailabouni_2026 — paediatric popPK (12 IIV terms, route_to_review)
- A  PK/PGx  Cantor_2026 — OCT1 variants and metformin clearance (public domain; 2 PGx records)
- A  PD  Sun_2011 — PK-PD of metformin in T2DM (16 PD records)
- A  PD  Chung_2018 — non-linear PK-PD in healthy volunteers
- B  PGx  Kwon_2018 (OCT3), Saiz-Rodríguez_2023 (transporters), Dujic_2017 (MetGen), Li_2023 (GWAS)
- B  PK  Stanisławiak-Rudowicz_2024 (olaparib–metformin DDI), Patel_2019 (rooibos DDI)
- C  Wang_2022 and Becker_2013 are reviews; Mahmood_2025 is a formulation; Jin_2025 is dorzagliatin

### semaglutide (no open popPK paper; the open ones are mostly reviews and trials)
- B  PD  Fadini_2026 — estimated oral semaglutide exposure vs response (uses a published PK model, no new PK)
- B  PD  Kan_2025 — semaglutide and liver outcomes (dose-response, 9 PD records)
- C  Guo_2025 (network meta-analysis), Chen_2026, Hinds_2024
- skip  Blüher_2024 (survodutide), Choi_2025 (efpeglenatide)
- Gap: the existing truth (Carlsson_2018) is closed. To score semaglutide on an open machine, an open paper must be added to the KB first.

### tolvaptan
- A  PK/PD  Shoaf_2017 — low-dose tolvaptan, SIADH vs healthy, PK Table 2 plus Na response
- B  PK  Mino_2025 — tolvaptan and metabolites DM-4103/DM-4107 vs liver markers (single time-point concentrations)
- C  PGx  Nguyen_2023 (case, Gilbert syndrome); Marroncini_2022 (in vitro)
- skip  Castro-Suárez_2020 (nimotuzumab, not tolvaptan)

## Caveats

- The relevance scores come from the LLM screens, so each pick needs a human read of the PDF before any value is entered as truth (truth must be human-made).
- "Extracted" counts are what the current pipeline produced; curating a paper where the pipeline found nothing (van_2026, Campbell_2025, Grafeneder_2024) is the more informative test.
- The set is limited to licence class `redistribute` / `redistribute-nd`. CC BY-NC papers (non-commercial corpus) are not included; run with `allow_nc=True` to list them.

---

# With the non-commercial corpus (CC BY-NC / -ND / -SA papers, `allow_nc=True`)

Papers open in total: allopurinol 43, amoxicillin 35, brexpiprazole 17, clopidogrel 55, ibuprofen 26, metformin 81,
semaglutide 64, tolvaptan 21 (the redistributable set above plus the NC-only papers below).

## Truth papers that become open with NC (8)

allopurinol: Vora_2021, Wen_2023 | amoxicillin: Albanell-Fernández_2025, Baklouti_2026, Keij_2023 |
clopidogrel: Jung_2024 | ibuprofen: Asif_2025 | semaglutide: Carlsson_2018.
Open truth with NC: 11 of 16 papers (10 positive + Zhang_2025 negative control). Still closed: Chung_2016, Wright_2017
(allopurinol), Brown_1998 (ibuprofen), Mak_2023, Sinnappah_2020 (metformin), Van_2013 (tolvaptan).
brexpiprazole's draft truth paper Frederiksen_2023_3 (cc-by-nc-nd) is open; it needs its human check to become scored truth.

## NC-only candidates per drug (A = curate first)

### allopurinol
- A  PK/PD  Chu_2022 — PK/PD model of allopurinol, oxypurinol and uric acid pathway (13 PD records, route_to_review)
- A  PK  Chu_2024 — popPK and target attainment of allopurinol and oxypurinol (route_to_review)
- A  PK/PGx  Hishe_2023 — urate-transporter genetics and oxypurinol PK (extracted, 2 PGx records)
- B  PD  Richette_2026 (response vs fractional excretion of uric acid), Fleischmann_2018 (verinurad + allopurinol)
- B  PGx  Pham_2025, Ong_2024 (HLA-B*58:01), Rattanacheeworn_2020 (SLCO1B1/ABCG2)
- C  Chu_2022_2 (hypoxanthine/xanthine/urate model), Lo_2020, Stocker_2025, Morris_2022 (reviews, cost-effectiveness)

### amoxicillin
- A  PK  Solli_2023 — plasma concentration of oral amoxicillin and clindamycin (iiv3, route_to_review)
- B  PK  Barker_2023 — NAPPA neonatal/paediatric antimicrobial PK study

### brexpiprazole (this is where the open human popPK appears)
- A  PK/PGx  Frederiksen_2023_3 — in vivo CYP2D6 allele function by popPK (draft truth exists; extracted, 10 IIV terms)
- A  PK  Wang_2023 — popPK of brexpiprazole for the indication extension (extracted, 5 IIV terms)
- A  PD  Wang_2024 — exposure-response in adults and adolescents with schizophrenia
- A  PK  Ishigooka_2018 — multiple-dose PK and safety in Japanese patients
- B  PK/PGx  Frederiksen_2023 (CYP2D6 popPK, sister paper); Lin_2025 (prolactin dose-response, systematic review)

### clopidogrel
- A  PD  Henrich_2021 — PK/PD modelling of P2Y12 drug interactions (extracted)
- A  PGx  Lavanya_2024, Lodhi_2024, Lopez_2023 (CYP2C19 and clopidogrel response)
- B  PD  Li_2025 (P2Y12 receptor occupancy, 3 PD records)
- B  PGx  Mirabbasi_2017, Ellithi_2020 (review), Scibona_2014 (review)
- C  Teng_2015 (ticagrelor review)

### ibuprofen
- A  PK  Engbers_2020 — enantiomer-specific PK in preterm neonates with PDA
- A  PK  Morse_2022 — popPK of acetaminophen and ibuprofen

### metformin
- A  PK  Choi_2018 (fixed-dose combination popPK, iiv9), Li_2020 (Chinese popPK, iiv5), Jacobs_2026 (horse popPK, iiv2), Tiley_2026 (PBPK with placental transfer)
- B  PK  Ceacareanu_2018 (clearance model applied to a population)
- A  PGx  Tessier_2025 (review of genetics and response), Paz-Pacheco_2022 (SLC2A10 variants)
- C  PGx  Le_2024 (transporter review, 4 PGx records)

### semaglutide (NC adds the whole popPK and ER literature, from the Novo Nordisk papers)
- A  PK  Overgaard_2019 — popPK of semaglutide in T2D (no record extracted: gap test)
- A  PK  Overgaard_2021 — oral semaglutide clinical PK (no record extracted)
- A  PK/PD  Overgaard_2021_2 — semaglutide exposure vs HbA1c and weight (18 PD records)
- A  PD  Petri_2018 (exposure-response, 15 PD records), Strathe_2023 and Strathe_2026 (weight-loss models), Tham_2022 (simulation of switching)
- B  PK  Granhall_2019, Jensen_2018 (hepatic impairment), Kapitza_2015 (no interaction with oral contraceptives), Marbury_2017 (renal impairment), Xie_2024, Overgaard_2026
- C  PGx  Su_2026; Wu_2025 (dosing frequency); Guo_2023 (ecnoglutide, not semaglutide)

### tolvaptan
- A  PK  Lanke_2019 — popPK and validation in subjects (no record extracted)
- A  PK  Kato_2023 — total body fluid as a PK factor (route_to_review)
- A  PK/PD  Shoaf_2014 (PK/PD in patients with varying renal function), Shoaf_2025 (adolescents with ADPKD)
- C  PK  Moola_2015 — rabbit LC-MS/MS method, small PK part

## Closed-only gaps
- allopurinol: Chung_2016 and Wright_2017 stay closed.
- metformin: three closed truth papers; with NC, 4 popPK papers (Choi_2018, Li_2020, Jacobs_2026, Tiley_2026) can replace them as open truth.
- tolvaptan: Van_2013 stays closed; Lanke_2019, Kato_2023 and Shoaf_2014 can replace it.
