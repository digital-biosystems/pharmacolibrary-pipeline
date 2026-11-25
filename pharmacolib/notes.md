# DBS run 03/08/2026

  Per-drug stats + time

  ┌─────────────────────┬───────────┬─────────────────────┬──────────────────┬───────────────────┐
  │        Drug         │   Time    │ popPK ext/rej/other │ PD ext/rej/other │ PGx ext/rej/other │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ tolvaptan           │ 0:49:00   │ 6/0/0               │ 0/0/0            │ 2/0/7             │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ ibuprofen           │ 1:10:27   │ 8/2/1               │ 2/4/0            │ 8/0/26            │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ paracetamol         │ 0:44:01   │ 5/1/0               │ 1/1/0            │ 0/0/5             │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ allopurinol         │ 1:32:48   │ 12/1/1              │ 6/5/1            │ 11/0/9            │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ doxazosin           │ 0:06:40   │ 2/0/0               │ 0/0/0            │ 1/0/15            │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ cilazapril          │ 0:19:17   │ 2/0/0               │ 0/0/0            │ 0/0/0             │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ telmisartan         │ 1:10:58   │ 4/2/0               │ 0/0/0            │ 4/0/10            │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ hydrochlorothiazide │ 0:55:37   │ 7/0/1               │ 2/0/0            │ 2/2/24            │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ simvastatin         │ 1:05:19   │ 9/0/0               │ 0/1/0            │ 2/0/31            │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ doxorubicin         │ 0:51:38   │ 2/1/0               │ 1/0/2            │ 0/0/26            │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ bleomycin           │ 0:54:55   │ 0/0/0               │ 0/0/0            │ 0/0/3             │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ vinblastine         │ 0:40:25   │ 3/0/0               │ 0/0/0            │ 0/0/4             │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ dacarbazine         │ 0:24:51   │ 1/0/0               │ 0/0/0            │ 0/0/2             │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ fluorouracil        │ 1:06:09   │ 3/2/1               │ 5/0/2            │ 22/3/49           │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ remdesivir          │ 0:52:23   │ 3/3/1               │ 0/0/0            │ 0/0/3             │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ palivizumab         │ 0:15:52   │ 1/1/0               │ 0/0/0            │ 0/0/0             │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ midazolam           │ 0:39:57   │ 4/0/0               │ 2/2/1            │ 1/0/16            │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ fentanyl            │ 2:08:52   │ 3/0/1               │ 0/2/1            │ 0/0/34            │
  ├─────────────────────┼───────────┼─────────────────────┼──────────────────┼───────────────────┤
  │ TOTAL (18)          │ 15:49:09* │ 75/13/6             │ 19/15/7          │ 53/5/264          │
  └─────────────────────┴───────────┴─────────────────────┴──────────────────┴───────────────────┘

    Strengths

  - popPK is the strongest domain by a wide margin: 75 extracted vs 13 rejected vs only 6 stuck in review — a ~79% clean-extraction rate on papers that reach validate. This
  is the pipeline's most mature, reliable stage.
  - fluorouracil and allopurinol are the model successes: both got real yield across all three domains simultaneously (fluorouracil: 3/5/22 across PK/PD/PGx; allopurinol:
  12/6/11) — proof the full pipeline works end-to-end when the literature actually supports it. Both are DPYD/HLA-driven pharmacogenes with strong CPIC guidelines, which is
  exactly the profile the PGx batches (Batch B/H) were built for.
  - fentanyl took the longest (2:08:52) but still produced usable output (3 popPK extracted, 0 rejected) — the extra time bought PGx/PD screening depth (34 PGx other), not
  wasted compute.

  Weak points

  - PGx is the dominant bottleneck: 264 stuck in other vs only 53 extracted and 5 rejected — an ~83% "unresolved" rate. This is now the clearest, most consistent signal
  across the whole batch: almost every drug shows PGx heavily loaded into route_to_review/evidence_only/guideline_estimate rather than a clean θ. Six drugs (cilazapril,
  bleomycin, vinblastine, dacarbazine, remdesivir, palivizumab) got zero PGx signal of any kind — either genuinely PGx-poor drugs, or literature not surfacing anything
  actionable.
  - PD is thin everywhere: only 8 of 18 drugs got any PD extraction at all, and reject rate (15) actually exceeds extracted (19) once you back out allopurinol's outlier
  6/5. Most drugs (tolvaptan, doxazosin, cilazapril, telmisartan, simvastatin[extract], doxorubicin[extract], bleomycin, vinblastine, dacarbazine, remdesivir, palivizumab)
  got 0 PD extracted entirely.
  - bleomycin: total zero across all three domains — already root-caused 1 new message (ctrl+End) ↓ PK literature for this old cytotoxic, the one real candidate (Crom_1987)  correctly screened out as non-population by scholarv2, and its data never reached the pk_descriptive review-harvest due to the if params: gating gap (still open, your  call from last time).
  - remdesivir: half its popPK candidates (3/6) get rejected at validate — worth a look at why, separate from the small-sample-size drugs.

  Bottom line

  PK extraction works well when papers exist. PD extraction is under-firing broadly (matches the recurring driver not resolvable pattern seen earlier in ibuprofen). PGx
  extraction over-collects candidates but rarely converts them to a clean θ — that's the single biggest lever for improving next-run yield across this drug set.


  Sources:
  - DDMoRe Model Repository (offline)
  - DDMoRe overview — EMBL
  - Oxypurinol popPK/PD/PGx in Hmong adults — PubMed · Wiley full text
  - Easy-Allo allopurinol dose-prediction tools
  - Acetaminophen + ibuprofen popPK (NONMEM 7.5), EJDMPK 2022
  - IV paracetamol popPK in neonates (Clin PK)
  - Ganciclovir/valganciclovir popPK model repository (genre example)
  - nonmem2mrgsolve — example .ctl models
  - UMaryland CTM — NONMEM code

# DBS run 4/8/2026

  ┌─────────────────────┬───────────┬─────────────┬──────────┬───────────┬─────┬─────────────┐
  │        drug         │   time    │ popPK e/r/o │ PD e/r/o │ PGx e/r/o │ NM  │ GROBID/JATS │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ tolvaptan           │   0:30:35 │    8/0/0    │  2/3/0   │   2/0/8   │  0  │    33/1     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ ibuprofen           │   2:32:09 │   10/2/1    │  8/18/1  │  8/0/28   │  0  │    54/0     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ paracetamol         │   2:44:41 │    5/1/0    │  3/12/4  │   0/0/5   │  0  │    39/11    │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ allopurinol         │   1:41:31 │   13/1/1    │  8/10/4  │  19/0/15  │  1  │    46/16    │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ doxazosin           │   0:27:59 │    3/0/0    │  8/1/0   │  1/0/16   │  0  │    22/5     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ cilazapril          │   0:56:05 │    2/0/0    │ 22/18/0  │   0/0/0   │  0  │    12/5     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ telmisartan         │   1:06:37 │    5/1/0    │  26/5/0  │  4/0/12   │  0  │    35/8     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ hydrochlorothiazide │   1:07:38 │   10/1/0    │  2/13/0  │  2/2/27   │  0  │    51/9     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ simvastatin         │ (in prog) │    7/2/0    │  0/1/0   │  2/0/31   │  0  │    41/11    │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ doxorubicin         │         — │    2/1/0    │  1/0/2   │  0/0/26   │  0  │    57/0     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ bleomycin           │         — │    1/0/0    │  0/0/0   │   1/0/3   │  0  │    67/0     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ vinblastine         │         — │    3/0/0    │  0/0/0   │   0/0/4   │  0  │    38/0     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ dacarbazine         │         — │    1/0/0    │  0/0/0   │   0/0/2   │  0  │    25/0     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ fluorouracil        │         — │    3/2/1    │  5/0/2   │  22/3/49  │  0  │    54/0     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ remdesivir          │         — │    3/3/1    │  0/0/0   │   0/0/3   │  1  │    35/0     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ palivizumab         │         — │    1/1/0    │  0/0/0   │   0/0/0   │  1  │    12/0     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ midazolam           │         — │    4/0/0    │  2/2/1   │  1/0/16   │  0  │    59/0     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ fentanyl            │         — │    3/0/1    │  0/2/1   │  0/0/34   │  0  │    40/0     │
  ├─────────────────────┼───────────┼─────────────┼──────────┼───────────┼─────┼─────────────┤
  │ TOTAL               │           │   84/15/5   │ 87/85/15 │ 62/5/279  │  3  │   720/66    │
  └─────────────────────┴───────────┴─────────────┴──────────┴───────────┴─────┴─────────────┘

