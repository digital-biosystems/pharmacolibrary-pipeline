# Record status vocabulary

Every record the site, the Query database (`record.status_label`) and the paper describe carries one of seven statuses. They are defined once, in `pharmacolib/status_vocab.py`; this page is that table in prose. The pipeline keeps its own, finer statuses internally (the right-hand column); a reader never sees those identifiers.

| Status | Meaning | Internal statuses |
|---|---|---|
| **Curated (human-checked)** | Authored or checked by a person against the paper. | `curated` |
| **Reproduces paper** | The model built from the extracted parameters reproduces the paper's reported reference values; not human-verified. | `curated_candidate` |
| **Reproduces with caveats** | Reproduces the paper's reference values, but an advisory check is open (for example, covariate scenarios not evaluated). | `accepted_with_caveats` |
| **Simulated** | The model is built and runs, and no check contradicts it, but no value the paper reported was compared with its simulation (none reported, or none extracted). Not a verdict. | `simulated` |
| **Not simulated** | Extracted and checked against closed-form rules, but no simulation has compared it with the paper yet. Not a verdict. | `engineer_replication`, `extracted`, `not_modelled`, `not_simulated` |
| **Needs review** | Incomplete, inconsistent or implausible extraction, or a failed replication; the values are unverified. | `model_quarantined`, `needs_review`, `route_to_review` |
| **Rejected** | Not accepted; the values are shown for inspection only. | `rejected` |

**Stale** is not a status but a flag beside one: the reviewer's verdict predates the latest extraction, so the status shown is the one from the current scholar checks.

Notes:

- *Not simulated* is pipeline state, not a judgement: the evidence to judge the record (a simulation compared with the paper) does not exist yet. It covers records that passed the scholar's closed-form checks (`extracted`) and records the reviewer could not build or run.
- *Simulated* is the reviewers' verdict for a popPK model, PD sweep or biomarker-turnover record that passes every check without a passed comparison with a value from the paper (since 2026-11-16; before, these were `curated_candidate` / `accepted_with_caveats`, read *Reproduces paper*). `pk.review_restamp` applied it to stored reviews. It is also given to a PGx record (internal `simulated`, set by the docs build) when its validate status is `extracted` and the reviewer ran its phenotypes on the paper's model and every one moved the curves (`T2_pgx_*` checks). The paper gives no per-phenotype values, so nothing was compared. A paper that does report them could later earn *Simulated, verified*; that term is not defined yet.
- *Needs review* includes `model_quarantined`: a model was built, but a core parameter fell to its library default, so it is not shipped.
- *Curated (human-checked)* is the only status a person assigns. *Reproduces paper* is the reviewer's best automatic verdict (`curated_candidate`); promoting it to *Curated* stays a human decision.
- An internal status not in this table is shown as it is, never guessed into a term. Adding one means adding it to `STATUS_TERM`.
- Counts. The sidebar's `(popPK/PD/PGx)` and the drug page's extraction summary count records that passed their checks: *Curated*, *Reproduces paper*, *Reproduces with caveats*, *Simulated*, and *Not simulated* records whose checks passed (`extracted`). They are record counts, not trust counts.
