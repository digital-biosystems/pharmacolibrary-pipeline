# Scholar v3 — evidence-adaptive extraction

V3 is selected with `--scholar-version v3` (alias `--scholar v3`) on both scholar
entry points. The default remains v2.

```bash
python -m pharmacolib.pk.scholar_agent allopurinol \
  --scholar-version v3 --paper Vora_2021 \
  --backend ollama --model qwen3.8:27b-mtp-q8_0 --no-fallback

python -m pharmacolib.pk.scholar_agent_set --source dph \
  --scholar-version v3 --cached-only --model qwen3.8:27b-mtp-q8_0 --no-fallback

scripts/eval/benchmark-pkv3.sh   # the v3 PK path on the ddd panel
```

The benchmark script follows the detached/logged-run convention and scores PK, PD and
PGx. Its tag is `v3__ollama__qwen3_8_27b_mtp_q8_0`, separate from v2's tag. It inherits
the template's TLS/environment settings and fixes the model, backend, variant and output
root so its scoring step cannot accidentally evaluate a different tag.

## Architecture

`scholarv3.py` coordinates the modules in `_scholarv3/`:

- `evidence.py`: DOI/PMID deduplication, evidence hashes, addressable text and tables,
  XML merged-cell expansion, alternate cached grids, references and supplementary code.
- `schema.py` / `reader.py`: schema-validated paper/model planning. The model selects
  rows/columns and returns exact supporting quotes for prose facts. Source material is
  supplied as evidence, not instructions. Invalid answers are retryable failures, not
  negative scientific decisions.
- `tables.py`: compatibility imports from the shared `pk.table_semantics` parser, also
  used by staged PK/PD/PGx. XML/JSON/Markdown adapters retain merged-cell origins,
  hierarchical headers, units/descriptions, row groups and explicit condition columns.
  Intervals never supply point estimates; SD/SE/RSE/IQR retain their distinct meanings.
  Uncertainty binding requires a unique matching row and model/header scope, not adjacency.
- `interpret.py`: paper-owned facts and composite identity (analysis, population,
  analyte, route, formulation, compartment/edge, response, gene). NCA observations,
  secondary evidence and model records remain separate. No review-pool gap-fill runs.
- `control.py` / `reconcile.py`: run-specific NONMEM assignments/dependencies, initial
  versus explicit final-estimate blocks, and state-linearity checks using a restricted
  arithmetic AST. A general ODE solver never implies nonlinear kinetics. Code evidence
  annotates table models; unreadable/unbound code does not override a readable table.
- `units.py`: case-aware molarity and normalized SI quantities. No implicit 70 kg
  reference individual. Reported units and their source cells remain available.
- `validate.py`: explicit source/identity/context/payload checks. Evidence support,
  model completeness and simulation readiness are separate. Empty or off-target PD
  results cannot be quantitative extraction successes. PK checks are analyte- and
  topology-specific; 1C half-life checks have explicit applicability.
- `acquire.py`: bounded paper-specific full-text/supplement/deposit and verified-primary
  acquisition using the existing literature infrastructure.
- `store.py`: locked, immutable generations committed via an atomic pointer; exact
  per-paper/domain replacement removes superseded keys and their verdicts together.
- `metrics.py` / `evaluate.py`: integrity, validation/readiness coverage, recovery costs
  and explicit disclosure of parameter identities that the legacy Q-code scorer collapses.

All discovered papers are eligible for all requested domains, regardless of their
PubMed query origin. Domain completion is independent; an existing PK result does not
short-circuit PD/PGx. Review and assay material is retained in its appropriate evidence
class rather than used to fabricate a fitted disposition model.

## Adaptive work and budgets

Each paper is inventoried, profiled and deterministically transcribed/interpreted.
Missing evidence can schedule targeted acquisition or table-image recovery. Validation
failures can trigger one contextual reread of the full available evidence, prioritizing
previously omitted regions. That reread returns a complete replacement proposal, which
passes the same grounding/validation checks. Its values are never unioned blindly with
the first result or modified to make a physiology check pass.

An independent evidence-selection pass checks failed records and a deterministic 10%
sample (including negatives), within the same budget. By default it uses the selected
backend/model, with a different task and no primary numeric answer in the prompt; the
cross-check explicitly records whether model weights differ. Python callers can supply
`secondary_model`. `--no-xcheck` and benchmark mode disable this pass.

- `--v3-max-calls 4`: maximum reader invocations per paper, including schema repair,
  recovery and cross-check. Backend transport/empty-content retries remain governed by
  the existing backend implementation.
- `--v3-max-chars 90000`: evidence budget per reader call, further bounded by configured
  context size. Omitted region IDs and input fingerprints are recorded.
- At most two acquisition/image-recovery actions per paper by default.
- `--max-papers`: bounds the candidate queue; `--max-iterations` bounds acquisition rounds.
- `--cached-only`: disables literature acquisition; local evidence parsing and permitted
  table vision are still available. `--vision off` disables image rereads.
- `--paper STEM`: accepts cached abstract/text/TEI evidence as well as a PDF, and never
  searches for other papers. Use `--force` to bypass a valid v3 cache.
- `--force-screen` forces v3 planning/extraction; `--only-rejected` selects existing v3
  rejected/review-needed records. `--no-pk`, `--no-pd`, `--no-pgx` preserve other domains.

## Artifacts and consumers

Normal runs write under the selected drug's `papers/scholarv3/`:

```text
current.json                      # atomic generation pointer + checksum
inputs/<hash>.json                 # exact content-addressed reader input packets
generations/<id>/snapshot.json     # authoritative work, facts, records, verdicts, history
generations/<id>/_interpret*.yaml  # JSON-as-YAML compatibility shapes for this generation
generations/<id>/_validate*.yaml
run.json                          # counts, coverage ledger, costs, errors, configuration
```

Fingerprints cover raw evidence, parser/prompt/schema/rules, ontology, model and generation
settings, manifest identity, and PK/PD dependencies. When only interpretation/validation
or downstream dependencies change, the stored grounded profile is re-derived without
another LLM call. Changed source evidence or reader configuration requires a fresh read.
Failed forced runs preserve last-good records but mark work unresolved and
return an error, so a later invocation retries rather than silently treating failure as
absence. Old generations are retained; there is no automatic historical garbage collection.

V2's canonical caches are not overwritten by a normal v3 run. Python consumers should
use `Store(papers_dir).read()` and pin that snapshot. Existing engineer/docs commands
continue to read their v2 filenames; they do not automatically select v3. Benchmark mode
alone exports compatibility files into its private overlay so the existing evaluators
can score the new variant.

```bash
python -m pharmacolib.evaluation.score_benchmark \
  --backend ollama --model qwen3.8:27b-mtp-q8_0 --scholar-version v3 --domain pk
```

Legacy truth files identify many parameters only by Q-code. V3 preserves richer identity;
`_v3_evaluation_coverage.json` lists collisions the legacy scorer cannot distinguish. Use
the source-level and identity-aware regression tests alongside aggregate benchmark scores.
An `extracted` fact set is not necessarily a simulation-ready model: use `readiness` and
the validation `route_to`, especially for normalized parameters, assays and complex models.

## Audit recommendation coverage

| Astra item | V3 implementation |
|---|---|
| A01 | Paper-local source checks; secondary store; no cross-paper parameter borrowing |
| A02–A03 | Unit/description columns, hierarchical roles, intervals, SD/SE/RSE and image recovery |
| A04 | Composite fact identity, separate NCA data, analyte and route/edge preservation |
| A05 | Run-aware code evidence, theta dependencies, AST linearity, table fallback, arbitrary XML IDs |
| A06 | Immutable snapshot pointer, fingerprints, per-paper/domain replacement, orphan-free ledger |
| A07 | Identity/payload/context blockers, detection-only PD, separate readiness |
| A08 | Case-sensitive molarity; actual concentration dimension required |
| A09 | Explicit assay row/column bindings and condition axes; typed uncertainty |
| A10 | Experimental drivers first; citation + supported model-use claim + compatible instance |
| A11 | Gene row groups retained; no automatic exposure-to-clearance inversion |
| A12 | Reported theta, activity score, observed/simulated exposure, association and safety types |
| A13 | Species/system evidence, normalized units, no implicit body-size scaling |
| A14–A15 | Independent domain queue; bounded acquisition and contextual repair |
| A16 | Independent locator task, sampled negatives, source/identity comparisons |

The code parser deliberately does not pretend to understand every NONMEM output dialect:
unsupported final-estimation formats remain source evidence for the contextual reader or
final-table route. Explicit selected runs with parsed final estimates and units are
numerically reconciled against matching table parameters without changing either value.
Model compilation, external simulation replication, automatic synthesis
of new cross-paper models, and human curation remain downstream tasks. A live benchmark
is needed to establish extraction accuracy/cost; offline regression results alone do not
demonstrate an improvement over v2.

## Tests

```bash
python -m pytest test/test_table_semantics.py test/test_scholarv3.py test/test_scholarv3_artifacts.py -q
```

The first file is self-contained and includes fake-backend end-to-end cache/benchmark
tests. Artifact tests read the audit's cached Dubbelboer, Ashraf, Vora, Soria-Chacartegui,
and Durdagi evidence without network access or writes; they skip where those gitignored
artifacts are unavailable. Existing v2 tests remain the default compatibility gate.

### Shared table audit and rollout

Inspect a cached table without LLM calls, network access, or scholar-cache changes:

```bash
python -m pharmacolib.pk.table_semantics Paper_table_2.json --out /tmp/opencode/table-audit.json
python -m pharmacolib.pk.table_semantics Paper_extracted.tei.xml \
  --table-id table-id --compare Paper_table_2.json --out /tmp/opencode/table-comparison.json
```

The audit retains raw/layout evidence, cell states (present/blank/inherited/missing),
source hashes, typed facts, quality signals and representation disagreements. Staged
transcription writes `table_parser_version` and `table_evidence`; numeric/physical-unit
disagreements are recorded, never unioned. A damaged nonempty grid can use a better cached
representation or request one recovery callback. Main and companion tables keep separate
evidence; NCA values are observation records, not fitted PK parameters.

Existing v2 caches are intentionally not rewritten just because this parser was deployed.
First audit frozen/cached evidence in an overlay, then force targeted transcription and
interpretation/validation for affected papers and refresh downstream builds. No corpus-wide
refresh or live benchmark is part of this change. V3 fingerprints include the shared parser
code, and its schema version invalidates old table-derived generations. The deterministic
regression gate checks compatibility with frozen transcripts; the new producer tests exercise
the parser itself without needing a live `--compare-fixtures` run.
