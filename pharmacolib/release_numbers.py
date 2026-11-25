"""release_numbers.py — the ONE definition of the headline numbers.

The docs cover, the docs About page, the docs Data page and the Zenodo research dataset all quote
counts of drugs, records and papers. They share these definitions (STATUS.md has the status terms):

* **Record** — what a record page shows: popPK one per model, PD one per response
  (`{paper}::{response}`), PGx one per paper and gene (a gene's quantitative effects are one record).
* **Counted record** — a record whose FINAL status is a term of the public vocabulary other than
  *Rejected*: Curated, Reproduces paper, Reproduces with caveats, Simulated, Not simulated,
  Needs review. The final status is the reviewer's verdict when there is one, else validate's.
  A status outside the vocabulary (PGx evidence-only, a record never given a status) is **other**:
  neither counted nor rejected.
* **Scope** — `drugs` (WHO ATC and non-ATC drugs) and `toxins`. The research dataset holds the
  `drugs` scope only; the docs show both, with the total beside the split.
* **Drugs with records** — drugs (of a scope) with at least one counted record.
* **Paper** — a DOI (lower case), else `{drug}/{stem}`; a paper with at least one counted record
  counts once per scope, whatever number of drugs cites it.

The docs compute these from the per-drug index entries (`tally`, `papers`), the research dataset
from its tables (`summarize`); `test/test_release_numbers.py` holds both to the same answer.
"""
from __future__ import annotations

from pharmacolib import status_vocab

DOMAINS = ("pk", "pd", "pgx")
SCOPES = ("drugs", "toxins")


def bucket(status) -> str:
    """'counted' | 'rejected' | 'other' for one record's final status."""
    t = status_vocab.term(str(status or ""))
    if t is None:
        return "other"
    return "rejected" if t == "rejected" else "counted"


def paper_key(doi, drug: str, stem: str) -> str:
    d = str(doi or "").strip().lower()
    return d if d else f"{drug}/{stem}"


def worst(statuses) -> str:
    """The least favourable of several statuses of one merged record (a PGx gene's effects):
    the last in the vocabulary's order; a status outside it is worse than all."""
    order = list(status_vocab.ORDER)
    def rank(s):
        t = status_vocab.term(str(s or ""))
        return order.index(t) if t in order else len(order)
    return max(statuses, key=rank) if statuses else ""


def summarize(rows) -> dict:
    """The numbers of ONE scope from record rows.

    rows: dicts {domain, unit, status, drug, paper} — `unit` is the record's identity within its
    domain (a PGx gene's effects share one unit; their `worst` status counts), `paper` the paper
    key, `drug` the drug slug. Returns {"drugs": n, "papers": n,
    "pk"|"pd"|"pgx": {"counted": n, "rejected": n, "other": n}}.
    """
    units: dict[tuple, dict] = {}
    for r in rows:
        k = (r["domain"], r["unit"])
        u = units.setdefault(k, {"statuses": [], "drug": r["drug"], "paper": r["paper"]})
        u["statuses"].append(r["status"])
    out = {d: {"counted": 0, "rejected": 0, "other": 0} for d in DOMAINS}
    drugs, papers = set(), set()
    for (dom, _), u in units.items():
        b = bucket(worst(u["statuses"]))
        out[dom][b] += 1
        if b == "counted":
            drugs.add(u["drug"])
            papers.add(u["paper"])
    out["drugs"], out["papers"] = len(drugs), len(papers)
    return out


def fmt(n) -> str:
    return f"{int(n):,}"


# ── the rows every view shows, in one order ─────────────────────────────────────────────────
# The docs cover, the About page, the Data page and the Zenodo README show these rows and no
# others as the headline numbers. `flat_live` / `flat_release` bring the website's numbers
# (docs.build_set.live_numbers) and a release's (`RELEASE.json` "numbers") to the same keys.
ROWS = (
    ("drugs", "Drugs with a counted record"),
    ("pk", "popPK records"),
    ("pd", "PD records"),
    ("pgx", "PGx records"),
    ("papers", "Papers behind them (distinct DOI)"),
    ("parameters", "Parameter values of these records"),
    ("pk_rejected", "popPK records rejected"),
    ("pd_rejected", "PD records rejected"),
    ("pgx_rejected", "PGx records rejected"),
    ("models", "Generated models (Modelica)"),
    ("drugs_with_models", "Drugs with a generated model"),
)


def flat_live(scope: dict) -> dict:
    """One scope of docs.build_set.live_numbers as {row key: n | None}."""
    out = {"drugs": scope["drugs"], "papers": scope["papers"], "parameters": scope["parameters"],
           "models": scope["models"], "drugs_with_models": scope["drugs_with_models"]}
    for d in DOMAINS:
        out[d] = scope[d]["counted"]
        out[d + "_rejected"] = scope[d]["rejected"]
    return out


def flat_release(numbers: dict) -> dict:
    """RELEASE.json's "numbers" (the drugs scope) as {row key: n}."""
    out = {"drugs": numbers["drugs"], "papers": numbers["papers"],
           "parameters": numbers["parameters"]["counted"],
           "models": numbers["models"]["generated_modelica"],
           "drugs_with_models": numbers["models"]["drugs_with_models"]}
    for d in DOMAINS:
        out[d] = numbers[d]["counted"]
        out[d + "_rejected"] = numbers[d]["rejected"]
    return out


def delta(live, release) -> str:
    """'(+5)', '(-3)' or '(=)': the live number against the release's."""
    if live is None or release is None:
        return ""
    d = int(live) - int(release)
    return "(=)" if d == 0 else f"({d:+d})"
