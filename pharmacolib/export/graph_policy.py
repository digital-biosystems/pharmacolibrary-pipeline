"""
export/graph_policy.py — which text of a drug's subgraph a public export may carry
(licence classes, tiers 2 and 3).

apply_text_policy(g, policy) takes the rows graph_sync.collect() built for one drug and
returns a filtered copy, which graph_sync.statements() writes as usual. Filtering the rows
before the write is the point: text a tier must not carry is never written to its database,
so no freed page or transaction log of the export can hold it.

Each paper gets a class from literature.license.text_class (redistribute, redistribute-nd,
cite, closed). A policy says, per class, what of the paper survives:

    drop       the paper is left out: its node, text, records (with their parameters, checks,
               models and simulations), screening decisions and reference list
    fulltext   every chunk, table and figure, as in the full graph
    abstract   its abstract chunks
    cited      the chunks a parameter's SUPPORTED_BY edge points at, the caption of a table a
               parameter cites, and the quote on those edges; tables keep their identity and
               caption but not their text
    (none)     facts only: the paper node with its citation, its records and parameters,
               the cited cell's value and column header; no passage, table text, caption,
               abstract or quote, and none of the sentences records and screening decisions
               copy from the paper (TEXT_RECORD_PROPS, SCREENED_TEXT_PROPS). An extracted label
               stays only while it is short enough to be a label (LABEL_MAX_WORDS)
    drop_empty the paper is left out when nothing of it would ship: no value and no chart reading
    snapshot   one Chunk {kind: 'snapshot'} per record: a sentence filled in from the record's
               extracted fields with a locator and the DOI (record_snapshot). No text of the paper

Text the pipeline wrote is not the paper's and ships for every kept paper, closed ones
included: chart digitisation's reading of a figure (Chunk {kind: 'chart'}, Figure title, axes,
notes) and the snapshots. It carries the collection licence in `license`, the paper's in
`paper_license`, and cites its paper through IN_PAPER / OF_FIGURE. A figure's title and notes can
repeat its caption, so a paper without a redistribution licence ships them only as a short rewrite
from export.figure_wording, or not at all; its chart chunk is rebuilt from the result and stamped
`wording`, and takes no vector from the live graph.

Every Chunk, Figure, Table and Record of a paper carries `cite` ({author}_{year}) and its `doi`,
else its `pmid`.

closed_text_overlaps() is the build's last guard: it looks for runs of the paper's own words in
whatever else would ship from a closed paper, chart readings included.

Every kept Paper gets `citation` (authors, year, title, journal, DOI or PMID). A SUPPORTED_BY
edge whose chunk or table is not carried points at the paper instead, with text_withheld =
true, so each value still names where it came from. Figure.image, a path to a PNG the export
does not ship, is always dropped. DrugBank passages and the about-sentences written from
DrugBank fields ship with `attribution` (release, licence, the drug's DrugBank URL); ClinPGx
passages are untouched (see the export plan).
"""
from __future__ import annotations

import copy
import hashlib
import json
import re
from dataclasses import dataclass, field

from pharmacolib.literature.license import text_class

REDIST = frozenset({"redistribute", "redistribute-nd"})
OPEN_ACCESS = REDIST | {"cite"}
# the licence of text the pipeline itself wrote, in a public export (LICENSE of the package)
PIPELINE_LICENSE = "CC BY-NC-SA 4.0"
DRUGBANK_ATTRIBUTION = ("DrugBank{release} (https://go.drugbank.com), used under the DrugBank "
                        "licence (https://go.drugbank.com/releases/latest), which does not allow "
                        "redistribution; cite: Knox C et al. "
                        "DrugBank 6.0. Nucleic Acids Res. 2024;52(D1):D1265-D1275, "
                        "doi:10.1093/nar/gkad976")


@dataclass(frozen=True)
class Policy:
    name: str
    drop: frozenset = field(default_factory=frozenset)
    fulltext: frozenset = field(default_factory=frozenset)
    abstract: frozenset = field(default_factory=frozenset)
    cited: frozenset = field(default_factory=frozenset)
    drop_empty: frozenset = field(default_factory=frozenset)
    snapshot: frozenset = field(default_factory=frozenset)
    # chunk kinds the pipeline wrote itself: shipped for every kept paper
    pipeline_kinds: frozenset = frozenset({"chart", "snapshot"})


POLICIES = {
    # tier 2: open-access text only where a parameter cites it (plus abstracts of CC papers);
    # chart readings for all; a closed paper is its values, their snapshots and its citation,
    # and is left out when it has neither a value nor a chart reading
    "demo": Policy("demo", abstract=REDIST, cited=OPEN_ACCESS,
                   drop_empty=frozenset({"closed"}), snapshot=frozenset({"closed"})),
    # tier 3: every paper as facts, full text where the licence allows redistribution
    "open": Policy("open", fulltext=REDIST, abstract=REDIST, cited=REDIST),
}

TABLE_TEXT_PROPS = ("text", "note")
# sentences copied from the paper onto a record or a screening decision: they follow the rule
# for quotes, not the rule for facts. Interpretation flags quote table footnotes and "the text
# states: …" while explaining a decision; a cross-check's disagreements name each parameter by
# the label it was extracted under (n_disagreements stays).
TEXT_RECORD_PROPS = ("dosing_evidence", "model_statement", "interpretation_flags", "disagreements")
SCREENED_TEXT_PROPS = ("reason", "final_table_hint")
SNAPSHOT_MAX_PARAMETERS = 12
SNAPSHOT_SECTIONS = {"results": "the results", "methods": "the methods", "discussion": "the discussion",
                     "abstract": "the abstract", "introduction": "the introduction",
                     "conclusion": "the conclusion", "table": "a table", "caption": "a caption"}
OVERLAP_WORDS = 12
# extracted labels are in the paper's words. A short one names a thing; a longer one can be the
# paper's sentence, and no run of OVERLAP_WORDS fits under this cap whatever text the graph lacks.
LABEL_MAX_WORDS = OVERLAP_WORDS - 1
# they identify a record, so a long one is cut; the others have a normalised field beside them,
# or would read wrong when cut (half a value expression), so a long one is left out
SHORTENED_PROPS = ("biomarker", "population", "population_label", "condition", "species")
# residual_error is a list of "target=value"; a target read wrongly can be a whole sentence
RECORD_LABEL_PROPS = ("n_subjects", "residual_error")
PARAMETER_LABEL_PROPS = ("name", "symbol", "label_verbatim", "value_expression")
# a cell is one value and a header one label; a merged table header can run to a slab of the table
EVIDENCE_LABEL_PROPS = ("cell_text", "column_header")
# what chart digitisation can copy from a caption, and its readings of the axes (cut when long)
FIGURE_WORDING_PROPS = ("title", "notes")
FIGURE_AXIS_PROPS = ("x_axis", "y_axis")
CHART_TEXT_MIN = 40   # as rag.chunk: a shorter chart reading says nothing
LLM_ORIGIN = "short rewrite, by a language model, of chart digitisation of the paper's figure"


def citation(props: dict) -> str:
    """One-line reference: first three authors, year, title, journal, DOI (else PMID)."""
    a = props.get("authors")
    names = [str(x).strip() for x in a if x] if isinstance(a, list) else \
        [n.strip() for n in str(a or "").split(";") if n.strip() and n.strip() != "et al."]
    who = "; ".join(names[:3]) + ("; et al." if len(names) > 3 else "")
    parts = [p for p in (who, f"({props['year']})" if props.get("year") else "",
                         str(props.get("title") or "").rstrip(".") + "." if props.get("title") else "",
                         f"{props['journal']}." if props.get("journal") else "") if p]
    if props.get("doi"):
        parts.append(f"https://doi.org/{props['doi']}")
    elif props.get("pmid"):
        parts.append(f"PMID {props['pmid']}")
    return " ".join(parts) or str(props.get("key"))


def _short_cite(props: dict) -> str:
    a = props.get("authors")
    names = [str(x).strip() for x in a if x] if isinstance(a, list) else \
        [n.strip() for n in str(a or "").split(";") if n.strip() and n.strip() != "et al."]
    who = names[0].split()[0] + (" et al." if len(names) > 1 else "") if names else str(props.get("key"))
    return f"{who} {props['year']}" if props.get("year") else who


def _paper_link(props: dict) -> str | None:
    if props.get("doi"):
        return f"https://doi.org/{props['doi']}"
    return f"https://pubmed.ncbi.nlm.nih.gov/{props['pmid']}/" if props.get("pmid") else None


def _table_label(table: dict | None) -> str:
    """'Table 2' from a table's label, else the start of its caption. The number only: the
    caption stays out."""
    props = (table or {}).get("props") or {}
    for text in (props.get("label"), props.get("caption")):
        m = re.match(r"\s*(?:supplementary\s+)?table\s+([a-z]?\d+[a-z]?)\b", str(text or ""), re.I)
        if m:
            return f"Table {m[1]}"
    return "a table"


def _locators(edges: list[dict], tables: dict) -> list[str]:
    """Where in the paper the values were found, by table or section, without its words."""
    out: list[str] = []
    for e in edges:
        if e["target"] == "Table":
            loc = _table_label(tables.get(e["b"]))
        else:
            where = str(e["props"].get("section_type") or e["props"].get("section") or "")
            loc = SNAPSHOT_SECTIONS.get(where.removesuffix("_prose"))
        if loc and loc not in out:
            out.append(loc)
    return out


def _too_long(value) -> bool:
    return isinstance(value, str) and len(_words(value)) > LABEL_MAX_WORDS


def _shorten(value: str) -> str:
    """The first LABEL_MAX_WORDS words, marked as cut."""
    ends = [m.end() for m in _WORD.finditer(value.lower())]
    return value[:ends[LABEL_MAX_WORDS - 1]].rstrip() + "…"


def _label_props(props: dict, drop: tuple, shorten: tuple = SHORTENED_PROPS) -> int:
    """Apply LABEL_MAX_WORDS to one row's labels, in place; how many it changed."""
    changed = 0
    for k in drop:
        value = props.get(k)
        if isinstance(value, list):
            kept = [x for x in value if not _too_long(x)]
            changed += len(value) - len(kept)
            props[k] = kept
        elif _too_long(value):
            del props[k]
            changed += 1
    for k in shorten:
        if _too_long(props.get(k)):
            props[k] = _shorten(props[k])
            changed += 1
    return changed


def wording_sha(title, notes) -> str:
    """The key of a figure's rewrite: a hash of the original fields, so the rewrite file holds no
    original text and a changed reading gets a new rewrite."""
    text = json.dumps([title or None, notes or None], ensure_ascii=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def figure_source(props: dict) -> dict:
    return {k: str(props[k]) for k in FIGURE_WORDING_PROPS if props.get(k)}


def _brief_figure(props: dict, wording: dict) -> tuple[int, int, int]:
    """A figure of a paper without a redistribution licence, in place: its title and notes become
    their rewrite or go, and long axis readings are cut. (rewritten, withheld, labels changed)."""
    labels = _label_props(props, (), FIGURE_AXIS_PROPS)
    source = figure_source(props)
    row = wording.get(wording_sha(source.get("title"), source.get("notes"))) or {}
    rewritten = withheld = 0
    for k in source:
        del props[k]
        if row.get(k):
            props[k] = row[k]
            rewritten += 1
        else:
            withheld += 1
    if rewritten:
        props.update(wording="llm_brief", wording_model=row.get("model"), text_origin=LLM_ORIGIN)
    elif withheld:
        props["wording"] = "withheld"
    elif labels:
        props["wording"] = "cut"
    return rewritten, withheld, labels


def _chart_text(fig: dict) -> str:
    """A chart chunk's text from its figure, in the form rag.chunk writes it."""
    points = fig.get("n_points")
    parts = (f"Chart: {fig.get('chart_type') or 'unspecified type'}.",
             f"Title: {str(fig['title']).rstrip('.')}." if fig.get("title") else "",
             f"X axis: {fig['x_axis']}." if fig.get("x_axis") else "",
             f"Y axis: {fig['y_axis']}." if fig.get("y_axis") else "",
             f"{fig['n_series']} series." if fig.get("n_series") else "",
             f"{points:g} digitized data points." if points else "",
             f"Notes: {fig['notes']}" if fig.get("notes") else "")
    return " ".join(p for p in parts if p)


def source_props(paper: dict) -> dict:
    """What a row of a paper carries to name it: its short citation and its DOI, else its PMID."""
    stem = str(paper.get("stem") or paper.get("key"))
    props = {"cite": re.sub(r"(_\d{4})_\d+$", r"\1", stem)}
    if paper.get("doi"):
        props["doi"] = paper["doi"]
    elif paper.get("pmid"):
        props["pmid"] = paper["pmid"]
    return props


def _record_header(props: dict) -> str:
    dom = props.get("domain")
    fields = {"pk": ("parameterization", "topology_template", "measured_compound"),
              "pd": ("biomarker", "model_family"),
              "pgx": ("gene", "mechanism", "target_parameter_id")}.get(dom, ())
    bits = [str(props[f]) for f in fields if props.get(f)]
    # a scenario is a slug of the column header it came from: named while it is short
    if props.get("scenario") and props["scenario"] != "reference" and not _too_long(props["scenario"]):
        bits.append(f"scenario {props['scenario']}")
    head = {"pk": "a popPK record", "pd": "a PD record", "pgx": "a PGx record"}.get(dom, "a record")
    return head + (f" ({', '.join(bits)})" if bits else "")


def record_snapshot(rec: dict, params: list[dict], edges: list[dict], paper: dict, tables: dict,
                    drug: str) -> str:
    """One sentence about a record, filled in from extracted fields only, so it repeats no text
    of the paper. It states the status, so a rejected value does not read as a finding."""
    props, cite = rec["props"], _short_cite(paper)
    vals = []
    with_value = [p for p in params if p["props"].get("value") is not None]
    for p in with_value[:SNAPSHOT_MAX_PARAMETERS]:
        q = p["props"]
        name = q.get("name") if q.get("name") not in (None, "", "NIL") else q.get("symbol") or q.get("parameter_id")
        unit = f" {q['unit_verbatim']}" if q.get("unit_verbatim") else ""
        of = f" ({q['compound']})" if q.get("compound") else ""
        vals.append(f"{name} = {q.get('value')}{unit}{of}")
    more = len(with_value) - SNAPSHOT_MAX_PARAMETERS
    text = f"{cite} has {_record_header(props)} for {drug}"
    if props.get("population_label") or props.get("population"):
        # not "in": a label joined to the drug's name can rebuild a run of the paper's title
        text += f". Population: {props.get('population_label') or props.get('population')}"
    if vals:
        text += ". Values: " + "; ".join(vals) + (f"; and {more} more" if more > 0 else "")
    text += f". Status: {props.get('review_status') or props.get('status') or props.get('interpret_status') or 'not stated'}."
    where = _locators(edges, tables)
    if where:
        text += " Found in " + ", ".join(where) + "."
    link = _paper_link(paper)
    return text + (f" Read the paper: {link}" if link else "")


def _snapshots(g: dict, records: list[dict], params: list[dict], evidence: list[dict],
               papers: list[dict], classes: frozenset, cls: dict, tables: dict) -> list[dict]:
    props_of = {p["key"]: p["props"] for p in papers}
    stem_of = {p["key"]: p.get("stem") for p in papers}
    by_record: dict[str, list[dict]] = {}
    for p in params:
        by_record.setdefault(p["record"], []).append(p)
    by_param: dict[str, list[dict]] = {}
    for e in evidence:
        by_param.setdefault(e["a"], []).append(e)
    drug = str(g.get("slug") or "").removeprefix("drug_").removeprefix("toxin_").replace("_", " ")
    out = []
    for r in records:
        if cls.get(r.get("paper")) not in classes or r["paper"] not in props_of:
            continue
        ps = by_record.get(r["key"], [])
        edges = [e for p in ps for e in by_param.get(p["key"], [])]
        paper = props_of[r["paper"]]
        text = record_snapshot(r, ps, edges, paper, tables, drug)
        sha = hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]
        key = f"{r['paper']}|snapshot|{sha}"
        chunk = {"key": key, "paper": r["paper"], "props": {
            "key": key, "kind": "snapshot", "stem": stem_of[r["paper"]] or r["props"].get("stem"),
            "section": "snapshot", "section_type": "snapshot", "ord": 0, "text": text,
            "n_char": len(text), "text_sha": sha, "record": r["key"], "url": _paper_link(paper),
            "license": paper.get("license")}}
        _as_pipeline_text(chunk["props"], "generated from the record's extracted fields; "
                                          "no text of the paper")
        chunk["props"] = {k: v for k, v in chunk["props"].items() if v is not None}
        out.append(chunk)
    return out


# words, not numbers: a run of values or a formula is data, and the same numbers in the paper are
# no copied sentence. One-letter tokens ("a", "c.388A>G") count neither.
_WORD = re.compile(r"[a-z][a-z0-9]+")


def _words(text) -> list[str]:
    return _WORD.findall(str(text).lower())


def closed_text_overlaps(source: dict, filtered: dict, n_words: int = OVERLAP_WORDS) -> list[str]:
    """Runs of n_words of a closed paper's text in what else ships from it, as
    'where.property: excerpt'. `source` is the unfiltered drug, the only place that text exists.
    Not searched: bibliographic data and the identifiers made from a column header."""
    cls = paper_classes(source)
    text: dict[str, set] = {}
    for c in source["chunks"]:
        if cls.get(c["paper"]) == "closed" and c["props"].get("kind") != "chart":
            w = _words(c["props"].get("text", ""))
            text.setdefault(c["paper"], set()).update(
                " ".join(w[i:i + n_words]) for i in range(len(w) - n_words + 1))
    if not text:
        return []
    rec_paper = {r["key"]: r["paper"] for r in source["records"]}
    par_paper = {p["key"]: rec_paper.get(p["record"]) for p in source["parameters"]}
    skip = {"key", "uid", "scenario", "record", "text_sha", "cite", "doi", "pmid", "stem"}
    found: list[str] = []

    def strings(v):
        if isinstance(v, str):
            yield v
        elif isinstance(v, (list, tuple)):
            for x in v:
                yield from strings(x)

    def scan(where: str, paper, props: dict) -> None:
        grams = text.get(paper)
        if not grams:
            return
        for k, v in props.items():
            if k in skip:
                continue
            for s in strings(v):
                w = _words(s)
                # a list of one gene's alleles repeats a word: names, however long the list
                if any(len(set(w[i:i + n_words])) > n_words / 2 and " ".join(w[i:i + n_words]) in grams
                       for i in range(len(w) - n_words + 1)):
                    found.append(f"{where}.{k} of {paper}: {s[:80]}")

    for r in filtered["records"]:
        scan("Record", r["paper"], r["props"])
    for p in filtered["parameters"]:
        scan("Parameter", par_paper.get(p["key"]), p["props"])
    for e in filtered["evidence"]:
        scan("SUPPORTED_BY", par_paper.get(e["a"]), e["props"])
    for e in filtered["checks"]:
        scan("CHECKED", rec_paper.get(e["a"]), e["props"])
    for e in filtered["screened"]:
        scan("SCREENED", e["a"], e["props"])
    for c in filtered["chunks"]:
        if c["props"].get("kind") in ("snapshot", "chart"):
            scan("Chunk", c["paper"], c["props"])
    for f in filtered["figures"]:
        scan("Figure", f["paper"], f["props"])
    for t in filtered["tables"]:
        scan("Table", t["paper"], t["props"])
    return found


# from the most open class to the least: the strictest of two known licences wins
CLASS_ORDER = ("closed", "cite", "redistribute-nd", "redistribute")


def merge_licences(seen) -> tuple | None:
    """One (license, oa_status, license_source) from what a paper's drug folders say. A folder
    with no lookup says nothing: a licence beats an OA status alone, which beats neither. Between
    two licences the stricter one wins, then the alphabetically first, so reruns agree."""
    seen = sorted(set(seen), key=lambda x: tuple(str(v) for v in x))
    known = ([x for x in seen if x[0] and x[0] != "unknown"] or [x for x in seen if x[1]])
    if not known:
        return None
    return min(known, key=lambda x: CLASS_ORDER.index(text_class(x[0], x[1])))


def paper_classes(g: dict) -> dict[str, str]:
    return {p["key"]: text_class(p["props"].get("license"), p["props"].get("oa_status"))
            for p in g["papers"]}


def apply_text_policy(g: dict, policy: Policy | str, *, drugbank_release: str | None = None,
                      wording: dict | None = None) -> tuple[dict, dict]:
    """The rows of `g` that `policy` allows, and a report of what was left out.
    drugbank_release (e.g. "5.1, exported 2026-03-05") goes into DrugBank attributions. wording is
    export.figure_wording.load(): a figure field with no rewrite in it does not ship."""
    pol = POLICIES[policy] if isinstance(policy, str) else policy
    g = copy.deepcopy(g)
    cls = paper_classes(g)
    chunk_paper = {c["key"]: c["paper"] for c in g["chunks"]}
    table_paper = {t["key"]: t["paper"] for t in g["tables"]}
    # what would ship of a paper with no text of its own: a value that names it, a chart reading
    has_content = ({r.get("paper") for r in g["records"]} | {e["b"] for e in g["reported_in"]}
                   | {e["b"] for e in g["driven_by_paper"]} | {f["paper"] for f in g["figures"]}
                   | {c["paper"] for c in g["chunks"] if c["props"].get("kind") in pol.pipeline_kinds}
                   | {e["b"] for e in g["evidence"] if e["target"] == "Paper"}
                   | {chunk_paper.get(e["b"]) for e in g["evidence"] if e["target"] == "Chunk"}
                   | {table_paper.get(e["b"]) for e in g["evidence"] if e["target"] == "Table"})
    empty = {k for k, c in cls.items() if c in pol.drop_empty and k not in has_content}
    dropped_papers = {k for k, c in cls.items() if c in pol.drop} | empty
    kept_papers = set(cls) - dropped_papers

    def klass(paper_key: str | None) -> str:
        return cls.get(paper_key, "closed")

    def may_quote(paper_key: str | None) -> bool:
        k = klass(paper_key)
        return k in pol.cited or k in pol.fulltext

    original_tables = {t["key"]: copy.deepcopy(t) for t in g["tables"]}

    # records of dropped papers, and everything that hangs on them
    drop_records = {r["key"] for r in g["records"] if r.get("paper") in dropped_papers}
    drop_params = {p["key"] for p in g["parameters"] if p["record"] in drop_records}
    model_emitters: dict[str, set] = {}
    for e in g["emitted_as"]:
        model_emitters.setdefault(e["b"], set()).add(e["a"])
    drop_models = {m for m, recs in model_emitters.items() if recs <= drop_records}

    # what the surviving parameters cite
    live_evidence = [e for e in g["evidence"] if e["a"] not in drop_params]
    cited_chunks = {e["b"] for e in live_evidence if e["target"] == "Chunk"}
    cited_tables = {e["b"] for e in live_evidence if e["target"] == "Table"}

    caption_of_cited = {e["a"] for e in g["chunk_tables"] if e["b"] in cited_tables}

    def keep_chunk(c: dict) -> bool:
        k = klass(c["paper"])
        if c["paper"] in dropped_papers:
            return False
        if c["props"].get("kind") in pol.pipeline_kinds:
            return True
        if k in pol.fulltext:
            return True
        if k in pol.abstract and c["props"].get("kind") == "abstract":
            return True
        if k in pol.cited and (c["key"] in cited_chunks or
                               (c["key"] in caption_of_cited and c["props"].get("kind") == "caption")):
            return True
        return False

    chunks = [c for c in g["chunks"] if keep_chunk(c)]
    kept_chunks = {c["key"] for c in chunks}
    for c in chunks:
        if c["props"].get("kind") in pol.pipeline_kinds:
            _as_pipeline_text(c["props"], "chart digitisation of the paper's figure")

    tables = []
    for t in g["tables"]:
        k = klass(t["paper"])
        if t["paper"] in dropped_papers:
            continue
        if k in pol.fulltext:
            tables.append(t)
        elif k in pol.cited and t["key"] in cited_tables:
            for p in TABLE_TEXT_PROPS:
                t["props"].pop(p, None)
            tables.append(t)
    kept_tables = {t["key"] for t in tables}

    # a figure node holds only what chart digitisation read (ours) and a path to the PNG,
    # which no public export ships
    figures, labels_changed, figures_rewritten, fields_withheld = [], 0, 0, 0
    for f in g["figures"]:
        if f["paper"] in dropped_papers:
            continue
        f["props"].pop("image", None)
        _as_pipeline_text(f["props"], "chart digitisation of the paper's figure")
        if klass(f["paper"]) not in REDIST:
            rewritten, left_out, labels = _brief_figure(f["props"], wording or {})
            figures_rewritten += bool(rewritten)
            fields_withheld += left_out
            labels_changed += labels
        figures.append(f)
    kept_figures = {f["key"] for f in figures}

    # a chart chunk of such a paper says what its figure now says. One with no figure cannot be
    # rebuilt, and one that says nothing is left out
    chunk_figure = {e["a"]: e["b"] for e in g["chunk_figures"]}
    figure_props = {f["key"]: f["props"] for f in figures}
    rebuilt, charts_dropped, kept = 0, 0, []
    for c in chunks:
        if c["props"].get("kind") == "chart" and klass(c["paper"]) not in REDIST:
            fig = figure_props.get(chunk_figure.get(c["key"]))
            if fig is None:
                charts_dropped += 1
                continue
            if fig.get("wording"):
                text = _chart_text(fig)
                if len(text) < CHART_TEXT_MIN:
                    charts_dropped += 1
                    continue
                c["props"].update(text=text, n_char=len(text), wording=fig["wording"],
                                  text_sha=hashlib.sha256(text.encode("utf-8")).hexdigest()[:16])
                c["props"]["text_origin"] = fig["text_origin"]
                rebuilt += 1
        kept.append(c)
    chunks = kept
    kept_chunks = {c["key"] for c in chunks}

    # evidence: re-point what lost its target, strip quotes the class may not carry
    evidence, withheld, quotes_dropped = [], 0, set()
    for e in live_evidence:
        e = dict(e, props=dict(e["props"]))
        if e["target"] == "Chunk" and e["b"] not in kept_chunks:
            e.update(target="Paper", b=chunk_paper.get(e["b"]))
            e["props"]["text_withheld"] = True
            withheld += 1
        elif e["target"] == "Table" and e["b"] not in kept_tables:
            e.update(target="Paper", b=table_paper.get(e["b"]))
            e["props"]["text_withheld"] = True
            withheld += 1
        if e["target"] == "Paper" and e["b"] not in kept_papers:
            continue
        src_paper = e["b"] if e["target"] == "Paper" else (
            chunk_paper.get(e["b"]) if e["target"] == "Chunk" else table_paper.get(e["b"]))
        k = klass(src_paper)
        if "quote" in e["props"] and not (k in pol.cited or k in pol.fulltext):
            e["props"].pop("quote")
            quotes_dropped.add(e["a"])
        if not (k in pol.cited or k in pol.fulltext):
            labels_changed += _label_props(e["props"], EVIDENCE_LABEL_PROPS, ())
        evidence.append(e)

    # a parameter's own quote follows its record's paper, whatever its evidence edges point at
    record_paper = {r["key"]: r.get("paper") for r in g["records"]}
    params = []
    for p in g["parameters"]:
        if p["key"] in drop_params:
            continue
        if p["key"] in quotes_dropped or not may_quote(record_paper.get(p["record"])):
            p["props"].pop("quote", None)
        if not may_quote(record_paper.get(p["record"])):
            labels_changed += _label_props(p["props"], PARAMETER_LABEL_PROPS, ())
        params.append(p)

    records, record_text_dropped = [], 0
    for r in g["records"]:
        if r["key"] in drop_records:
            continue
        if not may_quote(r.get("paper")):
            for k in TEXT_RECORD_PROPS:
                record_text_dropped += r["props"].pop(k, None) is not None
            labels_changed += _label_props(r["props"], RECORD_LABEL_PROPS)
        records.append(r)

    screened = []
    for e in g["screened"]:
        if e["a"] in kept_papers:
            if not may_quote(e["a"]):
                e = dict(e, props={k: v for k, v in e["props"].items() if k not in SCREENED_TEXT_PROPS})
                labels_changed += _label_props(e["props"], RECORD_LABEL_PROPS)
            screened.append(e)

    def keep_edges(rows, a=None, b=None):
        return [r for r in rows if (a is None or a(r["a"])) and (b is None or b(r["b"]))]

    not_rec = lambda k: k not in drop_records            # noqa: E731
    not_param = lambda k: k not in drop_params           # noqa: E731
    kept_paper = lambda k: k in kept_papers              # noqa: E731

    papers = [p for p in g["papers"] if p["key"] in kept_papers]
    for p in papers:
        p["props"]["citation"] = citation(p["props"])
    db_attr = DRUGBANK_ATTRIBUTION.format(release=f" {drugbank_release}" if drugbank_release else "")
    for c in g["drug_chunks"]:
        if c.get("source") == "drugbank":
            url = c["props"].get("url")
            c["props"]["attribution"] = db_attr + (f"; source: {url}" if url else "")
    from_drugbank = {e["a"] for e in g["based_on"] if e["b"] == "drugbank"}
    for c in g["claims"]:
        if c["props"].get("key") in from_drugbank:
            c["props"]["attribution"] = ("written by the pipeline from DrugBank fields; " + db_attr)

    # the edges as collected: a withheld table is re-pointed at its paper above, and the snapshot
    # still names where the value was found
    snapshots = _snapshots(g, records, params, live_evidence, papers, pol.snapshot, cls, original_tables)
    named = {p["key"]: source_props(p["props"] | {"stem": p.get("stem") or p["props"].get("stem")}) for p in papers}
    for rows in (chunks, snapshots, tables, figures, records):
        for r in rows:
            r["props"].update(named.get(r.get("paper")) or {})
    out = dict(g)
    out.update(
        papers=papers,
        chunks=chunks + snapshots, tables=tables, figures=figures,
        chunk_tables=keep_edges(g["chunk_tables"], a=kept_chunks.__contains__,
                                b=kept_tables.__contains__),
        chunk_figures=keep_edges(g["chunk_figures"], a=kept_chunks.__contains__,
                                 b=kept_figures.__contains__),
        records=records,
        parameters=params, evidence=evidence,
        checks=keep_edges(g["checks"], a=not_rec),
        for_gene=keep_edges(g["for_gene"], a=not_rec),
        modifies=keep_edges(g["modifies"], a=not_rec),
        measures=keep_edges(g["measures"], a=not_rec),
        driven_by=keep_edges(g["driven_by"], a=not_rec, b=not_rec),
        driven_by_paper=keep_edges(g["driven_by_paper"], a=not_rec, b=kept_paper),
        emitted_as=keep_edges(g["emitted_as"], a=not_rec),
        models=[m for m in g["models"] if m["props"].get("model_id") not in drop_models],
        simulations=[s for s in g["simulations"] if s["model"] not in drop_models],
        of_compound=keep_edges(g["of_compound"], a=not_param),
        reported_in=keep_edges(g["reported_in"], a=not_param, b=kept_paper),
        screened=screened,
        references=[r for r in g["references"] if r["a"] in kept_papers],
    )
    out["counts"] = {k: len(v) for k, v in out.items() if isinstance(v, list)}
    out["text_policy"] = pol.name
    report = {
        "policy": pol.name,
        "papers": {c: sum(1 for k in cls.values() if k == c) for c in sorted(set(cls.values()))},
        "papers_dropped": len(dropped_papers), "papers_dropped_empty": len(empty),
        "record_text_dropped": record_text_dropped, "labels_changed": labels_changed,
        "snapshots": len(snapshots),
        "records_dropped": len(drop_records),
        "parameters_dropped": len(drop_params),
        "models_dropped": len(drop_models),
        "chunks_kept": len(chunks) + len(snapshots), "chunks_dropped": len(g["chunks"]) - len(chunks),
        "chart_chunks_kept": sum(1 for c in chunks if c["props"].get("kind") in pol.pipeline_kinds),
        "tables_kept": len(tables), "figures_kept": len(figures),
        "figures_rewritten": figures_rewritten, "figure_fields_withheld": fields_withheld,
        "chart_chunks_rebuilt": rebuilt, "chart_chunks_dropped": charts_dropped,
        "evidence_text_withheld": withheld, "quotes_dropped": len(quotes_dropped),
    }
    return out, report


def _as_pipeline_text(props: dict, origin: str) -> None:
    """Mark text the pipeline wrote: the collection licence, the paper's kept beside it."""
    if "license" in props:
        props["paper_license"] = props["license"]
    props.update(license=PIPELINE_LICENSE, open_text=True, text_origin=origin)
