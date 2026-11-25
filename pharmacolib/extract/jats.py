#!/usr/bin/env python3
"""
extract/jats.py — priority full-text path: publisher JATS/NLM XML → GROBID-compatible TEI.

The conservative pipeline is PDF → GROBID → {stem}_extracted.tei.xml → scholar parses the TEI.
GROBID heuristically reconstructs structure from a PDF; for Open-Access papers a far more
reliable source exists: the publisher's own JATS (NLM) XML, served by Europe PMC / PMC OA as
authoritative structured full text (clean sections, tables as real cell grids). This module
fetches that XML for an OA paper and converts it into the SAME minimal TEI shape the scholar
parsers already consume (tei:figure[@type=table] with tei:row/tei:cell, tei:div/tei:head/tei:p,
profileDesc/abstract). When it succeeds it is used INSTEAD of GROBID; otherwise the caller
falls back to the PDF → GROBID → pdfplumber chain unchanged.

Disable with PK_DISABLE_JATS=1.
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from xml.etree import ElementTree as ET
from xml.sax.saxutils import escape

import requests
import yaml


_TEI_URI = "http://www.tei-c.org/ns/1.0"
_EPMC_FULLTEXT = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
_NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
_TIMEOUT = 30


def _disabled() -> bool:
    return os.environ.get("PK_DISABLE_JATS", "").strip().lower() in {"1", "true", "yes", "on"}


def _verify():
    # Verified, like the rest of the pipeline (REQUESTS_CA_BUNDLE is honoured by requests);
    # PK_AGENT_INSECURE_SSL=1 skips it (pharmacolib.tls).
    from pharmacolib import tls
    return tls.verify()


# ── fetch ───────────────────────────────────────────────────────────────────────
def _resolve_pmcid(pmid: str, doi: str) -> tuple[str | None, bool]:
    """(pmcid, is_open_access) for a paper, via Europe PMC core (reused from download)."""
    try:
        from pharmacolib.literature.download import _europepmc_core
        rec = _europepmc_core((pmid or "").strip(), (doi or "").strip())
    except Exception:
        rec = None
    if not rec:
        return None, False
    return rec.get("pmcid"), str(rec.get("isOpenAccess", "")).upper() == "Y"


def fetch_jats(pmid: str, doi: str) -> str:
    """Fetch JATS/NLM full-text XML for a paper, or '' when unavailable. Tries Europe PMC
    fullTextXML first, then NCBI efetch (db=pmc), and returns whichever yields real full text.

    The `isOpenAccess` flag is NOT used as a hard gate: Europe PMC marks many PMC papers not-OA
    even though their full-text XML is still retrievable via NCBI efetch (db=pmc). Requiring a
    PMCID is enough — the content guard below (`<article>` / `<table-wrap>` present) is what
    decides whether a usable document actually came back, so a not-OA-flagged paper whose XML
    IS served is recovered instead of being dropped early."""
    pmcid, _is_oa = _resolve_pmcid(pmid, doi)
    if not pmcid:
        return ""
    num = re.sub(r"\D", "", pmcid)                      # 'PMC5662662' → '5662662'
    for name, call in (
        ("europepmc", lambda: requests.get(_EPMC_FULLTEXT.format(pmcid=pmcid),
                                           timeout=_TIMEOUT, verify=_verify())),
        ("ncbi", lambda: requests.get(_NCBI_EFETCH, params={"db": "pmc", "id": num,
                                                            "rettype": "xml"},
                                      timeout=_TIMEOUT, verify=_verify())),
    ):
        try:
            r = call()
            if r.status_code == 200 and ("<article" in r.text or "<table-wrap" in r.text):
                return r.text
        except Exception:
            continue
    return ""


# ── JATS → TEI ────────────────────────────────────────────────────────────────
def _strip_ns(xml: str) -> str:
    """Drop XML namespace declarations/prefixes so a plain (localname) parse works for both
    namespaced and DTD-style JATS."""
    xml = re.sub(r"\sxmlns(:\w+)?=\"[^\"]*\"", "", xml)
    xml = re.sub(r"<(/?)(\w+):", r"<\1", xml)
    xml = re.sub(r"\s\w+:(\w+=)", r" \1", xml)          # drop prefixed attrs' prefixes
    return xml


_TEX_PREAMBLE = re.compile(r"\\documentclass.*?\\begin\{document\}|\\end\{document\}", re.S)


def _texts(el):
    """el's text like itertext(), but a formula's <alternatives> give ONE of their forms: the
    MathML when present, else the TeX without its preamble. PMC prints both, and joined they
    put '\\documentclass[12pt]{minimal} \\usepackage{amsmath} … $$\\eta$$ … η' into a table
    header (ibuprofen Morse_2022's shrinkage column), which then became a record key."""
    if el.tag == "alternatives":
        kids = [c for c in el if c.tag in ("math", "tex-math")]
        pick = next((c for c in kids if c.tag == "math"), kids[0] if kids else None)
        if pick is not None:
            yield from _texts(pick)
        return
    if el.tag == "tex-math":
        yield _TEX_PREAMBLE.sub("", "".join(el.itertext())).replace("$", "")
        return
    if el.text:
        yield el.text
    for c in el:
        yield from _texts(c)
        if c.tail:
            yield c.tail


def _txt(el) -> str:
    return re.sub(r"\s+", " ", "".join(_texts(el))).strip() if el is not None else ""


def _tei(tag: str, parent=None, text: str = "") -> ET.Element:
    el = ET.SubElement(parent, f"{{{_TEI_URI}}}{tag}") if parent is not None \
        else ET.Element(f"{{{_TEI_URI}}}{tag}")
    if text:
        el.text = text
    return el


def _expand_cells(tr) -> list[str]:
    """Cells of a JATS <tr>, expanding colspan (repeat text) so columns align positionally."""
    out = []
    for c in list(tr):
        if c.tag not in ("td", "th"):
            continue
        span = 1
        try:
            span = max(1, int(c.get("colspan", "1")))
        except ValueError:
            span = 1
        out.extend([_txt(c)] * span)
    return out


def jats_to_tei(jats_xml: str) -> str:
    """Convert JATS/NLM XML to a minimal TEI document the scholar parsers consume. Returns ''
    when the XML can't be parsed or has no usable body/tables."""
    if not jats_xml:
        return ""
    try:
        root = ET.fromstring(_strip_ns(jats_xml))
    except ET.ParseError:
        return ""

    front = root.find(".//front")
    body = root.find(".//body")
    title = _txt(root.find(".//article-meta/title-group/article-title")) or \
        _txt(root.find(".//article-title"))
    abstract = _txt(root.find(".//abstract"))

    tei = _tei("TEI")
    hdr = _tei("teiHeader", tei)
    fd = _tei("fileDesc", hdr)
    ts = _tei("titleStmt", fd)
    _tei("title", ts, title)
    sd = _tei("sourceDesc", fd)
    bs = _tei("biblStruct", sd)
    an = _tei("analytic", bs)
    _tei("title", an, title)
    prof = _tei("profileDesc", hdr)
    if abstract:
        ab = _tei("abstract", prof)
        _tei("p", ab, abstract)
    _tei("note", hdr, "source: JATS (Open-Access full text) converted to TEI")

    text = _tei("text", tei)
    tbody = _tei("body", text)

    # sections → div/head/p (one div per <sec> at any depth; direct <p> children only, to
    # avoid duplicating nested-section paragraphs). Table cross-refs are preserved as tei:ref
    # so locate()'s table-reference scoring still works.
    n_p = 0
    if body is not None:
        for sec in body.findall(".//sec"):
            div = _tei("div", tbody)
            _tei("head", div, _txt(sec.find("title")))
            for p in sec.findall("p"):
                pe = _tei("p", div, _txt(p))
                for xr in p.findall(".//xref"):
                    rid = xr.get("rid")
                    if rid and xr.get("ref-type") in ("table", "fig", None):
                        _tei("ref", pe).set("target", f"#{rid}")
                n_p += 1
        # paragraphs directly under body (no enclosing sec)
        for p in body.findall("p"):
            _tei("p", _tei("div", tbody), _txt(p))
            n_p += 1

    # tables → figure[@type=table] with row/cell grid; caption = 'Label. caption', note = foot
    n_tab = 0
    for i, tw in enumerate(root.findall(".//table-wrap")):
        fig = _tei("figure", tbody)
        fig.set("type", "table")
        fig.set(f"{{http://www.w3.org/XML/1998/namespace}}id", tw.get("id") or f"tab_{i}")
        label = _txt(tw.find("label"))
        cap = _txt(tw.find("caption"))
        _tei("head", fig, (f"{label}. {cap}" if label else cap).strip())
        foot = _txt(tw.find("table-wrap-foot"))
        if foot:
            _tei("note", fig, foot)
        table = tw.find(".//table")
        tei_table = _tei("table", fig)
        rows = table.findall(".//tr") if table is not None else []
        for tr in rows:
            row = _tei("row", tei_table)
            for cell in _expand_cells(tr):
                _tei("cell", row, cell)
        if rows:
            n_tab += 1

    # non-table figures → figure/figDesc
    for i, f in enumerate(root.findall(".//fig")):
        fig = _tei("figure", tbody)
        fig.set(f"{{http://www.w3.org/XML/1998/namespace}}id", f.get("id") or f"fig_{i}")
        label = _txt(f.find("label"))
        cap = _txt(f.find("caption"))
        _tei("figDesc", fig, (f"{label}. {cap}" if label else cap).strip())

    if n_p == 0 and n_tab == 0:
        return ""                                        # nothing useful recovered
    return ET.tostring(tei, encoding="unicode")


def tei_plaintext(tei_xml: str) -> str:
    """Flat text (title + abstract + body paragraphs) from a TEI document, for the
    {stem}_extracted.txt cache."""
    try:
        root = ET.fromstring(tei_xml)
    except ET.ParseError:
        return ""
    ns = {"tei": _TEI_URI}
    parts = []
    for path in (".//tei:sourceDesc//tei:analytic/tei:title",
                 ".//tei:profileDesc/tei:abstract"):
        el = root.find(path, ns)
        if el is not None and _txt(el):
            parts.append(_txt(el))
    for p in root.findall(".//tei:body//tei:p", ns):
        t = _txt(p)
        if t:
            parts.append(t)
    return "\n\n".join(parts)


# ── integration entry point ─────────────────────────────────────────────────────
def jats_tei_for_stem(stem: str, out_dir: str) -> str:
    """Fetch + convert OA JATS to TEI for a paper *stem*, reading its PMID/DOI from
    papers/{stem}_metadata.yaml (papers/ is a sibling of the extracted *out_dir*). Returns the
    TEI XML string, or '' when disabled / not OA / unavailable / conversion empty."""
    if _disabled():
        return ""
    papers = Path(out_dir).parent / "papers"
    meta = papers / f"{stem}_metadata.yaml"
    if not meta.is_file():
        return ""
    try:
        m = yaml.safe_load(meta.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return ""
    pmid, doi = str(m.get("pmid") or "").strip(), str(m.get("doi") or "").strip()
    if not pmid and not doi:
        return ""
    return jats_to_tei(fetch_jats(pmid, doi))
