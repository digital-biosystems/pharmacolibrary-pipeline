"""Paper-local addressable evidence. No previous extraction or review pool is input."""

from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET

import yaml

from .tables import Table, facts, quality
from ..table_semantics import from_export, from_markdown, from_xml, xml_grid

NS = {'t': 'http://www.tei-c.org/ns/1.0'}
XID = '{http://www.w3.org/XML/1998/namespace}id'


def load_yaml(path: Path) -> dict:
    if not path.is_file():
        return {}
    data = yaml.safe_load(path.read_text(encoding='utf-8')) or {}
    return data if isinstance(data, dict) else {}


def digest(value) -> str:
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, ensure_ascii=False, default=str).encode()
    ).hexdigest()


def text(el) -> str:
    return ' '.join(''.join(el.itertext()).split()) if el is not None else ''


def grid(element) -> tuple[list[list[str]], dict]:
    """Expand TEI row/column spans, retaining origin coordinates for each logical cell."""
    rows, origins, _ = xml_grid(element)
    return rows, origins


@dataclass
class Inventory:
    stem: str
    paper_id: str
    source_format: str
    regions: dict[str, str] = field(default_factory=dict)
    tables: dict[str, Table] = field(default_factory=dict)
    hashes: dict[str, str] = field(default_factory=dict)
    citations: dict[str, dict] = field(default_factory=dict)
    control_files: dict[str, str] = field(default_factory=dict)
    reference_links: dict[str, list[str]] = field(default_factory=dict)

    def fingerprint(self) -> str:
        return digest(self.hashes)

    def source_text(self, source: str) -> str:
        if source in self.regions:
            return self.regions[source]
        m = re.fullmatch(r'(.+):(?:row|header)(\d+):col(\d+)', source)
        if m and m[1] in self.tables:
            return self.tables[m[1]].source_text(source)
        return ''

    def packet(self, max_chars: int = 90000, priority: list[str] | None = None) -> tuple[str, dict]:
        # Tables FIRST; every omitted region is listed, not silently lost to a text slice.
        blocks = [(k, self.regions[k]) for k in ('title', 'abstract') if k in self.regions]
        # Tables that actually carry parameter facts go first among the tables: when the
        # packet has to be cut, the budget should be spent on the estimate table rather than
        # on a demographics table that happened to be parsed earlier.
        ordered_tables = sorted(
            self.tables.items(), key=lambda kv: (-len(facts(kv[1])), kv[0])
        )
        blocks += [(k, t.render()) for k, t in ordered_tables]
        blocks += [
            (k, v)
            for k, v in self.regions.items()
            if k not in self.tables and k not in ('title', 'abstract')
        ]
        blocks += [
            ('citation:' + k, json.dumps(v, ensure_ascii=False)) for k, v in self.citations.items()
        ]
        if priority:
            ranks = {key: i for i, key in enumerate(dict.fromkeys(priority))}
            blocks.sort(key=lambda item: ranks.get(item[0], len(ranks)))
        out, omitted, used = [], [], 0
        for key, body in blocks:
            block = f'\n<EVIDENCE id="{key}">\n{body}\n</EVIDENCE>\n'
            if used + len(block) > max_chars:
                omitted.append(key)
                continue
            out.append(block)
            used += len(block)
        return ''.join(out), {
            'chars': used,
            'omitted_ids': omitted,
            'evidence_sha256': self.fingerprint(),
        }


def paper_stems(drug_dir: Path) -> list[str]:
    stems = set()
    for directory in ('papers', 'extracted'):
        for p in (drug_dir / directory).glob('*'):
            for suffix in (
                '_metadata.yaml',
                '_abstract.txt',
                '_extracted.tei.xml',
                '_extracted.txt',
                '.pdf',
            ):
                if p.name.endswith(suffix) and not p.name.startswith('_'):
                    stem = p.name[: -len(suffix)]
                    if '_supplement' not in stem:
                        stems.add(stem)
                    break
    return sorted(stems)


def inventory(drug_dir: Path, stem: str) -> Inventory:
    pdir, extracted = drug_dir / 'papers', drug_dir / 'extracted'
    meta = load_yaml(pdir / f'{stem}_metadata.yaml')
    ident = str(meta.get('doi') or meta.get('pmid') or stem).lower()
    out = Inventory(stem, ident, 'abstract')
    # Hash raw evidence, including currently unreadable PDFs/SI: any upgrade invalidates caches.
    files = set(pdir.glob(f'{stem}_supplementary_*'))
    files.update((pdir / f'{stem}_supplement').rglob('*'))
    files.update(extracted.glob(f'{stem}_*'))
    files.update(
        pdir / f'{stem}{suffix}'
        for suffix in (
            '.pdf',
            '_metadata.yaml',
            '_abstract.txt',
            '_extracted.tei.xml',
            '_extracted.txt',
        )
    )
    # Author/year collisions have prefixes such as Paper_2025_2. A broad stem_* glob
    # otherwise imports another paper's supplementary text into this paper's evidence.
    other_stems = [s for s in paper_stems(drug_dir) if s != stem and s.startswith(stem + '_')]
    files = {
        p
        for p in files
        if not any(p.name.startswith(s + '_') or p.name == s + '.pdf' for s in other_stems)
    }
    for p in sorted(files):
        if p.is_file():
            out.hashes[str(p.relative_to(drug_dir))] = hashlib.sha256(p.read_bytes()).hexdigest()
    if meta.get('title'):
        out.regions['title'] = str(meta['title'])
    abstract = str(meta.get('abstract') or '')
    ab = pdir / f'{stem}_abstract.txt'
    if not abstract and ab.is_file():
        abstract = ab.read_text(errors='replace')
    if abstract:
        out.regions['abstract'] = abstract
    root = None
    for directory in (extracted, pdir):
        p = directory / f'{stem}_extracted.tei.xml'
        if p.is_file():
            try:
                root = ET.fromstring(p.read_text(errors='replace'))
                out.source_format = 'full_text'
                break
            except ET.ParseError:
                continue
    if root is not None:

        def paragraph(region_id, p, heading=''):
            out.regions[region_id] = heading + text(p)
            refs = [
                r.get('target', '').lstrip('#')
                for r in p.findall('.//t:ref', NS)
                if r.get('type') == 'bibr' and r.get('target')
            ]
            out.reference_links[region_id] = refs
            if refs:
                out.regions[region_id] += '\nCitation IDs: ' + ', '.join(refs)

        for i, p in enumerate(root.findall('.//t:body/t:p', NS)):
            paragraph(p.get(XID) or f'body:p{i}', p)
        for i, f in enumerate(root.findall('.//t:body/t:formula', NS)):
            out.regions[f.get(XID) or f'body:formula{i}'] = text(f)
        for i, div in enumerate(root.findall('.//t:body//t:div', NS)):
            head = text(div.find('t:head', NS))
            for j, p in enumerate(div.findall('t:p', NS)):
                paragraph(p.get(XID) or f'section{i}:p{j}', p, head + '\n')
            for j, f in enumerate(div.findall('t:formula', NS)):
                out.regions[f.get(XID) or f'section{i}:formula{j}'] = text(f)
        for i, fig in enumerate(root.findall('.//t:figure', NS)):
            tid = fig.get(XID) or f'figure{i}'
            cap = text(fig.find('t:head', NS)) + ' ' + text(fig.find('t:figDesc', NS))
            el = fig.find('t:table', NS)
            if el is not None:
                out.tables[tid] = from_xml(
                    el, tid, cap.strip(), text(fig.find('t:note', NS)),
                    f'{stem}_extracted.tei.xml')
            elif cap.strip():
                out.regions[tid] = cap.strip()
        for i, bib in enumerate(root.findall('.//t:listBibl/t:biblStruct', NS)):
            ids = {e.get('type', '').lower(): text(e) for e in bib.findall('.//t:idno', NS)}
            out.citations[bib.get(XID) or f'ref{i}'] = {'text': text(bib), **ids}
    if not any(k not in ('abstract', 'title') for k in out.regions):
        for directory in (extracted, pdir):
            p = directory / f'{stem}_extracted.txt'
            if p.is_file():
                body = p.read_text(errors='replace')
                if len(body.strip()) > 400:
                    out.source_format = 'full_text'
                    for i, start in enumerate(range(0, len(body), 6000)):
                        out.regions[f'text:{i}'] = body[start : start + 6000]
                    break
    # Keep alternate grids as addressable alternatives, not duplicate primary tables.
    for p in sorted(extracted.glob(f'{stem}_table_*.json')):
        try:
            data = json.loads(p.read_text())
        except (ValueError, OSError):
            continue
        if not isinstance(data, dict):
            continue
        if not data.get('rows'):
            continue
        tid = p.stem
        out.tables[tid] = from_export(data, tid, p.name)
    # Some exports exist only as Markdown.
    for p in sorted(extracted.glob(f'{stem}_table_*.md')):
        if p.stem in out.tables:
            continue
        table = from_markdown(p.read_text(errors='replace'), p.stem, p.name)
        if table.rows:
            out.tables[p.stem] = table
    for p in sorted(files):
        if not p.is_file():
            continue
        if (
            p.suffix.lower() in ('.ctl', '.mod', '.lst', '.res', '.nm')
            or p.name == f'{stem}_supplement.txt'
        ):
            body = p.read_text(errors='replace')
            rid = 'supplement:' + p.name
            if len(body) > 12000:
                for i, start in enumerate(range(0, len(body), 6000)):
                    out.regions[f'{rid}:part{i}'] = body[start : start + 6000]
            else:
                out.regions[rid] = body
            if '$THETA' in body.upper() or re.search(r'\$\s+THETA', body, re.I):
                out.control_files[rid] = body
    from .control import parse_runs

    for source, body in out.control_files.items():
        for run in parse_runs(body, source):
            for final in run['final_estimates']:
                out.regions[final['source']] = final['quote']
    for tid, t in out.tables.items():
        out.regions[tid] = t.render()
    return out


# A quote is the model RE-TYPING a span of the paper, so byte equality after collapsing
# whitespace is the wrong test: it fails on a unicode minus, a thin space, a soft hyphen, a
# curly quote or a dropped footnote marker, and the qwen3.8 run lost 115 bindings and 114
# study-context checks to exactly that. Normalise the characters a re-typing can change, then
# fall back to a token-level containment window, and report HOW the quote matched so a curator
# can see the difference between "verbatim" and "close".
_QUOTE_FOLD = {
    '\u2212': '-', '\u2013': '-', '\u2014': '-', '\u2010': '-', '\u2011': '-',
    '\u00ad': '', '\u2019': "'", '\u2018': "'", '\u201c': '"', '\u201d': '"',
    '\u00a0': ' ', '\u2009': ' ', '\u202f': ' ', '\u200b': '', '\u2026': '...',
    '\u00d7': 'x', '\u2044': '/',
}


def fold_quote(text: str) -> str:
    out = ''.join(_QUOTE_FOLD.get(ch, ch) for ch in str(text))
    return re.sub(r'\s+', ' ', out).strip().lower()


def quote_support(inv: Inventory, evidence_id: str, quote: str) -> tuple[bool, str]:
    """(supported, how) — how ∈ verbatim | folded | tokens | none."""
    if not str(quote).strip():
        return False, 'none'
    source = inv.source_text(evidence_id)
    norm = lambda s: re.sub(r'\s+', ' ', str(s)).strip()
    if norm(quote) in norm(source):
        return True, 'verbatim'
    fq, fs = fold_quote(quote), fold_quote(source)
    if fq and fq in fs:
        return True, 'folded'
    # Token containment: every word/number of the quote appears in the span, in order, with
    # at most a couple of intervening tokens. Catches a dropped marker or a re-ordered unit
    # without accepting an invented sentence.
    qt = re.findall(r'[a-z0-9./%-]+', fq)
    st = re.findall(r'[a-z0-9./%-]+', fs)
    if len(qt) >= 2 and st:
        i = 0
        gaps = 0
        for tok in qt:
            try:
                j = st.index(tok, i)
            except ValueError:
                return False, 'none'
            gaps += j - i
            i = j + 1
        if gaps <= max(4, len(qt)):
            return True, 'tokens'
    return False, 'none'


def supported_quote(inv: Inventory, evidence_id: str, quote: str) -> bool:
    return quote_support(inv, evidence_id, quote)[0]


def inventory_summary(inv: Inventory) -> dict:
    return {
        'paper_id': inv.paper_id,
        'source_format': inv.source_format,
        'hashes': inv.hashes,
        'tables': {
            k: {'caption': t.caption, 'quality': quality(t), 'facts': len(facts(t))}
            for k, t in inv.tables.items()
        },
        'citations': inv.citations,
    }


def unique_stems(drug_dir: Path, stems: list[str]) -> tuple[list[str], dict]:
    """Deduplicate DOI/PMID aliases, choosing the richest currently available evidence."""
    groups = {}
    aliases = {}
    for stem in stems:
        try:
            inv = inventory(drug_dir, stem)
        except (OSError, ValueError, yaml.YAMLError):
            # Keep malformed evidence in the queue so its per-paper failure is persisted;
            # it must not abort deduplication of the remaining papers.
            groups['unreadable:' + stem] = ((False, 0, 0), stem)
            continue
        key = inv.paper_id
        rank = (
            inv.source_format == 'full_text',
            len(inv.tables),
            sum(map(len, inv.regions.values())),
        )
        if key not in groups or rank > groups[key][0]:
            if key in groups:
                aliases[groups[key][1]] = stem
            groups[key] = (rank, stem)
        else:
            aliases[stem] = groups[key][1]
    # Collapse chains if a later alias has still richer evidence.
    for old in aliases:
        while aliases[old] in aliases:
            aliases[old] = aliases[aliases[old]]
    return sorted(v[1] for v in groups.values()), aliases
