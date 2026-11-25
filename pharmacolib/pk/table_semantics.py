"""Source-grounded table facts shared by the PK, PD and PGx readers.

Layout is evidence, not a parameter model. Logical header/orientation views never
rewrite ``Table.rows``; facts point back to the original value and context cells.
Ambiguous bindings are retained as issues, not resolved by proximity or physiology.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from collections import defaultdict
from functools import lru_cache
import hashlib
import json
import re

PARSER_VERSION = 3   # 2: header rows realigned (percentile, short and spanned rows; CI annotations)
                    # 3: 'x (a to b)' / '(a; b)' intervals, 'x (y%)' uncertainty, 'x [n]' annotation
NUM = r'[-+]?(?:\d+(?:[.,]\d+)?|[.,]\d+)(?:[eE][-+]?\d+)?'
# between an interval's bounds: '(4.1-6.2)', '(4.1, 6.2)', '(4.1; 6.2)', '(10.1 to 15.2)'
_SEP = r'(?:[,;–—-]|\bto\b)'
GENE = re.compile(
    r'\b(?:CYP\d[A-Z]\d+|SLC\d+[A-Z]\d+|SLCO\d[A-Z]\d+|ABC[BGCD]\d+|'
    r'UGT\d[A-Z]\d+|TPMT|NUDT15|DPYD|VKORC1|HLA-[ABC]|NAT2)\b')
_QUANTITY = re.compile(
    r'^(?:CL(?:[a-z\d]+)?|V(?:[cdps]|ss|\d+)?|Q\s*\d*|k\s*(?:a|el|tr|out|in|\d+)|'
    r't\s*lag|F|E\s*max|I\s*max|[EI]C\s*50|E0|R0|AUC|Cmax|half.life)(?:\b|[/,(\[])', re.I)
_UNC = re.compile(
    r'\b(?:R\.?S\.?E|S\.?D|S\.?E\.?M?|CV|standard error(?: of the mean)?|standard deviation)\b', re.I)
# 'Percentile' is a bound too: Lanke_2019's (tolvaptan) second header row, under 'Bootstrap
# Value', ends in '5th Percentile | 95th Percentile'. Unmatched, the row was read as data and the
# base and final estimate columns had no header — no estimate column at all (the stored CL/F,
# from the reader before this one, is the bootstrap 95th percentile).
_INTERVAL = re.compile(r'\b(?:CI|confidence|credible|IQR|range|lower|upper|LB|UB|percentiles?)\b',
                       re.I)
_DIAGNOSTIC = re.compile(
    r'\b(?:shrinkage|p[ -]?value|significance|subjects|sample size|OFV|AIC|BIC)\b|^n(?:\s|\(|$)', re.I)
_ALTERNATIVE = re.compile(r'\b(?:bootstrap|SIR|resampl\w*)\b', re.I)
_ESTIMATE = re.compile(r'\b(?:estimates?|estimated|values?|mean|median|typical|coefficient|theta)\b', re.I)
# 'I.I.V. (%)' (Dubbelboer_2025) is IIV spelled with dots; unmatched, its column read as a
# second estimate and the CV% replaced V1.
_RANDOM = re.compile(r'\b(?:I\.?I\.?V|I\.?O\.?V|B\.?S\.?V|variability|residual|covariance)\b'
                     r'|between.subject|between.occasion', re.I)
_STAT_ANNOT = re.compile(r'[([][^)\]]*(?:RSE|R\.S\.E|SD|SE|CV|CI|IQR)[^)\]]*[)\]]', re.I)
# A mean ± SD, or a value with its reference ('86 [87]'): a data cell, even one number() cannot read
_DATA_CELL = re.compile(r'\d\s*±\s*\d|\d\s*\[\d+\]')


def _diagnostic(text: str) -> bool:
    """A diagnostic column/row — unless the diagnostic is only co-reported with an estimate.

    'Base Estimate (RSE%) [η-shrinkage%]' (Nikolaidis_2026), 'Parameter Estimate, Shrinkage [%]'
    (Keij_2023) and 'CV IIV ka, % (shrinkage, %)' (Mak_2023) print the estimate and annotate
    the shrinkage beside it; typing them diagnostic turned every point estimate in the table
    into a table statistic. A bracketed diagnostic, or one named after an estimate word, is
    such an annotation; 'η-shrinkage (%)' or 'p-value' alone is still diagnostic."""
    main = re.sub(r'[(\[][^)\]]*[)\]]', ' ', text)
    hit = _DIAGNOSTIC.search(main)
    if not hit:
        return False
    estimate = _ESTIMATE.search(main)
    return not (estimate and estimate.start() < hit.start())


@dataclass
class Table:
    id: str
    caption: str
    rows: list[list[str]]
    note: str = ''
    source_file: str = ''
    header_rows: int = 0
    coordinates: dict = field(default_factory=dict)
    # Origin cells for merged spans; physical cells, not inferred fill-forward.
    spans: dict = field(default_factory=dict)
    representation: str = 'grid'
    page: int | None = None
    issues: list[str] = field(default_factory=list)
    raw_cells: dict = field(default_factory=dict)

    def source(self, row: int, column: int) -> str:
        origin = self.coordinates.get(f'{row}:{column}', [row, column])
        if origin[0] < 0:
            return f'{self.id}:header{-origin[0] - 1}:col{origin[1]}'
        return f'{self.id}:row{origin[0]}:col{origin[1]}'

    def render(self) -> str:
        return f'{self.caption}\n{self.note}\n' + '\n'.join(
            f'row {i}: ' + ' | '.join(f'[{j}] {c}' for j, c in enumerate(row))
            for i, row in enumerate(self.rows)
        )

    def source_text(self, source: str) -> str:
        for ri, row in enumerate(self.rows):
            for ci, cell in enumerate(row):
                if self.source(ri, ci) == source:
                    return cell
        return ''

    def snapshot(self) -> dict:
        """Serializable evidence, including raw cells and all known layout metadata."""
        width = max(map(len, self.rows), default=0)
        states = {f'{ri}:{ci}': ('missing' if ci >= len(row) else
                  'inherited' if self.coordinates.get(f'{ri}:{ci}', [ri, ci]) != [ri, ci]
                  and self.coordinates.get(f'{ri}:{ci}', [ri, ci])[0] >= 0 else
                  'blank' if not row[ci] else 'present')
                  for ri, row in enumerate(self.rows) for ci in range(width)}
        return {**asdict(self), 'cell_states': states,
                'resolved_header_rows': header_count(self), 'header_paths': header_paths(self),
                'parser_version': PARSER_VERSION,
                'source_hash': hashlib.sha256(json.dumps(
                    asdict(self), sort_keys=True, ensure_ascii=False).encode()).hexdigest()}


def _text(value) -> str:
    return '' if value is None else str(value)


def from_rows(rows, headers=(), *, table_id='', caption='', note='', source_file='',
              coordinates=None, header_rows=0) -> Table:
    """Adapt grids with either embedded or separately supplied headers, keeping origins."""
    raw = [[_text(c) for c in row] for row in rows]
    if headers and isinstance(headers[0], (list, tuple)):
        hs = [[_text(c) for c in row] for row in headers]
    else:
        hs = [[_text(c) for c in headers]] if headers else []
    coords = dict(coordinates or {})
    if hs and raw[:len(hs)] != hs:
        # External headers have their own address space; row0 remains the first data row.
        coords = {f'{r + len(hs)}:{c}': coords.get(f'{r}:{c}', [r, c])
                  for r, row in enumerate(raw) for c in range(len(row))}
        coords.update({f'{r}:{c}': [-r - 1, c] for r, row in enumerate(hs) for c in range(len(row))})
        raw = hs + raw
    return Table(table_id, caption, raw, note, source_file,
                 header_rows=header_rows or (len(hs) if len(hs) > 1 else 0), coordinates=coords)


def _unflatten_group_headers(headers: list, rows: list):
    """Restore a two-level header that an export flattened into one row.

    A vision read of Mak_2023 Table 2 ('SAEM: Estimates %RSE | FOCEi: Estimates %RSE') came back
    as headers 'Parameter | SAEM | Estimates | %RSE | FOCEi | Estimates | %RSE' with the SAEM
    and FOCEi columns empty: the two estimate columns lost their method, the paper's two models
    merged into one, and every parameter scored as missing. An all-empty column whose header is
    not a statistic, followed by statistic columns, is that group's spanning header. Returns
    (header_rows, rows, coordinates) or None when the table has no such markers."""
    if not headers or isinstance(headers[0], (list, tuple)) or not rows:
        return None
    hs = [_text(h).strip() for h in headers]
    cell = lambda r, i: _text(r[i]).strip() if i < len(r) else ''
    statistic = lambda h: bool(_ESTIMATE.search(h) or _UNC.search(h) or _INTERVAL.search(h)
                               or _DIAGNOSTIC.search(h) or re.search(r'%', h))
    markers = [i for i in range(1, len(hs)) if hs[i] and not statistic(hs[i])
               and all(not cell(r, i) for r in rows)
               and i + 1 < len(hs) and statistic(hs[i + 1])]
    if len(markers) < 2:
        return None
    keep = [i for i in range(len(hs)) if i not in markers]
    group, top = '', []
    for i in range(len(hs)):
        if i in markers:
            group = hs[i]
        elif i in keep:
            top.append(group if i > markers[0] else '')
    leaf = [hs[i] for i in keep]
    new_rows = [[cell(r, i) for i in keep] for r in rows]
    coords = {f'{r}:{c}': [r, i] for r in range(len(rows)) for c, i in enumerate(keep)}
    return [top, leaf], new_rows, coords


def from_export(data: dict, table_id: str, source_file='') -> Table:
    headers, rows, coords = data.get('headers') or [], data.get('rows') or [], None
    header_rows = int(data.get('header_rows') or 0)
    flat = _unflatten_group_headers(headers, rows)
    if flat:
        headers, rows, coords = flat
        header_rows = 2
    table = from_rows(rows, headers,
                      table_id=table_id, caption=_text(data.get('title')),
                      note=_text(data.get('footnotes')), source_file=source_file,
                      header_rows=header_rows, coordinates=coords)
    _align_spanned_header(table)
    table.representation = 'json'
    table.page = data.get('page')
    return table


def from_markdown(body: str, table_id: str, source_file='') -> Table:
    lines = body.splitlines()
    rows = [[c.strip() for c in line.strip().strip('|').split('|')]
            for line in lines if line.strip().startswith('|')
            and not re.fullmatch(r'\s*\|[ :|\-]+\|\s*', line)]
    return Table(table_id, lines[0].lstrip('# ') if lines else '', rows,
                 '\n'.join(line for line in lines if not line.strip().startswith(('|', '#'))),
                 source_file, representation='markdown')


def _spanned(row: list[str]) -> list[int]:
    """The columns a header spanning several columns covers (an expanded span repeats its text)."""
    return [j for j, c in enumerate(row) if c.strip() and (
        (j and row[j - 1] == c) or (j + 1 < len(row) and row[j + 1] == c))]


def _align_spanned_header(table: Table) -> Table:
    """Put a short header row back under the columns it labels.

    GROBID repeats a column-spanning header across its columns but drops the cells a row span
    covers: under 'Parameter | Estimate | SE (%) | Bootstrap | Bootstrap | Bias (%)' the next
    row is only 'Median | 95% Confidence Interval' (Zhang_2025 metformin), and read from the
    left 'Median' labels the parameter column and '95% CI' the estimate. A short row goes
    under the first of these that has exactly as many columns as it has cells:
      the columns under repeated headers (Zhang_2025; Lv_2025 clopidogrel, five sub-headers
        under 'Final Model' x2 and 'Bootstrap' x3);
      the same without a group at column 0, the row labels' own header spanning two columns
        and both rows (Campodónico_2022 ibuprofen, 'Genotype or phenotype');
      directly under the first row, every column but the first — the label column's header
        spans both rows and GROBID kept no span in the first row (Danielak_2017 clopidogrel:
        'Parameter | Final model | Bootstrap results | Bootstrap results' over 'Estimate (RSE,
        %) | Mean | 95% CI').
    Under every column but the first, the label column's header spans the row too, and the
    row gets it back as a span (Shoaf_2017 tolvaptan, 'Parameter' over '( N = 14) | 3.75 mg (N
    = 10) | …'): header_count reads the row as the header's, not as data without a label.
    Only a run of short rows from row 1 is aligned — the header, never a row further down
    (a review table's section row repeats its text across the table too), and never a row with
    a data cell, parsed or not (Thigpen_2019 codeine: 'Methadone | 86 [87] | 2.53 L/kg [89]'
    is one cell short too). A short row that fits none stays as printed, and header_count
    stops there."""
    rows, width = table.rows, max((len(r) for r in table.rows), default=0)
    for i in range(1, len(rows)):
        above, row = rows[i - 1], rows[i]
        if (any(number(c) or _DATA_CELL.search(c) for c in above + row)
                or len(row) >= width or len(above) < width
                or not all(c.strip() for c in row)):
            break
        spanned = _spanned(above)
        options = [spanned]
        if spanned and spanned[0] == 0:
            options.append([j for j in spanned if above[j] != above[0]])
        if i == 1:
            options.append(list(range(1, width)))
        target = next((cols for cols in options if len(cols) == len(row)), None)
        if target is None:
            break
        # the physical cell stays the locator: column 3 of the aligned row is still row1:col0
        origins = [table.coordinates.pop(f'{i}:{old}', [i, old]) for old in range(len(row))]
        aligned = [''] * width
        for new, cell, origin in zip(target, row, origins):
            aligned[new] = cell
            table.coordinates[f'{i}:{new}'] = origin
        if target == list(range(1, width)) and above[0].strip():
            aligned[0] = above[0]
            table.coordinates[f'{i}:0'] = table.coordinates.get(f'{i - 1}:0', [i - 1, 0])
        rows[i] = aligned
    return table


def xml_grid(element) -> tuple[list[list[str]], dict, dict]:
    """Expand TEI/JATS spans while preserving physical cell origins and span sizes."""
    rows, origins, spans, active = [], {}, {}, {}
    local = lambda el: el.tag.rsplit('}', 1)[-1]
    row_elements = [el for el in element.iter() if local(el) in ('row', 'tr')]
    for ri, row in enumerate(row_elements):
        values = {}
        for col, (remaining, value, origin) in list(active.items()):
            values[col], origins[f'{ri}:{col}'] = value, origin
            if remaining == 1:
                del active[col]
            else:
                active[col] = (remaining - 1, value, origin)
        ci = 0
        for cell in row:
            if local(cell) not in ('cell', 'td', 'th'):
                continue
            try:
                width = max(1, int(cell.get('cols', cell.get('colspan', '1'))))
                height = max(1, int(cell.get('rows', cell.get('rowspan', '1'))))
            except ValueError:
                width = height = 1
            while any(c in values for c in range(ci, ci + width)):
                ci += 1
            value = ' '.join(''.join(cell.itertext()).split())
            spans[f'{ri}:{ci}'] = {'rows': height, 'columns': width, 'bbox': cell.get('coords'),
                                  'raw_text': ''.join(cell.itertext()), 'attributes': dict(cell.attrib)}
            for col in range(ci, ci + width):
                values[col], origins[f'{ri}:{col}'] = value, [ri, ci]
                if height > 1:
                    active[col] = (height - 1, value, [ri, ci])
            ci += width
        rows.append([values.get(c, '') for c in range(max(values, default=-1) + 1)])
    return rows, origins, spans


def from_xml(element, table_id='', caption='', note='', source_file='') -> Table:
    rows, coords, spans = xml_grid(element)
    # Explicit XML header roles override inference (not every source retains them).
    n = 0
    for row in (el for el in element.iter() if el.tag.rsplit('}', 1)[-1] in ('row', 'tr')):
        if len(row) and (row.get('role') == 'label' or all(c.tag.rsplit('}', 1)[-1] == 'th' for c in row)):
            n += 1
        else:
            break
    table = _align_spanned_header(Table(table_id, caption, rows, note, source_file, n, coords,
                                        spans, 'xml'))
    table.raw_cells = {key: {'text': span['raw_text'], 'attributes': span['attributes']}
                       for key, span in spans.items()}
    return table


def number(text: str) -> dict | None:
    """Strict packed-number parsing. An interval never supplies a point estimate."""
    printed = _text(text)
    s = printed.strip().replace('+/-', '±')
    s = re.sub(r'[−–—Ϫ](?=\d)', '-', s) if not re.search(r'\d\s*[–—]', s) else s.replace('−', '-')
    s = re.sub(r'[¹²³⁰ⁱ⁴-⁹†‡§∗*]+$', '', s).strip()
    s = re.sub(r'(?<=\d)\s+[a-z](?:,[a-z])*$', '', s).strip()
    if not s or s.upper() in ('NA', 'N/A') or s == '—':
        return None
    rhs = s.split('=', 1)[-1].strip() if '=' in s else s
    # Explicit grouped thousands with a decimal point or multiple groups are
    # unambiguous. A lone "1,234" is not: it may be 1234 or a decimal comma.
    rhs = re.sub(r'\d{1,3}(?:,\d{3})+(?:\.\d+)?',
                 lambda m: m[0].replace(',', '') if '.' in m[0] or m[0].count(',') > 1 else m[0], rhs)
    interval = re.fullmatch(rf'[\[(]\s*({NUM})\s*{_SEP}\s*({NUM})\s*[\])]', rhs)
    interval = interval or re.fullmatch(rf'({NUM})\s*(?:[–—-]|\bto\b)\s*({NUM})', rhs)
    if interval:
        return {'value': None, 'interval': [interval[1], interval[2]],
                'statistic': 'interval', 'printed': printed}
    m = re.fullmatch(rf'({NUM})\s*(%?)\s*(.*)', rhs)
    if not m:
        return None
    tail = m[3].strip()
    # A variance printed with its CV transform — ω² '0.244 (49.4% CV)' (Van_2013). The CV is
    # not an uncertainty, but the cell is a readable estimate, not an unparsed one (which
    # flagged a readable table severe and sent it to vision re-extraction).
    derived = re.fullmatch(rf'\(\s*({NUM})\s*%\s*CV\s*\)', tail, re.I)
    if derived:
        tail = ''
    fixed = bool(re.fullmatch(r'\(?\s*FIX(?:ED)?\s*\)?', tail, re.I))
    # '12.6 (8.5%)' — Estimate (RSE%), or n (%) in a demographics table: the header says which,
    # so the number in brackets is kept as an uncertainty in percent, never as the value
    unc = re.match(rf'(?:±\s*({NUM})|\(\s*({NUM})\s*(%?)\s*\))', tail)
    rest = tail[unc.end():].strip() if unc else tail
    # 'Estimate (RSE%) [η-shrinkage%]' prints '0.48 (34.33) [14.6]' (Nikolaidis_2026): a lone
    # bracketed number after the uncertainty is the header's annotation, kept but not a CI.
    # Without an uncertainty, '86 [87]' is an estimate with its annotation (a bracketed second
    # value or reference number), not an unreadable cell.
    annotation = re.fullmatch(rf'\[\s*({NUM})\s*%?\s*\]', rest)
    if annotation:
        rest = ''
    ci = re.fullmatch(rf'[\[(]\s*({NUM})\s*{_SEP}\s*({NUM})\s*[\])]', rest)
    if tail and not fixed and (not unc and not ci and not annotation or rest and not ci):
        return None
    out = {'value': m[1].replace(',', '.'), 'statistic': 'estimate',
           'printed': printed, 'fixed': fixed}
    if re.fullmatch(r'[-+]?[1-9]\d*,\d{3}', m[1]):
        out.update(value=None, statistic='ambiguous', issues=['ambiguous_numeric_format'])
    if m[2]:
        out['unit_inline'] = '%'
    if derived:
        out['derived'] = {'value': derived[1].replace(',', '.'), 'kind': 'CV%'}
    if annotation:
        out['annotation'] = annotation[1].replace(',', '.')
    if unc:
        out['uncertainty'] = {'value': (unc[1] or unc[2]).replace(',', '.'), 'kind': 'unspecified'}
        if unc[3]:
            out['uncertainty']['unit'] = '%'
    if ci:
        out['interval'] = [ci[1], ci[2]]
    return out


def header_count(table: Table) -> int:
    if table.header_rows:
        return min(table.header_rows, len(table.rows))
    if not table.rows:
        return 0
    n = 1
    for row in table.rows[1:]:
        cells = [c.strip() for c in row if c.strip()]
        if not cells or len(set(cells)) == 1 or any(number(c) for c in row):
            break
        # A continuation row narrower than the first is misaligned: a cell above spans it and
        # the grid does not say so (Lv_2025 clopidogrel, Ku_2018 diazepam: 'Parameter' over two
        # rows, so 'RSE (%)' would sit under 'Final Model' and the estimate read as its RSE).
        if len(row) < len(table.rows[0]):
            break
        # A row whose every cell sits under a header spanning several columns is that header's
        # sub-header, whatever it says ('Healthy adults' over '3.75 mg (N = 14) | 7.5 mg (N =
        # 14)', Shoaf_2017 tolvaptan); otherwise only a recognizable header continuation is
        # safe to consume as a header.
        spanned = set(_spanned(table.rows[n - 1]))
        under_span = all(j in spanned for j, c in enumerate(row) if c.strip())
        # So does a row the label column's header spans into: the same cell above, by origin
        label_spans = (row[0].strip() and row[0] == table.rows[n - 1][0] and
                       table.coordinates.get(f'{n}:0', [n, 0])
                       == table.coordinates.get(f'{n - 1}:0', [n - 1, 0]))
        if not under_span and not label_spans and not all(
                _ESTIMATE.search(c) or _UNC.search(c) or _INTERVAL.search(c)
                or _DIAGNOSTIC.search(c) or _ALTERNATIVE.search(c)
                or c.lower() in ('unit', 'units', 'description', 'parameter', 'definition')
                for c in cells):
            break
        n += 1
    return n


def header_paths(table: Table) -> list[list[dict]]:
    width = max(map(len, table.rows), default=0)
    paths = []
    for col in range(width):
        path = []
        for ri, row in enumerate(table.rows[:header_count(table)]):
            value = row[col].strip() if col < len(row) else ''
            if value and (not path or path[-1]['text'] != value):
                path.append({'text': value, 'source': table.source(ri, col)})
        paths.append(path)
    return paths


def headers(table: Table) -> list[str]:
    return [' / '.join(p['text'] for p in path) for path in header_paths(table)]


def table_kind(table: Table) -> str:
    text = (table.caption + ' ' + table.note).lower()
    for pattern, kind in ((r'non[ -]?compartmental|\bnca\b', 'NCA'),
                          (r'genotype|phenotype|pharmacogen|activity score', 'pgx')):
        if re.search(pattern, text):
            return kind
    if re.search(r'ic\s*50|ec\s*50|dose.response|concentration.response', text):
        return 'assay' if re.search(r'cell|in vitro|assay', text) else 'pd'
    return ('model' if re.search(r'parameter|final.*model|population.*model|mixed.effect', text)
            else 'unknown')


@lru_cache(maxsize=1024)
def _unit(label: str) -> str:
    # Reuse scientific unit spelling support, but never convert a reported value here.
    from ._scholarv3.units import label_unit
    return label_unit(label)


@lru_cache(maxsize=256)
def _unit_key(unit: str):
    from ._scholarv3.units import quantity
    q = quantity(1, unit)
    if q.get('unit_parse') == 'parsed':
        return q.get('unit_dimension'), q.get('value_si_normalized')
    return unit.strip()


def _scoped_units(text: str, label: str) -> list[str]:
    """Bind caption/footnote units to named quantities, not the last unit in the text.

    A matrix's row labels can be conditions rather than quantities; its single
    explicit unit declaration may then scope the matrix. Multiple declarations
    without a unique quantity match remain unresolved.
    """
    aliases = {
        'cl': ('cl', 'clearance'), 'v': ('v', 'volume'),
        'ec50': ('ec50', 'potency'), 'ic50': ('ic50', 'potency'),
        'emax': ('emax', 'effect size'), 'imax': ('imax', 'effect size'),
    }
    clean = re.sub(r'[^a-z0-9]', '', re.split(r'[([]', label)[0].lower())
    family = next((key for key in aliases if clean == key
                   or key in ('cl', 'v') and clean.startswith(key)), '')
    names = aliases.get(family, (clean,))
    found, matching, start = [], [], 0
    for match in re.finditer(r'\([^()]+\)|\[[^\[\]]+\]', text):
        unit = _unit(match[0])
        prefix = text[start:match.start()].rsplit(';', 1)[-1].rsplit('\n', 1)[-1].strip(' ,')
        start = match.end()
        if not unit or _UNC.search(prefix) or _INTERVAL.search(prefix):
            continue
        found.append(unit)
        if any(name and re.search(rf'(?<!\w){re.escape(name)}(?!\w)', prefix, re.I) for name in names):
            matching.append(unit)
    if matching:
        return list(dict.fromkeys(matching))
    if len(found) == 1 and not _QUANTITY.search(label):
        return found  # assay/observation matrix, not a different named parameter row
    return []


def _uncertainty_kind(text: str) -> str:
    text = re.sub(r'standard deviation', 'SD', text, flags=re.I)
    text = re.sub(r'standard error(?: of the mean)?', 'SE', text, flags=re.I)
    compact = text.replace('.', '').upper()
    # A percent SE/SEM column ('%SEM', 'SEM (%)', NONMEM's relative SE) is an RSE.
    if re.search(r'%\s*SEM?(?![A-Z])|(?<![A-Z])SEM?\s*\(?\s*%', compact):
        return 'RSE'
    compact = re.sub(r'(?<![A-Z])SEM(?![A-Z])', 'SE', compact)
    for kind in ('RSE', 'SD', 'SE', 'CV'):
        if re.search(rf'(?<![A-Z]){kind}(?![A-Z])', compact):
            return kind
    return 'unspecified'


def _interval_kind(text: str) -> str:
    if re.search(r'\bIQR\b|interquartile', text, re.I):
        return 'IQR'
    if re.search(r'\bCI\b|confidence|credible', text, re.I):
        return 'CI'
    if re.search(r'\bpercentiles?\b', text, re.I):
        return 'percentile'
    return 'range' if re.search(r'\brange\b', text, re.I) else 'unspecified'


def _column_role(path: list[dict]) -> str:
    text = ' / '.join(p['text'] for p in path)
    leaf = path[-1]['text'] if path else ''
    if re.fullmatch(r'units?', leaf, re.I):
        return 'unit'
    if re.search(r'description|definition', leaf, re.I):
        return 'description'
    if re.fullmatch(r'(?:cell line|assay|exposure time|time|dose|treatment|route|analyte|species)'
                    r'(?:\s*\([^)]*\))?', leaf, re.I):
        return 'condition'
    if _diagnostic(text):
        return 'diagnostic'
    if _ALTERNATIVE.search(text):
        return 'alternative'
    bare = _STAT_ANNOT.sub('', leaf)
    # the 50th percentile is the median, a point value — not one bound of an interval
    if _ESTIMATE.search(bare) or re.search(r'(?<![\d.])50(?:\.0+)?\s*(?:th)?\s*percentile', leaf, re.I):
        return 'estimate'
    # 'Cmax, ng/mL (90% CI)', 'GMR (90% CI)': a value printed with its interval (Moore_2022
    # temsavir, Matthews_2021 islatravir) — the cell parse finds the interval; read as an
    # interval column, the table had no estimate at all
    if _INTERVAL.search(bare) or (_INTERVAL.search(leaf) and not re.search(r'[A-Za-zα-ωΑ-Ω]', bare)):
        return 'interval'
    if _RANDOM.search(text):
        return 'random_effect'
    if _UNC.search(leaf):
        return 'uncertainty'
    # Named strata/conditions are value columns, but their scientific role stays unknown.
    return 'value' if re.search(r'[A-Za-zα-ωΑ-Ω]', text) else 'unknown'


def _group(path: list[dict]) -> tuple:
    # Statistic-only intermediate nodes (e.g. Final → 95% CI → Lower) do
    # not introduce a new model scope. Preserve identifiers such as Adult1.
    groups = []
    for part in path[:-1] if len(path) > 1 else path:
        text = re.sub(r'[([][^)\]]*[)\]]', '', part['text'])
        # a percentile's rank names a bound ('5th percentile', '5th–95th percentiles'), not a
        # model; '2nd occasion' stays
        text = re.sub(r'(?<!\w)\d+(?:\.\d+)?\s*(?:st|nd|rd|th)?(?:\s*[-–—]\s*\d+(?:\.\d+)?\s*'
                      r'(?:st|nd|rd|th)?)?\s*percentiles?\b', '', text, flags=re.I)
        text = _UNC.sub('', _INTERVAL.sub('', _ESTIMATE.sub('', text)))
        text = re.sub(r'(?<!\w)\d+(?:\.\d+)?%?', '', text)
        text = re.sub(r'[\s%./-]+', ' ', text).strip().lower()
        if text:
            groups.append(text)
    return tuple(groups)


def _orientation(table: Table, paths, label_score=None) -> str:
    score = label_score or (lambda label: bool(_QUANTITY.search(label)))
    n = header_count(table)
    row_hits = sum(bool(score(row[0])) for row in table.rows[n:] if row)
    col_hits = sum(bool(score(' / '.join(p['text'] for p in path))) for path in paths[1:])
    return 'columns' if col_hits >= 2 and col_hits > row_hits else 'rows'


def facts(table: Table, *, label_score=None, parse_cell=None) -> list[dict]:
    """Typed cells, explicit context links, and uniquely bound estimate uncertainties."""
    paths = header_paths(table)
    hs = [' / '.join(p['text'] for p in path) for path in paths]
    roles = [_column_role(p) for p in paths]
    orientation = _orientation(table, paths, label_score)
    n = header_count(table)
    labels = [i for i, p in enumerate(paths) if p and re.fullmatch(
        r'parameter(?: name)?|symbol|quantity|genotype|phenotype', p[-1]['text'], re.I)]
    label_col = labels[0] if labels else 0
    unit_cols = [i for i, role in enumerate(roles) if role == 'unit']
    desc_cols = [i for i, role in enumerate(roles) if role == 'description']
    section, gene, section_source = '', '', ''
    out = []
    for ri, row in enumerate(table.rows[n:], n):
        if not row:
            continue
        if ri > n and row in table.rows[:n]:
            continue  # repeated printed header, not a new scientific section
        label = row[label_col].strip() if label_col < len(row) else ''
        value_cols = [i for i in range(len(row)) if i != label_col and i not in unit_cols + desc_cols
                      and (i >= len(roles) or roles[i] != 'condition')]
        parsed_cells = {ci: number(row[ci]) for ci in value_cols}
        if parse_cell:
            for ci in value_cols:
                if parsed_cells[ci] is None:
                    p = parse_cell(row[ci])
                    if p and p.get('value_expression'):
                        parsed_cells[ci] = {'value': None, 'value_expression': p['value_expression'],
                                            'statistic': 'expression', 'printed': row[ci]}
        if not any(parsed_cells.values()):
            nonempty = list(dict.fromkeys(c.strip() for c in row if c.strip()))
            if label and nonempty:
                section = ' '.join(nonempty)
                section_source = table.source(ri, label_col)
                match = GENE.search(section)
                gene = match[0] if match else ''  # never carry a gene across a new block
            continue
        description = ' '.join(row[i] for i in desc_cols if i < len(row))
        row_units = [(row[i].strip(), table.source(ri, i), 'unit_column')
                     for i in unit_cols if i < len(row) and row[i].strip()]
        for ci, parsed in parsed_cells.items():
            if parsed is None:
                continue
            path = paths[ci] if ci < len(paths) else []
            header = ' / '.join(p['text'] for p in path)
            cell_label = header if orientation == 'columns' else label
            cell_path = ([{'text': label, 'source': table.source(ri, label_col)}]
                         if orientation == 'columns' else path)
            role = ('estimate' if orientation == 'columns' else
                    roles[ci] if ci < len(roles) else 'unknown')
            statistic = {'value': 'estimate', 'random_effect': 'estimate',
                         'alternative': 'alternative_estimate'}.get(role, role)
            if _diagnostic(cell_label):
                statistic = 'diagnostic'
            if parsed['statistic'] == 'interval':
                statistic = 'interval' if role != 'alternative' else 'alternative_interval'
            elif parsed['statistic'] == 'expression':
                statistic = 'expression' if role in ('estimate', 'value') else statistic
            elif parsed['statistic'] == 'ambiguous':
                statistic = 'ambiguous'
            candidates = list(row_units)
            statistic_unit = _unit(header) if role == 'uncertainty' else ''
            if statistic_unit:
                candidates = [(statistic_unit, path[-1]['source'], 'statistic_header')]
            # Equal-scope disagreements are blockers; narrower explicit units override broader ones.
            label_context = [(cell_label, table.source(ri, label_col), 'label')] if orientation == 'rows' else [
                (p['text'], p['source'], 'label') for p in path]
            label_context += [(row[i], table.source(ri, i), 'description') for i in desc_cols if i < len(row)]
            if statistic_unit:
                label_context = []
            for text, source, scope in label_context:
                u = _unit(text)
                if u:
                    candidates.append((u, source, scope))
            if parsed.get('unit_inline'):
                candidates.append((parsed['unit_inline'], table.source(ri, ci), 'inline'))
            if not candidates:
                contexts = [(p['text'], p['source'], 'header') for p in reversed(path)]
                contexts += [(section, section_source, 'section'),
                             (table.note, table.id + ':note', 'note'),
                             (table.caption, table.id + ':caption', 'caption')]
                for text, source, scope in contexts:
                    units = _scoped_units(text, cell_label) if scope in ('note', 'caption') else [_unit(text)]
                    units = [u for u in units if u]
                    if units:
                        candidates = [(u, source, scope) for u in units]
                        break
            issues = list(parsed.get('issues', []))
            if not cell_label:
                issues.append('missing_label')
            if role == 'unknown':
                issues.append('unknown_column_role')
            conflict = len({_unit_key(u) for u, _, _ in candidates}) > 1
            if conflict:
                issues.append('conflicting_units')
            unit = candidates[0][0] if candidates and not conflict else ''
            if unit_cols and not unit and not conflict and statistic == 'estimate':
                issues.append('missing_unit_binding')
            context = section + ' ' + cell_label + ' ' + header
            random = bool(_RANDOM.search(context))
            uncertainty = parsed.get('uncertainty')
            if uncertainty:
                uncertainty = {**uncertainty, 'kind': _uncertainty_kind(header),
                               'source': table.source(ri, ci), 'unit_verbatim': unit}
                if uncertainty['kind'] == 'unspecified':
                    uncertainty['kind'] = _uncertainty_kind(table.note + ' ' + table.caption)
                if uncertainty['kind'] in ('RSE', 'CV'):
                    uncertainty['unit_verbatim'] = '%'
            out.append({**parsed, 'statistic': statistic, 'label_verbatim': cell_label,
                        'interval_kind': _interval_kind(header + ' ' + table.note) if parsed.get('interval') or role == 'interval' else None,
                        'description': description, 'column_path': ' / '.join(p['text'] for p in cell_path),
                        'header_path': cell_path, 'header_sources': [p['source'] for p in cell_path],
                        'label_source': table.source(ri, label_col) if orientation == 'rows' else path[-1]['source'] if path else '',
                        'section': section, 'section_source': section_source, 'gene': gene,
                        'row': ri, 'column': ci, 'role': 'random_effect' if random else 'structural',
                        'quantity_role': 'random_effect' if random else 'unknown',
                        'column_role': role, 'orientation': orientation,
                        'conditions': [{'name': hs[i], 'value': row[i], 'source': table.source(ri, i)}
                                       for i, r in enumerate(roles) if r == 'condition' and i < len(row)],
                        'unit_verbatim': unit, 'unit_source': [s for _, s, _ in candidates],
                        'unit_candidates': [{'unit': u, 'source': s, 'scope': scope} for u, s, scope in candidates],
                        'source': table.source(ri, ci), 'table_id': table.id,
                        'source_file': table.source_file, 'estimate_type': table_kind(table),
                        'issues': issues, **({'uncertainty': uncertainty} if uncertainty else {})})
    _bind_uncertainties(out)
    summaries = defaultdict(list)
    for fact in out:
        if fact['statistic'] == 'estimate' and re.fullmatch(
            r'(?:population )?(?:mean|median|typical value)(?:\s*\([^)]*\))?',
            fact['column_path'], re.I):
            summaries[fact['row'], fact['label_verbatim']].append(fact)
    for competing in summaries.values():
        if len(competing) > 1:
            for fact in competing:
                fact['issues'].append('competing_summary_estimates')
    return out


def _bind_uncertainties(fs: list[dict]):
    estimates_by_row = defaultdict(list)
    for fact in fs:
        if fact['statistic'] == 'estimate':
            estimates_by_row[fact['row'], fact['label_verbatim']].append(fact)
    for other in fs:
        if other['statistic'] not in ('uncertainty', 'interval'):
            continue
        estimates = estimates_by_row[other['row'], other['label_verbatim']]
        candidates = [f for f in estimates
                      if _group(f['header_path']) == _group(other['header_path'])]
        if not candidates and not _group(other['header_path']) and len(estimates) == 1:
            candidates = estimates
        if len(candidates) != 1:
            other['issues'].append('ambiguous_uncertainty_binding' if candidates else 'unbound_uncertainty')
            continue
        estimate = candidates[0]
        if other['statistic'] == 'uncertainty':
            item = {'kind': _uncertainty_kind(other['column_path']), 'value': other['value'],
                    'source': other['source'], 'unit_verbatim': other['unit_verbatim']}
            if item['kind'] in ('RSE', 'CV'):
                item['unit_verbatim'] = '%'
            estimate.setdefault('uncertainties', []).append(item)
            estimate.setdefault('uncertainty', item)
        elif other.get('interval'):
            estimate.setdefault('intervals', []).append({'bounds': other['interval'], 'source': other['source'],
                                                        'kind': other['interval_kind']})
            if not estimate.get('interval'):
                estimate['interval'] = other['interval']
                estimate['interval_kind'] = other['interval_kind']
            elif estimate['interval'] != other['interval']:
                estimate['issues'].append('multiple_interval_summaries')
            estimate.setdefault('interval_source', []).append(other['source'])
        else:
            side = 'low' if re.search(r'\blower|\bLB\b', other['column_path'], re.I) else 'high' if re.search(r'\bupper|\bUB\b', other['column_path'], re.I) else ''
            rank = re.search(r'(\d+(?:\.\d+)?)\s*(?:st|nd|rd|th)?\s*percentile', other['column_path'], re.I)
            if not side and rank and float(rank[1]) != 50:
                side = 'low' if float(rank[1]) < 50 else 'high'      # '5th' / '95th percentile'
            if side:
                estimate.setdefault('interval_bounds', {})[side] = {'value': other['value'], 'source': other['source']}
                estimate['interval_kind'] = other['interval_kind']
            else:
                other['issues'].append('unspecified_interval_bound')
        other['bound_to'] = estimate['source']
    for estimate in fs:
        bounds = estimate.get('interval_bounds', {})
        if set(bounds) == {'low', 'high'}:
            estimate['interval'] = [bounds['low']['value'], bounds['high']['value']]
            estimate['interval_source'] = [bounds['low']['source'], bounds['high']['source']]


def quality(table: Table, *, label_score=None, parse_cell=None) -> list[str]:
    fs = facts(table, label_score=label_score, parse_cell=parse_cell)
    issues = list(table.issues)
    if not fs:
        issues.append('no_numeric_grid')
    issues += [issue for f in fs for issue in f['issues']]
    estimates = [f for f in fs if f['statistic'] == 'estimate']
    if estimates and all(not f['unit_verbatim'] for f in estimates):
        issues.append('units_need_context')
    if any(f['statistic'] == 'interval' for f in fs) and not estimates:
        issues.append('no_point_estimates')
    if len({len(row) for row in table.rows if row}) > 1:
        issues.append('ragged_grid')
    roles = [_column_role(path) for path in header_paths(table)]
    for row in table.rows[header_count(table):]:
        for ci, cell in enumerate(row):
            if (ci and ci < len(roles) and roles[ci] not in ('unit', 'description', 'condition')
                    and re.match(r'^\s*[-+−Ϫ]?\d', cell) and number(cell) is None
                    and not (parse_cell and parse_cell(cell))):
                issues.append('unparsed_numeric_cell')
    return list(dict.fromkeys(issues))


def select_representation(tables: list[Table], *, label_score=None,
                          parse_cell=None) -> tuple[Table, dict]:
    """Choose by structural support, never row count; retain alternatives/disagreements."""
    if not tables:
        raise ValueError('no table representations')
    summaries = [{'id': t.id, 'source_file': t.source_file,
                  'quality': quality(t, label_score=label_score, parse_cell=parse_cell)}
                 for t in tables]
    severe = {'no_numeric_grid', 'missing_label', 'unknown_column_role', 'conflicting_units',
              'ambiguous_uncertainty_binding', 'no_point_estimates', 'missing_unit_binding',
              'unparsed_numeric_cell', 'ambiguous_numeric_format'}
    # A representation with nothing to read (GROBID's collapsed one-row grid) can never win
    # over one that reads, however many lesser issues the readable one carries: counting
    # issues alone tied 'no_numeric_grid' with one 'unparsed_numeric_cell' and the tie went
    # to the empty TEI grid (Van_2013 lost its whole parameter table).
    unreadable = {'no_numeric_grid', 'no_point_estimates'}
    rank = lambda i: (bool(unreadable.intersection(summaries[i]['quality'])),
                      len(severe.intersection(summaries[i]['quality'])),
                      'units_need_context' in summaries[i]['quality'],
                      'ragged_grid' in summaries[i]['quality'], i)
    selected = min(range(len(tables)), key=rank)
    baseline = {(f['label_verbatim'], f['column_path']): f
                for f in facts(tables[selected], label_score=label_score, parse_cell=parse_cell)
                if f['statistic'] == 'estimate'}
    disagreements = []
    for i, table in enumerate(tables):
        if i == selected:
            continue
        for f in facts(table, label_score=label_score, parse_cell=parse_cell):
            old = baseline.get((f['label_verbatim'], f['column_path']))
            value_differs = old and old.get('value') != f.get('value')
            units_differ = (old and old.get('unit_verbatim') and f.get('unit_verbatim')
                            and _unit_key(old['unit_verbatim']) != _unit_key(f['unit_verbatim']))
            if old and f['statistic'] == 'estimate' and (value_differs or units_differ):
                disagreements.append({'selected_source': old['source'], 'alternative_source': f['source'],
                                      'selected': [old.get('value'), old.get('unit_verbatim')],
                                      'alternative': [f.get('value'), f.get('unit_verbatim')]})
    return tables[selected], {'parser_version': PARSER_VERSION, 'selected': tables[selected].id,
                             'representations': summaries, 'disagreements': disagreements}


def main(argv=None):
    """Read-only table audit/shadow comparison; never touches scholar caches."""
    import argparse
    from pathlib import Path
    from xml.etree import ElementTree as ET

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='TEI/JATS XML, cached table JSON, or Markdown')
    parser.add_argument('--table-id', help='XML figure/table-wrap id to audit')
    parser.add_argument('--compare', type=Path, help='alternate representation of the same table')
    parser.add_argument('--out', type=Path, help='write audit JSON here instead of stdout')
    args = parser.parse_args(argv)

    def load(path):
        body = path.read_text(encoding='utf-8')
        if path.suffix == '.json':
            return from_export(json.loads(body), path.stem, str(path))
        if path.suffix == '.md':
            return from_markdown(body, path.stem, str(path))
        root = ET.fromstring(body)
        local = lambda el: el.tag.rsplit('}', 1)[-1]
        containers = [el for el in root.iter() if local(el) in ('figure', 'table-wrap')]
        for container in containers:
            ident = container.get('{http://www.w3.org/XML/1998/namespace}id') or container.get('id')
            if args.table_id and ident != args.table_id:
                continue
            el = next((e for e in container.iter() if local(e) == 'table'), None)
            if el is not None:
                caption = ' '.join(''.join(e.itertext()) for e in container
                                   if local(e) in ('head', 'figDesc', 'caption'))
                note = ' '.join(''.join(e.itertext()) for e in container
                                if local(e) in ('note', 'table-wrap-foot'))
                return from_xml(el, ident or path.stem, caption, note, str(path))
        if args.table_id:
            raise ValueError(f'table {args.table_id!r} not found in {path}')
        el = next((el for el in root.iter() if local(el) == 'table'), None)
        if el is None:
            raise ValueError(f'no table in {path}')
        return from_xml(el, path.stem, source_file=str(path))

    tables = [load(args.input)]
    if args.compare:
        tables.append(load(args.compare))
    selected, decision = select_representation(tables)
    report = {**decision, 'tables': [t.snapshot() for t in tables], 'facts': facts(selected)}
    output = json.dumps(report, ensure_ascii=False, indent=2)
    if args.out:
        args.out.write_text(output + '\n', encoding='utf-8')
    else:
        print(output)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
