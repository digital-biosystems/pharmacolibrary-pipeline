"""Case-aware units; normalization is retained, never evaluated at an implicit 70 kg."""

from __future__ import annotations

import functools
import math
import re
import unicodedata


@functools.lru_cache(maxsize=1)
def registry():
    import pint

    return pint.UnitRegistry()


def expression(unit: str) -> str:
    raw = str(unit or '')
    # NFKC alone turns h⁻¹ into h−1 (handled below), but m² into m2.
    text = unicodedata.normalize('NFKC', raw).strip()
    # M is molarity, m is metres. Do this BEFORE any spelling normalization.
    text = re.sub(
        r'(?<![A-Za-z])([munpμµ]?)M(?![A-Za-z])',
        lambda m: {
            '': 'mol/L',
            'm': 'mmol/L',
            'u': 'umol/L',
            'μ': 'umol/L',
            'µ': 'umol/L',
            'n': 'nmol/L',
            'p': 'pmol/L',
        }[m[1]],
        text,
    )
    text = text.replace('μ', 'u').replace('µ', 'u').replace('−', '-').replace('–', '-')
    text = text.replace('·', '*').replace('⋅', '*').replace('×', '*')
    text = re.sub(r'\b(?:litres?|liters?)\b', 'L', text, flags=re.I)
    text = re.sub(r'\b(?:hrs?|hours?)\b', 'h', text, flags=re.I)
    text = re.sub(r'\b(?:mins?|minutes?)\b', 'min', text, flags=re.I)
    text = re.sub(r'\b(?:secs?|seconds?)\b', 's', text, flags=re.I)
    text = re.sub(r'\bml\b', 'mL', text)
    text = re.sub(r'\bl\b', 'L', text)
    text = text.replace('%', 'percent')
    text = re.sub(r'([A-Za-z]+)\s*\(\s*(-?\d+)\s*\)', r'\1**\2', text)
    text = re.sub(r'([A-Za-z]+)\s*(-\d+)\b', r'\1**\2', text)
    text = re.sub(r'([A-Za-z])\^(\-?\d+)', r'\1**\2', text)
    # Slash conventions in PK tables: L/kg·h means L/(kg*h), not (L/kg)*h.
    text = re.sub(r'/(kg|m\*\*2|m2)\s*\*\s*(h|min|s)\b', r'/\1/\2', text)
    text = re.sub(r'\bm2\b', 'm**2', text)
    text = re.sub(r'\s+per\s+', '/', text, flags=re.I)
    text = re.sub(r'/\s*(\d+(?:\.\d+)?)\s*(kg|m\*\*2)\b', r'/(\1*\2)', text)
    return text or 'dimensionless'


def quantity(value, unit: str) -> dict:
    """Keep reported units and normalized SI separately from absolute simulation values."""
    result = {
        'unit_verbatim': unit,
        'value_si': None,
        'unit_dimension': None,
        'normalization': None,
        'unit_parse': 'missing' if not unit else 'unresolved',
    }
    if not unit:
        return result
    try:
        expr = expression(unit)
        q = float(value) * registry().parse_expression(expr)
        if not math.isfinite(q.magnitude):
            return result
        si = q.to_base_units()
        normalized = bool(
            re.search(r'/\s*(?:\(?\s*)?(?:\d+\s*)?(?:kg|m\*\*2)', expr)
            or re.search(r'kg\*\*-1|m\*\*-2', expr)
            or re.search(r'/\(\d+(?:\.\d+)?\*(?:kg|m\*\*2)\)', expr)
        )
        result.update(
            unit_parse='parsed',
            unit_dimension=str(q.dimensionality),
            unit_expression=expr,
            unit_si=str(si.units),
            value_si_normalized=float(si.magnitude),
        )
        if normalized:
            ref = re.search(r'/\((\d+(?:\.\d+)?)\*(kg|m\*\*2)\)', expr)
            result['normalization'] = {
                'expression': expr,
                'reference_value': float(ref[1]) if ref else None,
                'evaluated': False,
            }
        else:
            result['value_si'] = float(si.magnitude)
    except Exception as exc:
        # Pint uses several distinct exception classes; failed parsing is data, not a crash.
        result['unit_error'] = str(exc)
    return result


def dimension(unit: str) -> str | None:
    try:
        return str(registry().parse_expression(expression(unit)).dimensionality) if unit else None
    except Exception:
        return None


def is_concentration(unit: str) -> bool:
    return dimension(unit) in ('[mass] / [length] ** 3', '[substance] / [length] ** 3')


def label_unit(label: str) -> str:
    for candidate in reversed(re.findall(r'\[([^\]]+)\]|\(([^()]+)\)', label or '')):
        text = next((s for s in candidate if s), '')
        if re.search(r'\b(?:RSE|CI|CV|SD|SE|IIV|IOV)\b', text, re.I):
            continue
        if dimension(text) is not None:
            return text
    # NONMEM table row: "CL/Fm, L/h".
    if ',' in label:
        text = label.rsplit(',', 1)[1].strip()
        if dimension(text) is not None:
            return text
    return ''
