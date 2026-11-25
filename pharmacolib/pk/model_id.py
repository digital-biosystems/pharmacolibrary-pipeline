"""The canonical model identifier, shared by everything that names a model.

One record becomes a Modelica class and file, a MATLAB function, an SBML id, a docs page, a
download bundle and a directory. All of them must agree on its name, because that name is the
only thing joining them: the record page finds the engineer's deviation report and the
downloadable bundles purely by matching this string.

It lived in engineer_agent, and docs/build.py grew a second, independent derivation of the
same thing. They drifted — for a population-split record the engineer wrote
`Clopidogrel_Grafeneder2024_hdp` while the docs page called itself
`Clopidogrel_Grafeneder2024hdp_hdp` (the docs builder treats the interpret key
`Grafeneder_2024::hdp` as a paper stem, so the population fell into the author-year token).
Only 9 of 151 emitted records matched their page, so the deviation report silently vanished
from the rest. Hence one definition, here, imported by both.
"""
from __future__ import annotations

import re


def camel(s: str) -> str:
    """CamelCase Modelica identifier; prepend 'D_' if it would start with a digit."""
    ident = "".join(part.capitalize() for part in re.findall(r"[A-Za-z0-9]+", s or ""))
    if ident and ident[0].isdigit():
        ident = "D_" + ident
    return ident


def population_slug(s: str) -> str:
    """Filesystem-safe slug for a population label (no drug_ prefix)."""
    return re.sub(r"[^a-z0-9]+", "_", (s or "").strip().lower()).strip("_") or "unknown"


def stem_author_year(stem: str) -> str:
    """Compact 'AuthorYear' token from a source-paper stem, e.g. 'Van_2013' -> 'Van2013',
    'Villapalos-García_2023_2' -> 'VillapalosGarca2023v2'. Falls back to the sanitized
    stem when no author+year is found."""
    m = re.match(r"([A-Za-z][A-Za-z0-9\-']*?)[_\s]*(\d{4})(?:_(\d+))?", stem or "")
    if m:
        author = re.sub(r"[^A-Za-z0-9]", "", m.group(1))
        ay = f"{author}{m.group(2)}"
        return ay + (f"v{m.group(3)}" if m.group(3) else "")
    return re.sub(r"[^A-Za-z0-9]", "", stem or "") or "src"


def pk_model_id(drug: str, stem: str, population: str, *, cap: int = 60) -> str:
    """'{DrugPascal}_{AuthorYear}_{PopulationSlug}', e.g.
    'Tolvaptan_Van2013_chf_nyha_class_1_or_2'. Valid as an identifier everywhere (starts with
    a letter, [A-Za-z0-9_]); capped to *cap* chars (MATLAB's 63-char function-name limit).

    *stem* may arrive as the interpret key '{stem}::{population}' — the population is taken
    from the *population* argument, so the suffix is stripped rather than folded into the
    author-year token.
    """
    stem = str(stem or "").split("::", 1)[0]
    ident = f"{camel(drug)}_{stem_author_year(stem)}_{population_slug(population)}"
    return ident[:cap].rstrip("_") or camel(drug)
