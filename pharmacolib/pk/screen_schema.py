#!/usr/bin/env python3
"""
pk/screen_schema.py — the screens answer a SCHEMA, not a text format.

All three screens (popPK, PD, PGx) asked for flat YAML with pipe-delimited lists and read the
fields BY POSITION:

    responses:
      - <name> | <abbrev> | <unit> | <type>

which is correct only while the model writes exactly those fields in exactly that order. It
often does not. On 2026-09-23 it prefixed each line with the field name —
`- name | mean arterial pressure | MAP | mmHg` — every field landed one slot late, the record
key is built from `abbrev`, and amlodipine's Snelder_2014 was interpreted once as ::MAP and
once as ::mean_arterial_pressure: two records for one response, in 27 papers that evening.
Positional parsing cannot detect that; a field named in the answer can.

So the screen is asked for a JSON object matching a pydantic schema — grammar-constrained on
Ollama (`format=<schema>`), structured output on OpenAI/Anthropic, schema-in-prompt otherwise.
The validated object is then serialised to the SAME flat-YAML text the prompt used to ask for
and handed to the existing `_parse_*_screen` function, so every downstream consumer, cache and
fixture sees exactly the shape it saw before. The schema removes a failure mode; it does not
introduce a second parser to disagree with the first.

Any failure — a refusing backend, invalid JSON, a schema violation — returns None and the
caller falls back to the original free-text call. A screen that cannot use the schema is not a
screen that fails.

Off with `PK_SCREEN_SCHEMA=0`.
"""
from __future__ import annotations

import json
import os
import re
from typing import List

import yaml
from pydantic import BaseModel, Field

_FENCE_RE = re.compile(r"^```(?:json|yaml)?\s*|\s*```$")


def enabled() -> bool:
    return os.environ.get("PK_SCREEN_SCHEMA", "1").strip().lower() not in {"0", "false", "no", "off"}


# ── the answers, as objects ─────────────────────────────────────────────────────
class Compound(BaseModel):
    name: str = ""
    role: str = ""
    dosed: str = "unknown"
    measured: str = "unknown"
    has_parameters: str = "unknown"

    def to_line(self) -> str:
        return " | ".join([self.name, self.role, self.dosed, self.measured,
                           self.has_parameters])


class Link(BaseModel):
    from_compound: str = Field("", alias="from")
    to_compound: str = Field("", alias="to")
    relation: str = ""
    link_parameter: str = ""

    model_config = {"populate_by_name": True}

    def to_line(self) -> str:
        return " | ".join([self.from_compound, self.to_compound, self.relation,
                           self.link_parameter])


class PopPKScreen(BaseModel):
    """scholarv2.screen — is this a population-PK paper, and of what?"""
    is_poppk: str = "unknown"
    models_target_drug: str = "unknown"
    paper_class: str = "unknown"
    final_table_hint: str = "unknown"
    software: str = "unknown"
    has_control_stream: str = "unknown"
    dose_compound: str = "unknown"
    primary_analyte: str = "unknown"
    population: str = "unknown"
    age_class: str = "unknown"
    n_subjects: str = "unknown"
    condition: str = "unknown"
    species: str = "unknown"
    route: str = "unknown"
    compounds: List[Compound] = Field(default_factory=list)
    links: List[Link] = Field(default_factory=list)

    def to_flat_yaml(self) -> str:
        return _dump({k: v for k, v in self.model_dump().items()
                      if k not in ("compounds", "links")},
                     compounds=[c.to_line() for c in self.compounds],
                     links=[l.to_line() for l in self.links])


class Response(BaseModel):
    """One modelled response (biomarker). The field that broke was this one."""
    name: str = ""
    abbrev: str = ""
    unit: str = ""
    type: str = "continuous"

    def to_line(self) -> str:
        return " | ".join([self.name, self.abbrev, self.unit, self.type])


class PDScreen(BaseModel):
    """scholarpd.screen_pd — paper class, model family, driver and modelled responses."""
    is_poppd: str = "unknown"
    # the DESCRIPTIVE tier's gate: a concentration-/dose-effect analysis without a population
    # fit is admitted only when this is 'yes'. Missing from the schema from 2026-09-23 to
    # 2026-10-01, so every schema-constrained answer dropped it ('unknown') and the descriptive
    # tier admitted nothing (has_exposure_response yes: 1,821 screens before, 92 after).
    has_exposure_response: str = "unknown"
    paper_class: str = "unknown"
    model_family: str = "unknown"
    effect_direction: str = "unknown"
    effect_form: str = "unknown"
    sequential_fit: str = "unknown"
    driver_compound: str = "unknown"
    driver_unit_verbatim: str = ""
    responses: List[Response] = Field(default_factory=list)

    def to_flat_yaml(self) -> str:
        return _dump({k: v for k, v in self.model_dump().items() if k != "responses"},
                     responses=[r.to_line() for r in self.responses])


class Gene(BaseModel):
    gene: str = ""
    variants: str = ""
    mechanism: str = "unknown"
    affected_process: str = ""
    target_parameter_hint: str = ""

    def to_line(self) -> str:
        return " | ".join([self.gene, self.variants, self.mechanism,
                           self.affected_process, self.target_parameter_hint])


class PGxScreen(BaseModel):
    """scholarpgx.screen_pgx — which genes, by what mechanism, on what evidence."""
    is_pgx: str = "unknown"
    effect_basis: str = "unknown"
    guideline_ref: str = "none"
    genes: List[Gene] = Field(default_factory=list)

    def to_flat_yaml(self) -> str:
        return _dump({k: v for k, v in self.model_dump().items() if k != "genes"},
                     genes=[g.to_line() for g in self.genes])


def _dump(scalars: dict, **lists) -> str:
    """The flat YAML the existing parsers read, built from NAMED fields — which is the whole
    point: a pipe line assembled here cannot be shifted by a model that names its fields."""
    body = dict(scalars)
    for key, values in lists.items():
        body[key] = list(values)
    return yaml.safe_dump(body, allow_unicode=True, sort_keys=False, default_flow_style=False)


# ── asking ──────────────────────────────────────────────────────────────────────
_JSON_OVERRIDE = (
    "\n\nOUTPUT FORMAT OVERRIDE: ignore any instruction above to answer in YAML. Return ONLY a "
    "JSON object matching the supplied schema. Put each value in its OWN named field — never "
    "repeat a field name as a value, never pack several values into one string.")


def ask(backend, system: str, user: str, model_cls, *, label: str = "", log=None):
    """Ask *backend* for a `model_cls` and return it as the flat YAML the parsers read.

    Returns None when the schema path is unavailable or the answer does not validate — the
    caller then makes its ordinary free-text call, so this can only ever add a chance of a
    clean answer, never remove one."""
    if not enabled() or backend is None:
        return None
    try:
        raw = backend.complete_json(system, user + _JSON_OVERRIDE, model_cls.model_json_schema())
        data = json.loads(_FENCE_RE.sub("", (raw or "").strip()))
        if not isinstance(data, dict):
            raise ValueError(f"expected a JSON object, got {type(data).__name__}")
        return model_cls.model_validate(data).to_flat_yaml()
    except Exception as e:
        if log:
            log(f"[screen schema] {label or model_cls.__name__}: falling back to free text "
                f"({type(e).__name__}: {e})")
        return None
