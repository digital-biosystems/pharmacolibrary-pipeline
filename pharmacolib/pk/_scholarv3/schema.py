"""Typed model instances and source bindings returned by the v3 reader."""

from __future__ import annotations

from typing import Literal
from pydantic import BaseModel, ConfigDict, Field, model_validator


class Strict(BaseModel):
    model_config = ConfigDict(extra='forbid')


class Compound(Strict):
    name: str
    role: Literal['parent', 'metabolite', 'coadministered', 'biomarker', 'other']
    aliases: list[str] = Field(default_factory=list)
    parent: str = ''
    evidence_id: str = ''
    quote: str = ''


class Binding(Strict):
    table_id: str
    # Coordinates are zero-based in the supplied inventory, including header rows.
    rows: list[int] = Field(default_factory=list)
    columns: list[int] = Field(default_factory=list)
    analyte: str = ''
    route: str = ''
    response: str = ''
    gene: str = ''
    analysis: str = ''
    parameter_label: str = ''
    evidence_id: str = ''
    quote: str = ''


class Claim(Strict):
    evidence_id: str
    quote: str
    label: str
    value: str = ''
    unit: str = ''
    equation: str = ''
    analyte: str = ''
    route: str = ''
    role: Literal['structural', 'covariate', 'equation', 'random_effect', 'validation'] = (
        'structural'
    )
    target: str = ''
    reference: str = ''
    unit_evidence_id: str = ''
    unit_quote: str = ''
    definition_evidence_id: str = ''
    definition_quote: str = ''


class ModelSpec(Strict):
    domain: Literal['pk', 'pd', 'pgx']
    analysis: str = ''
    population: str = ''
    estimate_type: Literal[
        'fitted_population',
        'individual_fit',
        'NCA',
        'summary',
        'secondary',
        'assay',
        'reported_theta',
        'activity_score',
        'observed_exposure',
        'simulated_exposure',
        'association',
        'safety',
    ]
    analyte: str
    species: str = 'unknown'
    system: Literal['clinical', 'animal', 'isolated_organ', 'cell_assay', 'unknown'] = 'unknown'
    route: str = ''
    formulation: str = ''
    family: str = 'unknown'
    response: str = ''
    response_unit: str = ''
    gene: str = ''
    variant: str = ''
    mechanism: Literal[
        'metabolism', 'transport', 'formation', 'target', 'safety_allele', 'unknown'
    ] = 'unknown'
    applies_to: Literal['pk', 'pd', 'none'] = 'pk'
    target: str = ''
    reference: str = ''
    effect_form: str = 'unknown'
    effect_direction: str = 'unknown'
    driver_kind: Literal[
        'measured_concentration',
        'assay_concentration',
        'dose',
        'dose_rate',
        'predicted_concentration',
        'none',
    ] = 'none'
    driver_unit: str = ''
    driver_model: str = ''
    driver_citation: str = ''
    driver_evidence_id: str = ''
    driver_quote: str = ''
    reference_weight_kg: float | None = None
    context_evidence_id: str = ''
    context_quote: str = ''
    reference_evidence_id: str = ''
    reference_quote: str = ''
    control_run_id: str = ''
    bindings: list[Binding] = Field(default_factory=list)
    claims: list[Claim] = Field(default_factory=list)


class Profile(Strict):
    relevant: bool
    reason: str
    evidence_ids: list[str] = Field(default_factory=list)
    paper_type: str = 'unknown'
    compounds: list[Compound] = Field(default_factory=list)
    models: list[ModelSpec] = Field(default_factory=list)
    missing_evidence: list[Literal['full_text', 'supplement', 'table', 'definition']] = Field(
        default_factory=list
    )
    cited_primary_dois: list[str] = Field(default_factory=list)

