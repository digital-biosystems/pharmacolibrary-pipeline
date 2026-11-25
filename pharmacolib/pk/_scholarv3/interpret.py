"""Build paper-owned model instances from verified spans and table cells."""

from __future__ import annotations

import re

from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk import scholarpd as pd
from .evidence import Inventory, digest, fold_quote, quote_support, supported_quote
from .schema import ModelSpec, Profile
from .tables import facts, table_kind
from .units import label_unit, quantity


def slug(value: str) -> str:
    return re.sub(r'[^a-z0-9]+', '_', str(value).lower()).strip('_')


def compound_names(profile: Profile, drug: str, aliases: list[str], inv: Inventory) -> set[str]:
    """Only evidence-supported parent/metabolite relations extend the drug identity set."""
    names = {slug(n) for n in [drug, *aliases] if n}
    changed = True
    while changed:
        changed = False
        for c in profile.compounds:
            cs = {slug(c.name), *(slug(a) for a in c.aliases)}
            if (
                cs & names or (c.role == 'metabolite' and slug(c.parent) in names)
            ) and supported_quote(inv, c.evidence_id, c.quote):
                before = len(names)
                names.update(cs)
                changed |= len(names) > before
    return names


def _analyte(label: str, description: str, fallback: str, profile: Profile) -> str:
    s = ' ' + label + ' ' + description + ' '
    # Longest matching compound wins (morphine-3-glucuronide before morphine).
    choices = []
    for c in profile.compounds:
        for alias in [c.name, *c.aliases]:
            if alias and re.search(r'(?<![A-Za-z])' + re.escape(alias) + r'(?![A-Za-z])', s, re.I):
                choices.append((len(alias), c.name))
    return max(choices)[1] if choices else fallback



_ANIMAL_WORDS = re.compile(
    r'\b(rat|rats|mouse|mice|dog|dogs|beagle|rabbit|monkey|macaque|pig|piglet|sheep|'
    r'bovine|murine|in vitro|hepatocyte|microsom|cell line|caco-2|hek293)\b', re.I)
_HUMAN_WORDS = re.compile(
    r'\b(patient|patients|subject|subjects|volunteer|volunteers|healthy adult|neonate|'
    r'neonates|infant|infants|child|children|paediatric|pediatric|pregnan|human|men|women)\b',
    re.I)
_CLINICAL_TYPES = {
    'fitted_population', 'individual_fit', 'NCA', 'reported_theta', 'observed_exposure',
    'simulated_exposure',
}


def _infer_context(spec, inv: Inventory, params: list) -> tuple[str, str, str]:
    """(species, system, inferred) — inferred names what was filled in, '' when the model said.

    Only the unambiguous case is inferred: a fitted population / NCA / θ record whose
    population text and evidence mention people and nothing animal or in-vitro. Everything
    else keeps 'unknown', which still routes to review."""
    species, system = spec.species or 'unknown', spec.system or 'unknown'
    if species not in ('', 'unknown') and system not in ('', 'unknown'):
        return species, system, ''
    blob = ' '.join(str(x) for x in (
        spec.population, spec.context_quote, spec.analysis, spec.formulation,
        getattr(inv, 'title', '') or '',
    ) if x)
    if _ANIMAL_WORDS.search(blob):
        return species, system, ''
    human_signal = bool(_HUMAN_WORDS.search(blob))
    if not human_signal or spec.estimate_type not in _CLINICAL_TYPES:
        return species, system, ''
    what = []
    if species in ('', 'unknown'):
        species, _ = 'human', what.append('species')
    if system in ('', 'unknown'):
        system, _ = 'clinical', what.append('system')
    return species, system, 'inferred:' + ','.join(what)

def _non_parameter_volume(label: str, description: str) -> bool:
    """Dimension alone cannot turn a methods reagent/sample volume into distribution PK."""
    return bool(
        re.search(
            r'(?:transfer|dispens|pipett|aliquot|sample|injection|reaction|well|buffer)'
            r'.{0,35}\bvolume\b|\bvolume\b.{0,35}(?:per pin|per well|reagent|aliquot)',
            label + ' ' + description,
            re.I,
        )
    )


def _route(label: str, default: str) -> str:
    for pattern, route in [
        (r'\boral\b|(?:ka|k a|t lag|tlag|f)[ _]*po\b', 'oral'),
        (r'\bsubcutaneous\b|(?:ka|k a|t lag|tlag|f)[ _]*sc\b', 'subcutaneous'),
        (r'\bintravenous\b|\biv\b', 'intravenous'),
    ]:
        if re.search(pattern, label, re.I):
            return route
    return default


def _parameter(label: str, description: str, role: str, unit: str, domain: str) -> dict:
    """Reuse ontology vocabulary, with semantic labels and compartment identity preserved."""
    clean = label.strip()
    low = re.sub(r'\s+', '', clean).lower()
    if role in ('covariate', 'equation'):
        return v2._mk_link(v2.EQVAR_ID, 'v3_equation_term', 1.0, v2._load_ontology())
    # Explicit route suffixes are identity axes, not new parameter types.
    if re.fullmatch(r'(?:k[a ]*a|ka)[_, ]*(?:po|sc|oral)', clean, re.I):
        clean = 'ka'
    if re.match(r'^t\s*lag', clean, re.I):
        clean = 'Tlag'
    if re.fullmatch(r'F[ _,]*(?:oral|sc|po|cod)', clean, re.I):
        clean = 'F'
    if re.fullmatch(r'Q\s*[12]', clean, re.I):
        clean = 'Q'
    if re.match(r'^CL\w+$', clean) and description:
        clean = 'CL'
    if re.match(r'^Vc[, _]', clean, re.I):
        clean = 'Vc'
    if re.match(r'^ka[, _]', clean, re.I):
        clean = 'ka'
    if re.match(r'^f(?:mor|m3g)$', low):
        clean = 'fm'
    if '=' in clean:
        clean = clean.split('=', 1)[0]
    if re.search(r'activity score.*scal|covariate|coefficient', description, re.I):
        return v2._mk_link(v2.EQVAR_ID, 'v3_equation_term', 1.0, v2._load_ontology())
    linked = v2.link_parameter(clean, 'pd' if domain == 'pd' else 'structural', unit, None)
    if linked.get('parameter_id') == v2.NIL_ID and description:
        linked = v2.link_parameter(
            description, 'pd' if domain == 'pd' else 'structural', unit, None
        )
    return linked


def _edge(label: str) -> str:
    match = re.match(r'\s*Q\s*([12])(?:\b|/)', label, re.I)
    return f'central-peripheral{match[1]}' if match else ''


def _compartment(label: str) -> str:
    match = re.match(r'\s*V\s*([123])(?:\b|/)', label, re.I)
    return {'1': 'central', '2': 'peripheral1', '3': 'peripheral2'}[match[1]] if match else ''


def selected_facts(
    spec: ModelSpec, inv: Inventory, profile: Profile
) -> tuple[list[dict], list[str]]:
    out, issues = [], []
    for binding in spec.bindings:
        table = inv.tables.get(binding.table_id)
        if table is None:
            issues.append('unknown_table:' + binding.table_id)
            continue
        kind = table_kind(table)
        if spec.estimate_type in ('fitted_population', 'individual_fit') and kind == 'NCA':
            issues.append('NCA_table_cannot_supply_fitted_parameters:' + table.id)
            continue
        fs = facts(table)
        # A PK table containing several estimator/population columns must be scoped explicitly.
        estimate_columns = {f['column'] for f in fs if f['statistic'] == 'estimate'}
        if spec.domain == 'pk' and len(estimate_columns) > 1 and not binding.columns:
            issues.append('unbound_analysis_columns:' + table.id)
        if (
            spec.domain == 'pd'
            and len(estimate_columns) > 1
            and not (binding.rows and binding.columns)
        ):
            issues.append('unbound_assay_conditions:' + table.id)
        for f in fs:
            if binding.rows and f['row'] not in binding.rows:
                continue
            if binding.columns and f['column'] not in binding.columns:
                continue
            issues.extend(f'table_structure:{table.id}:{issue}' for issue in f.get('issues', []))
            if 'missing_label' in f.get('issues', []) or 'conflicting_units' in f.get('issues', []):
                continue
            if f['statistic'] != 'estimate' or f.get('value') is None:
                continue
            if f['role'] == 'random_effect':
                continue
            # A per-gene row-group is authoritative over a paper-wide model proposal.
            if spec.domain == 'pgx' and f['gene'] and f['gene'] != (binding.gene or spec.gene):
                continue
            label = f['label_verbatim']
            if spec.domain == 'pk' and _non_parameter_volume(label, f['description']):
                issues.append('non_parameter_experimental_volume:' + label)
                continue
            section = f['section'].lower()
            if spec.domain == 'pk' and re.search(r'pk\s*/?\s*pd model|pharmacodynamic', section):
                continue
            if spec.domain == 'pd' and section.strip() == 'pk model':
                continue
            fact = {
                **f,
                'analyte': _analyte(
                    label, f['description'], binding.analyte or spec.analyte, profile
                ),
                'route': _route(label, binding.route or spec.route),
                'response': binding.response or spec.response,
                'gene': f['gene'] or binding.gene or spec.gene,
                'analysis': binding.analysis or spec.analysis,
                'evidence_id': f['source'],
                'quote': inv.source_text(f['source']),
            }
            if binding.parameter_label:
                # The label is verified against the CELL the binding points at, not only
                # against a prose quote the model re-typed: the fact already localises the
                # number (column_path / source region), and the printed column header is the
                # label. Requiring the label to be a literal substring of a free-text quote
                # rejected correct rows wholesale ("CL/F (L/h/70 kg)" vs a quote listing
                # "CL/F, V/F, Ka, …"), which is what blocked 115 bindings in the 2026-09-22
                # qwen3.8 run.
                cell_text = ' '.join(
                    str(x) for x in (f.get('column_path'), f.get('description'),
                                     inv.source_text(f['source']))
                    if x
                )
                label_in_cell = fold_quote(binding.parameter_label) in fold_quote(cell_text)
                if not (
                    supported_quote(inv, binding.evidence_id, binding.quote)
                    or label_in_cell
                ) or not (
                    fold_quote(binding.parameter_label) in fold_quote(binding.quote)
                    or label_in_cell
                ):
                    issues.append('unsupported_parameter_label:' + binding.parameter_label)
                else:
                    fact['label_verbatim'] = binding.parameter_label
                    fact['parameter_definition'] = {
                        'evidence_id': binding.evidence_id,
                        'quote': binding.quote,
                    }
            # Assay tables often put the quantity in the caption, with time on rows and
            # cell lines on columns. Preserve both axes without renaming time into IC50.
            if spec.domain == 'pd' and re.fullmatch(r'\d+(?:\.\d+)?', label):
                metric = re.search(r'\b(?:IC\s*50|EC\s*50|Emax)\b', table.caption, re.I)
                if metric:
                    fact['condition_row'] = label
                    fact['label_verbatim'] = re.sub(r'\s+', '', metric[0])
                    fact['unit_verbatim'] = fact['unit_verbatim'] or label_unit(
                        table.caption + ' ' + table.note
                    )
                    fact['parameter_definition'] = {'evidence_id': table.id, 'quote': table.caption}
            # Explicit theta assignment in an estimate cell labels the coefficient itself.
            assignment = re.match(r'\s*([^=]+)=', str(f.get('printed', '')))
            if assignment:
                sym = assignment[1].strip()
                if re.search(r'gender|genotype|SCR|theta|θ', sym, re.I):
                    fact['symbol'] = sym
                    if not re.search(r'V/F|CL/F|baseline', sym, re.I):
                        fact['role'] = 'covariate'
                        fact['label_verbatim'] = sym
            if re.search(
                r'covariate|coefficient|activity score.*scal', label + ' ' + f['description'], re.I
            ):
                fact['role'] = 'covariate'
            if spec.domain == 'pgx':
                fact['phenotype'] = label
                fact['metric'] = f['column_path']
                if spec.estimate_type == 'reported_theta':
                    fact['role'] = 'covariate'
                    fact['target'] = spec.target
                if spec.estimate_type in ('observed_exposure', 'simulated_exposure'):
                    fact['label_verbatim'] = f['column_path']
            out.append(fact)
    for claim in spec.claims:
        if spec.domain == 'pk' and _non_parameter_volume(claim.label, claim.quote):
            issues.append('non_parameter_experimental_volume:' + claim.label)
            continue
        if (
            claim.evidence_id.startswith('supplement:')
            and ':final:theta' not in claim.evidence_id
            and claim.value
            and claim.role not in ('equation', 'validation')
        ):
            issues.append('code_value_not_explicit_final_estimate:' + claim.label)
            continue
        if not supported_quote(inv, claim.evidence_id, claim.quote):
            issues.append('unsupported_quote:' + claim.evidence_id)
            continue
        # A numeric occurrence alone does not support its semantic label. Permit a separate
        # definition span, e.g. a THETA binding, but require it to exist in this paper.
        norm = lambda s: re.sub(r'[^a-z0-9]+', '', str(s).lower())
        label_supported = (norm(claim.label) in norm(claim.quote)
                           or fold_quote(claim.label) in fold_quote(claim.quote))
        if not label_supported:
            aliases = {
                'cl': r'\bclearance\b',
                'v': r'\bvolume\b',
                'v1': r'\bcentral volume\b',
                'vc': r'\bcentral volume\b',
                'ka': r'\babsorption rate\b',
                'kfm': r'\bformation rate\b',
            }
            pattern = aliases.get(norm(claim.label))
            label_supported = bool(pattern and re.search(pattern, claim.quote, re.I))
        definition_supported = supported_quote(
            inv, claim.definition_evidence_id, claim.definition_quote
        )
        if not label_supported and not definition_supported:
            issues.append('unsupported_parameter_meaning:' + claim.label)
            continue
        if claim.value and not re.search(
            r'(?<![\d.])' + re.escape(fold_quote(claim.value)) + r'(?![\d.])',
            fold_quote(claim.quote),
        ):
            issues.append('unsupported_value:' + claim.label)
            continue
        if (
            claim.unit
            and fold_quote(claim.unit) not in fold_quote(claim.quote)
            and not (
                supported_quote(inv, claim.unit_evidence_id, claim.unit_quote)
                and fold_quote(claim.unit) in fold_quote(claim.unit_quote)
            )
        ):
            issues.append('unsupported_unit:' + claim.label)
            continue
        if ':final:theta' in claim.evidence_id and not supported_quote(
            inv, claim.definition_evidence_id, claim.definition_quote
        ):
            issues.append('unbound_final_theta:' + claim.label)
            continue
        if claim.equation and re.sub(r'\s+', '', claim.equation) not in re.sub(
            r'\s+', '', claim.quote
        ):
            issues.append('unsupported_equation:' + claim.label)
            continue
        out.append(
            {
                'label_verbatim': claim.label,
                'value': claim.value or None,
                'equation': claim.equation,
                'unit_verbatim': claim.unit,
                'role': (
                    'covariate'
                    if spec.domain == 'pgx' and spec.estimate_type == 'reported_theta'
                    else claim.role
                ),
                'analyte': claim.analyte or spec.analyte,
                'route': claim.route or spec.route,
                'source': claim.evidence_id,
                'evidence_id': claim.evidence_id,
                'quote': claim.quote,
                'target': claim.target,
                'reference': claim.reference,
                'gene': spec.gene,
                'response': spec.response,
                'analysis': spec.analysis,
                'description': '',
                'unit_source': [claim.unit_evidence_id] if claim.unit_evidence_id else [],
                'parameter_definition': {
                    'evidence_id': claim.definition_evidence_id,
                    'quote': claim.definition_quote,
                },
            }
        )
    return out, issues


def parameter(f: dict, spec: ModelSpec, inv: Inventory) -> dict:
    label = f['label_verbatim']
    unit = f.get('unit_verbatim') or label_unit(label)
    linked = _parameter(
        label, f.get('description', ''), f.get('role', 'structural'), unit, spec.domain
    )
    pid = linked.get('parameter_id', v2.NIL_ID)
    ident = {
        'analysis': f.get('analysis') or spec.analysis,
        'population': spec.population,
        'analyte': f.get('analyte') or spec.analyte,
        'route': f.get('route') or spec.route,
        'formulation': spec.formulation,
        'compartment': _compartment(label),
        'edge': _edge(label),
        'parameter_id': pid,
        'symbol': (f.get('symbol') or label) if pid == v2.EQVAR_ID else '',
        'response': f.get('response') or spec.response,
        'gene': f.get('gene') or spec.gene,
        'condition_row': f.get('condition_row', ''),
        'condition_column': f.get('column_path', '') if spec.estimate_type == 'assay' else '',
    }
    entry = {
        **linked,
        'label_verbatim': label,
        'name': linked.get('parameter_name'),
        'value': f.get('value'),
        'value_kind': 'equation' if f.get('equation') else 'scalar',
        'equation': f.get('equation'),
        'symbol': slug(f.get('symbol') or label) if pid == v2.EQVAR_ID else None,
        'compound': ident['analyte'],
        'role': f.get('role', 'structural'),
        'identity': ident,
        'fact_id': digest([inv.paper_id, ident, f['source']])[:20],
        'source': [f['source']],
        'evidence': {
            'paper_id': inv.paper_id,
            'region': f['source'],
            'quote': f.get('quote', ''),
            'source_file': f.get('source_file'),
            'unit_sources': f.get('unit_source', []),
            'header_path': f.get('header_path', []),
            'label_source': f.get('label_source'),
            'unit_candidates': f.get('unit_candidates', []),
            'interval_sources': f.get('interval_source', []),
            'conditions': f.get('conditions', []),
        },
        'uncertainty': f.get('uncertainty'),
        'uncertainties': f.get('uncertainties', []),
        'interval': f.get('interval'),
        'interval_kind': f.get('interval_kind'),
        'intervals': f.get('intervals', []),
        'fixed': f.get('fixed', False),
        'column_path': f.get('column_path', ''),
        'target': f.get('target', ''),
        'reference': f.get('reference', ''),
        'parameter_definition': f.get('parameter_definition'),
    }
    entry.update(quantity(f.get('value'), unit))
    unc = f.get('uncertainty') or {}
    entry['rse_percent'] = unc.get('value') if unc.get('kind') == 'RSE' else None
    return entry


def _topology(params: list[dict], spec: ModelSpec) -> str:
    analytes = {
        p['compound'] for p in params if p.get('parameter_id') not in (v2.NIL_ID, v2.EQVAR_ID)
    }
    if len(analytes) > 1:
        return 'parent_metabolite'
    compartments = {p['identity']['compartment'] for p in params if p['identity']['compartment']}
    if 'peripheral2' in compartments:
        return '3C'
    if 'peripheral1' in compartments:
        return '2C'
    if re.search(r'nonlinear|michaelis|tmdd|pbpk', spec.family, re.I):
        return 'manual_model_class'
    if re.search(r'3[- ]?c|three', spec.family, re.I):
        return '3C'
    if re.search(r'2[- ]?c|two', spec.family, re.I):
        return '2C'
    return '1C' if params else 'unknown'


def build_records(drug: str, aliases: list[str], inv: Inventory, profile: Profile) -> dict:
    names = compound_names(profile, drug, aliases, inv)
    records = {d: {} for d in ('pk', 'pd', 'pgx')}
    observations = []
    secondary = []
    conflicts = []
    for mi, spec in enumerate(profile.models):
        if re.search(r'\breview\b|meta.analysis', profile.paper_type, re.I):
            spec = spec.model_copy(update={'estimate_type': 'secondary'})
        fs, issues = selected_facts(spec, inv, profile)
        off_target = slug(spec.analyte) not in names
        if off_target:
            issues.append('analyte_not_target_or_supported_metabolite')
        if any(slug(f.get('analyte', '')) not in names for f in fs):
            issues.append('fact_analyte_not_target_or_supported_metabolite')
        params = [parameter(f, spec, inv) for f in fs]
        # Keep all distinct instance axes. Conflicting estimates remain explicit candidates.
        seen = {}
        unique = []
        for p in params:
            key = digest(p['identity'])
            if key in seen:
                prev = seen[key]
                if (prev['value'], prev['unit_verbatim'], prev.get('equation')) == (
                    p['value'],
                    p['unit_verbatim'],
                    p.get('equation'),
                ):
                    prev['source'] = sorted(set(prev['source'] + p['source']))
                    continue
                issues.append('conflicting_estimates:' + p['label_verbatim'])
                conflicts.append(
                    {'domain': spec.domain, 'identity': p['identity'], 'candidates': [prev, p]}
                )
            else:
                seen[key] = p
            unique.append(p)
        params = unique
        # Observations and secondary evidence have their own identity; never fill another model.
        is_obs = spec.estimate_type in (
            'NCA',
            'summary',
            'observed_exposure',
            'simulated_exposure',
            'assay',
        )
        # (6) A popPK/PD table paper often never spells out "healthy adults, clinical study"
        # in a quotable sentence, and the model then leaves species/system 'unknown' — which
        # failed study_context on 114 of 116 records in the 2026-09-22 qwen3.8 run. Infer the
        # obvious case deterministically and SAY it was inferred; an explicit animal/assay
        # signal always wins over the default.
        species, system, inferred = _infer_context(spec, inv, params)
        rec = {
            'stem': inv.stem,
            'paper_id': inv.paper_id,
            'domain': spec.domain,
            'model_id': f'model_{mi+1}',
            'analysis': spec.analysis,
            'population': spec.population,
            'species': species,
            'system': system,
            'context_inferred': inferred,
            'route': spec.route,
            'formulation': spec.formulation,
            'estimate_type': spec.estimate_type,
            'measured_compound': spec.analyte,
            'control_run_id': spec.control_run_id,
            'compound': spec.analyte,
            'parameters': params,
            'interpretation_flags': issues,
            'identity_supported': not off_target,
            'status': 'needs_review' if issues else 'extracted',
            'context_evidence': {
                'id': spec.context_evidence_id,
                'quote': spec.context_quote,
                'supported': (quote_support(inv, spec.context_evidence_id, spec.context_quote)[0]
                              or bool(inferred)),
                'match': quote_support(inv, spec.context_evidence_id, spec.context_quote)[1],
                'inferred': inferred,
            },
            'study_population': {
                'label': spec.population,
                'species': species,
                'reference_weight_kg': spec.reference_weight_kg,
            },
            'provenance': {
                'method': 'scholarv3',
                'source': inv.source_format,
                'paper_id': inv.paper_id,
                'evidence_sha256': inv.fingerprint(),
            },
            'cross_check': {'reliability': 'unchecked'},
            'links': [],
        }
        if spec.estimate_type == 'secondary':
            rec['status'] = (
                'rejected' if off_target else 'needs_review' if issues else 'evidence_only'
            )
            secondary.append(rec)
            continue
        if spec.domain == 'pk' and is_obs:
            rec['status'] = (
                'rejected' if off_target else 'needs_review' if issues else 'evidence_only'
            )
            observations.append(rec)
            continue
        if spec.domain == 'pk':
            rec['topology_template'] = _topology(params, spec)
            rec['model_class'] = spec.family
            rec['equations'] = [
                {'label': p['label_verbatim'], 'equation': p.get('equation'), 'source': p['source']}
                for p in params
                if p.get('equation')
            ]
            rec['parameterization'] = (
                'mixed'
                if any('/F' in p['label_verbatim'] for p in params)
                and any(p['label_verbatim'] in ('CL', 'Vc') for p in params)
                else (
                    'apparent'
                    if any('/F' in p['label_verbatim'] for p in params)
                    else 'mechanistic'
                )
            )
            rec['links'] = [
                {'from': c.parent, 'to': c.name, 'relation': 'metabolism'}
                for c in profile.compounds
                if c.role == 'metabolite' and slug(c.name) in names
            ]
            label = slug(spec.analysis or spec.population) or f'model_{mi+1}'
        elif spec.domain == 'pd':
            rec.update(
                response={
                    'name': spec.response,
                    'abbrev': slug(spec.response),
                    'unit_verbatim': spec.response_unit,
                    **pd.link_biomarker(spec.response, spec.response, spec.response_unit),
                },
                response_abbrev=slug(spec.response),
                model_family=spec.family,
                effect_form=spec.effect_form,
                effect_direction=spec.effect_direction,
                pd_tier=(
                    'assay'
                    if spec.estimate_type == 'assay'
                    else (
                        'population' if spec.estimate_type == 'fitted_population' else 'descriptive'
                    )
                ),
                driver={
                    'kind': (
                        'conc_no_pk'
                        if spec.driver_kind in ('assay_concentration', 'measured_concentration')
                        else (
                            'dose_only'
                            if spec.driver_kind in ('dose', 'dose_rate')
                            else 'not_resolved'
                        )
                    ),
                    'experimental_kind': spec.driver_kind,
                    'driver_compound': spec.analyte,
                    'driver_unit_verbatim': spec.driver_unit,
                    'pk_stem': None,
                },
                driver_claim={
                    'model': spec.driver_model,
                    'citation': spec.driver_citation,
                    'evidence_id': spec.driver_evidence_id,
                    'quote': spec.driver_quote,
                },
            )
            label = (
                slug(spec.response + ' ' + spec.analysis + ' ' + spec.population)
                or f'response_{mi+1}'
            )
        else:
            rec.update(
                gene=spec.gene,
                variant=spec.variant,
                target_parameter_hint=spec.target,
                reference_category=spec.reference or None,
                form=spec.effect_form,
                evidence_type=spec.estimate_type,
                theta={},
                quantitative=bool(params),
                applies_to=spec.applies_to,
                mechanism=spec.mechanism,
                attachment_resolved=False,
                exposure_inverted=False,
                observations=[],
                activity_score_function=[],
            )
            rec['reference_evidence'] = {
                'id': spec.reference_evidence_id,
                'quote': spec.reference_quote,
                'supported': supported_quote(inv, spec.reference_evidence_id, spec.reference_quote)
                and bool(spec.reference)
                and spec.reference in spec.reference_quote,
            }
            if spec.estimate_type in ('observed_exposure', 'simulated_exposure'):
                rec['observations'] = [{**f, 'origin': spec.estimate_type} for f in fs]
                rec['parameters'] = []
            elif spec.estimate_type == 'activity_score':
                rec['activity_score_function'] = params
            elif spec.estimate_type == 'reported_theta':
                for f in fs:
                    category = f.get('phenotype') or f.get('label_verbatim')
                    if category in rec['theta']:
                        issues.append('duplicate_phenotype:' + category)
                    rec['theta'][category] = f.get('value')
                target = v2.link_parameter(spec.target, 'structural', '', None)
                rec['target_parameter_id'] = target.get('parameter_id')
                rec['target_parameter_name'] = target.get('parameter_name')
            if spec.estimate_type == 'safety':
                rec.update(
                    mechanism='safety_allele',
                    applies_to='none',
                    theta=None,
                    safety_flags=[{'gene': spec.gene, 'variant': spec.variant}],
                    quantitative=False,
                )
            label = (
                spec.gene
                + '::'
                + str(rec.get('target_parameter_id') or slug(spec.target) or spec.estimate_type)
            )
            if spec.variant or spec.analysis:
                label += '::' + slug(spec.variant + ' ' + spec.analysis)
        key = f'{inv.stem}::{label}'
        if key in records[spec.domain]:
            key += f'::{mi+1}'
        records[spec.domain][key] = rec
    # Match established single-PK-record key convention; full instance identity remains inside.
    if len(records['pk']) == 1:
        records['pk'] = {inv.stem: next(iter(records['pk'].values()))}
    # The same cell cannot be independently owned by several incompatible PD responses.
    # Exact duplicate model proposals are aliases; merge their supporting citations only.
    aliases = {}
    owners = {}
    for key, rec in list(records['pd'].items()):
        bio = rec['response'].get('biomarker_id')
        response = bio if bio and bio not in ('NIL', 'Q100') else slug(rec['response']['name'])
        signature = digest(
            [
                response,
                rec['analysis'],
                rec['population'],
                rec['species'],
                rec['system'],
                [(p['identity'], p['value'], p['source']) for p in rec['parameters']],
            ]
        )
        if signature in aliases:
            records['pd'][aliases[signature]].setdefault('response_aliases', []).append(
                rec['response']['name']
            )
            del records['pd'][key]
            continue
        aliases[signature] = key
        for p in rec['parameters']:
            for source in p['source']:
                prior = owners.get(source)
                if prior and prior[1] != response:
                    for owner in (rec, records['pd'][prior[0]]):
                        flag = 'source_bound_to_incompatible_responses:' + source
                        if flag not in owner['interpretation_flags']:
                            owner['interpretation_flags'].append(flag)
                else:
                    owners[source] = (key, response)
    return {
        'records': records,
        'observations': observations,
        'secondary': secondary,
        'conflicts': conflicts,
    }


def resolve_drivers(records: dict, inv: Inventory, other_pk: dict | None = None):
    """Only a supported model-use claim can turn measured/assay exposure into a PK driver."""
    for rec in records['pd'].values():
        drv = rec['driver']
        claim = rec['driver_claim']
        if drv['experimental_kind'] != 'predicted_concentration':
            continue
        if not supported_quote(inv, claim['evidence_id'], claim['quote']):
            rec['interpretation_flags'].append('unsupported_driver_model_use')
            continue
        candidates = records['pk']
        if claim['citation']:
            citation = inv.citations.get(claim['citation'])
            if not citation:
                rec['interpretation_flags'].append('unverified_driver_citation')
                continue
            if claim['citation'] not in inv.reference_links.get(claim['evidence_id'], []):
                rec['interpretation_flags'].append('citation_not_in_model_use_span')
                continue
            candidates = {
                k: v
                for k, v in (other_pk or {}).items()
                if v.get('paper_id') in (citation.get('doi'), citation.get('pmid'))
            }
        candidates = {
            k: v
            for k, v in candidates.items()
            if v.get('model_id') == claim['model']
            and v.get('measured_compound') == drv['driver_compound']
            and v.get('species') == rec.get('species')
            and v.get('population') == rec.get('population')
            and v.get('status') == 'extracted'
        }
        if len(candidates) != 1:
            rec['interpretation_flags'].append('ambiguous_or_incompatible_driver')
            continue
        key = next(iter(candidates))
        drv.update(
            kind='cited_pk' if claim['citation'] else 'pk_record',
            pk_stem=key,
            resolved_via='verified_model_use',
            citation=claim['citation'],
        )


def resolve_pgx(records: dict) -> None:
    """Attach only a same-paper, same-analyte, same-population fitted effect."""
    for rec in records['pgx'].values():
        if rec['evidence_type'] not in ('reported_theta', 'activity_score'):
            continue
        pid = rec.get('target_parameter_id')
        if not pid and rec.get('target_parameter_hint'):
            link = v2.link_parameter(rec['target_parameter_hint'], 'structural', '', None)
            pid = link['parameter_id']
            rec['target_parameter_id'] = pid
            rec['target_parameter_name'] = link.get('parameter_name')
        candidates = []
        for domain in ('pk', 'pd'):
            for key, model in records[domain].items():
                if model.get('status') != 'extracted' or model['population'] != rec['population']:
                    continue
                for p in model.get('parameters', []):
                    if p.get('parameter_id') == pid and p['compound'] == rec['measured_compound']:
                        candidates.append(
                            {'domain': domain, 'record': key, 'fact_id': p['fact_id']}
                        )
        if len(candidates) == 1:
            rec['attachment'] = candidates[0]
            rec['attachment_resolved'] = True
            rec['applies_to'] = candidates[0]['domain']
        elif candidates:
            rec['interpretation_flags'].append('ambiguous_pgx_target_instance')
