"""Evidence fidelity, scientific completeness and simulation readiness are separate."""

from __future__ import annotations

import math
from . import RULES_VERSION
from .units import dimension, is_concentration
from .store import FILES
from pharmacolib.pk import scholarv2 as v2


# Which interpretation flags deny a record and which only annotate it. A number that is not
# in its own quote, a unit that contradicts it, an analyte that is not this drug: blocking.
# A label the checker could not re-find in prose, a missing definition span, a second estimate
# of the same quantity: advisory — the record is still reviewable and its other parameters
# are still evidence.
BLOCKING_FLAGS = {
    'unsupported_value',
    'unsupported_unit',
    'unsupported_quote',
    'analyte_not_target_or_supported_metabolite',
    'non_parameter_experimental_volume',
    'code_value_not_explicit_final_estimate',
    'unbound_final_theta',
    'unsupported_equation',
    # two independent readings (or a table and the NONMEM output) disagree about a VALUE —
    # the same policy the v2 cross-check applies: keep the primary, demote the record
    'independent_source_or_identity_disagreement',
    'final_code_table_disagreement',
}


def validate_record(record: dict, domain: str) -> dict:
    params = record.get('parameters') or []
    flags = record.get('interpretation_flags') or []
    checks = []

    def check(cid, ok, note='', skip=False, advisory=False):
        checks.append(
            {'id': cid, 'status': 'skipped' if skip else 'pass' if ok else 'fail', 'note': note,
             'severity': 'advisory' if advisory else 'blocking'}
        )

    check(
        'identity',
        record.get('identity_supported', False),
        'target or evidence-supported metabolite',
    )
    # (5) One flag used to block the whole record, which held a row whose five parameters
    # were each sourced and dimensionally sound because a definition quote was re-typed.
    # A flag that says a VALUE or its unit is unsupported is blocking; the rest — a label or
    # definition the checker could not re-find, a duplicate estimate — is advisory: it routes
    # the record to review without denying everything else in it.
    hard = [f for f in flags if str(f).split(':')[0] in BLOCKING_FLAGS]
    soft = [f for f in flags if f not in hard]
    check('binding', not hard, '; '.join(hard))
    if soft:
        check('binding_advisory', False, '; '.join(soft), advisory=True)
    context = record.get('context_evidence', {})
    check(
        'study_context',
        (bool(context.get('supported')) or bool(record.get('context_inferred')))
        and record.get('species') not in ('', 'unknown')
        and record.get('system') not in ('', 'unknown'),
        'species/system and supporting source span'
        + (' (inferred)' if record.get('context_inferred') else ''),
        advisory=bool(record.get('context_inferred')),
    )
    numeric = []
    for p in params:
        try:
            if p.get('value') is not None and math.isfinite(float(p['value'])):
                numeric.append(p)
        except (ValueError, TypeError):
            pass
    linked = [p for p in numeric if p.get('parameter_id') not in (None, v2.NIL_ID)]
    if domain != 'pgx':
        check('payload', bool(linked), 'supported, ontology-linked numeric parameters')
    for p in numeric:
        pid = p.get('parameter_id')
        check(
            'source:' + p['fact_id'], bool(p.get('source') and p.get('evidence', {}).get('quote'))
        )
        # Unknown structural labels need review, never silent deletion.
        check('ontology:' + p['fact_id'], pid not in (None, v2.NIL_ID))
        expected = v2._ontology_pint_dim(pid, v2._load_ontology()) if pid else None
        got = dimension(p.get('unit_verbatim', ''))
        if expected and str(expected) != 'dimensionless':
            check(
                'units:' + p['fact_id'],
                p.get('unit_parse') == 'parsed',
                'preserve printed normalization',
            )
            if got:
                # Compare dimensions after factoring out *declared* body-size normalization.
                from .units import registry, expression

                try:
                    q = registry().parse_expression(expression(p['unit_verbatim']))
                    if p.get('normalization'):
                        norm = p['normalization']['expression']
                        q = q * (registry().kg if 'kg' in norm else registry().meter ** 2)
                    concentration_kind = pid in ('Q321', 'Q322', 'Q324') and domain == 'pd'
                    compatible = q.dimensionality == expected or (
                        concentration_kind and is_concentration(p['unit_verbatim'])
                    )
                    check(
                        'dimension:' + p['fact_id'], compatible, f'{q.dimensionality} vs {expected}'
                    )
                except Exception:
                    check('dimension:' + p['fact_id'], False, 'unresolved normalization')
    model_specified = False
    simulation_ready = False
    if domain == 'pk':
        analytes = {p['compound'] for p in linked}
        complete = True
        for analyte in analytes:
            own = [p for p in linked if p['compound'] == analyte]
            ids = {p['parameter_id'] for p in own}
            has_v = bool(ids & v2._ALL_VOL_IDS)
            has_cl = bool(ids & v2._ELIM_IDS)
            check('disposition:' + analyte, has_v and has_cl, 'per-analyte volume and elimination')
            complete &= has_v and has_cl
            for p in own:
                if p['parameter_id'] in v2._ALL_VOL_IDS | v2._ELIM_IDS | v2._Q_IDS:
                    check('positive:' + p['fact_id'], float(p['value']) > 0)
        topology = record.get('topology_template')
        if topology in ('2C', '3C'):
            edges = {p['identity'].get('edge') for p in linked if p['identity'].get('edge')}
            needed = 2 if topology == '3C' else 1
            generic = any(p['parameter_id'] in v2._Q_IDS for p in linked)
            check('distribution_edges', len(edges) >= needed or (needed == 1 and generic))
        # The half-life identity applies only to a declared one-compartment model and
        # a matched analyte/reference individual. Never substitute Vss in multicompartment PK.
        for analyte in analytes:
            own = [p for p in linked if p['compound'] == analyte and not p.get('normalization')]
            cl = next(
                (p for p in own if p['parameter_id'] in v2._CL_IDS and p.get('value_si')), None
            )
            vol = next(
                (p for p in own if p['parameter_id'] in v2._VC_IDS and p.get('value_si')), None
            )
            half = next(
                (p for p in own if p['parameter_id'] in ('Q57', 'Q60') and p.get('value_si')), None
            )
            comparable = topology == '1C' and len(analytes) == 1 and cl and vol and half
            if comparable:
                expected = math.log(2) * vol['value_si'] / cl['value_si']
                check(
                    'half_life:' + analyte,
                    abs(half['value_si'] - expected) <= 0.25 * expected,
                    '1C disposition half-life; reported values retained',
                )
            else:
                check(
                    'half_life:' + analyte,
                    False,
                    'not a matched 1C absolute-parameter comparison',
                    skip=True,
                )
        model_specified = (
            bool(linked) and complete and topology not in ('unknown', 'manual_model_class')
        )
        # Do not apply adult absolute-volume windows to animals, normalized values or organs;
        # do not equate Vss/CL to terminal half-life or reject an apparent CL based on blood flow.
        simulation_ready = model_specified and all(
            p.get('value_si') is not None
            for p in linked
            if p['parameter_id'] in v2._ALL_VOL_IDS | v2._ELIM_IDS | v2._Q_IDS
        )
    elif domain == 'pd':
        driver = record['driver']
        kind = driver.get('kind')
        check(
            'driver',
            kind != 'not_resolved',
            'experimental driver, not arbitrary same-drug KB model',
        )
        if kind in ('conc_no_pk', 'pk_record', 'cited_pk'):
            check('driver_concentration', is_concentration(driver.get('driver_unit_verbatim', '')))
        for p in linked:
            if p['parameter_id'] in ('Q321', 'Q322', 'Q324'):
                if kind in ('conc_no_pk', 'pk_record', 'cited_pk'):
                    check(
                        'potency_concentration:' + p['fact_id'],
                        is_concentration(p['unit_verbatim']),
                    )
                    check(
                        'potency_driver_basis:' + p['fact_id'],
                        dimension(p['unit_verbatim'])
                        == dimension(driver.get('driver_unit_verbatim', '')),
                        'Molar/mass concentration conversion needs an explicit molecular weight',
                    )
                check('potency_positive:' + p['fact_id'], float(p['value']) > 0)
        ids = {p['parameter_id'] for p in linked}
        family = record.get('model_family', 'unknown')
        required = {
            'emax': {'Q320', 'Q321'},
            'sigmoid_emax': {'Q320', 'Q321', 'Q325'},
            'linear': {'Q329'},
            'effect_compartment': {'Q326'},
            'indirect_response_i': {'Q327', 'Q328', 'Q322'},
            'indirect_response_ii': {'Q327', 'Q328', 'Q322'},
        }.get(family)
        inhibitory = {'Q323', 'Q322'} <= ids
        payload_complete = bool(required and required <= ids) or (
            family in ('emax', 'sigmoid_emax')
            and inhibitory
            and (family != 'sigmoid_emax' or 'Q325' in ids)
        )
        model_specified = bool(payload_complete and record.get('effect_form') != 'unknown')
        simulation_ready = model_specified and kind in (
            'pk_record',
            'cited_pk',
            'dose_only',
            'conc_no_pk',
        )
    else:
        evidence = record.get('evidence_type')
        check('gene', bool(record.get('gene')))
        if evidence == 'reported_theta':
            check('theta', bool(record.get('theta')))
            check(
                'reference',
                bool(record.get('reference_category'))
                and record.get('reference_evidence', {}).get('supported', False),
                'reference must be reported',
            )
            check('target', bool(record.get('target_parameter_hint')))
            check('target_ontology', record.get('target_parameter_id') not in (None, v2.NIL_ID))
            model_specified = bool(record.get('theta') and record.get('reference_category'))
        elif evidence == 'activity_score':
            check('activity_score', bool(record.get('activity_score_function')))
            model_specified = any(p.get('equation') for p in params)
        elif evidence in ('observed_exposure', 'simulated_exposure'):
            check('observations', bool(record.get('observations')))
        elif evidence == 'safety':
            check(
                'safety_support',
                bool(record.get('parameters')),
                'safety association needs an evidence-backed claim',
            )
        simulation_ready = False  # explicit PK/PD attachment is a separate verified relation
    failures = [c['id'] for c in checks
                if c['status'] == 'fail' and c.get('severity') != 'advisory']
    advisories = [c['id'] for c in checks
                  if c['status'] == 'fail' and c.get('severity') == 'advisory']
    if not record.get('identity_supported'):
        status = 'rejected'
    elif failures:
        status = 'needs_review'
    elif domain == 'pgx' and record.get('evidence_type') in (
        'observed_exposure',
        'simulated_exposure',
        'association',
    ):
        status = 'evidence_only'
    elif domain == 'pd' and not linked:
        status = 'evidence_only'
    elif domain == 'pd' and not model_specified:
        status = 'evidence_only'
    else:
        status = 'extracted'
    if domain == 'pd' and not linked and record.get('identity_supported') and not flags:
        status = 'evidence_only'
    record['status'] = status
    record['readiness'] = {
        'evidence_supported': not failures,
        'parameters_extracted': bool(linked),
        'model_specified': model_specified,
        'simulation_ready': simulation_ready and not failures,
    }
    if domain == 'pd':
        record['readiness']['response_detected'] = bool(record.get('response'))
    applicable = [c for c in checks if c['status'] != 'skipped']
    wrapper = FILES[domain][2]
    return {
        'rules_version': RULES_VERSION,
        wrapper: {
            'provisional_status': status,
            'route_to': (
                'engineer_replication'
                if record['readiness']['simulation_ready']
                else 'human_review' if status in ('needs_review', 'rejected') else 'evidence_store'
            ),
            'checks': checks,
            'blocking_reasons': failures,
            'advisory_reasons': advisories,
            'scores': {
                'applicable_checks': len(applicable),
                'internal_consistency': sum(c['status'] == 'pass' for c in applicable)
                / max(1, len(applicable)),
            },
        },
    }


def validate_all(records: dict) -> dict:
    return {
        d: {k: validate_record(r, d) for k, r in entries.items()} for d, entries in records.items()
    }
