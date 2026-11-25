"""Integrity/coverage metrics independent of truth scoring and record-count inflation."""

from __future__ import annotations

from collections import Counter


def ledger(state: dict) -> dict:
    counts = Counter()
    for domain, records in state.get('records', {}).items():
        verdicts = state.get('validation', {}).get(domain, {})
        counts[domain + '_records'] = len(records)
        counts[domain + '_orphan_verdicts'] = len(set(verdicts) - set(records))
        counts[domain + '_missing_verdicts'] = len(set(records) - set(verdicts))
        for record in records.values():
            counts[domain + '_' + str(record.get('status'))] += 1
            for flag, value in record.get('readiness', {}).items():
                counts[domain + '_' + flag] += bool(value)
            for p in record.get('parameters', []):
                counts[domain + '_parameters'] += 1
                counts[domain + '_sourced_parameters'] += bool(p.get('evidence', {}).get('quote'))
                counts[domain + '_unresolved_units'] += p.get('unit_parse') == 'unresolved'
                counts[domain + '_normalized_parameters'] += bool(p.get('normalization'))
    actions = Counter()
    for paper in state.get('papers', {}).values():
        counts['secondary_records'] += len(paper.get('secondary', []))
        counts['observation_records'] += len(paper.get('observations', []))
        counts['conflicts'] += len(paper.get('conflicts', []))
        for action in paper.get('actions', []):
            actions[action['action']] += 1
        for work in paper.get('domains', {}).values():
            counts['work_' + work['state']] += 1
    return {'counts': dict(counts), 'actions': dict(actions)}
