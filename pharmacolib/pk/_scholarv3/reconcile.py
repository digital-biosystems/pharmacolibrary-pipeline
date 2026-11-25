"""Evidence representation and model-code reconciliation without value substitution."""

from __future__ import annotations

from .control import parse_runs
from .units import quantity


def control_evidence(inv) -> list[dict]:
    return [run for source, body in inv.control_files.items() for run in parse_runs(body, source)]


def annotate_models(records: dict, runs: list[dict]) -> None:
    """Expose run-specific structure and estimate roles; table and code disagreements persist.

    Values in code with no resolvable unit are intentionally not compared as raw numbers
    against an L/h table: Vora's mL/h vs L/h would otherwise be a false mismatch.
    """
    for rec in records.get('pk', {}).values():
        evidence = []
        selected = rec.get('control_run_id')
        if selected and selected not in {r['run_id'] for r in runs}:
            rec['interpretation_flags'].append('unknown_control_run:' + selected)
        for run in runs:
            bindings = []
            for a in run['assignments']:
                if a['block'] not in ('PK', 'PRED') or len(a['theta_indices']) != 1:
                    continue
                symbol = a['symbol'].upper().removeprefix('TV')
                if symbol not in ('CL', 'V', 'VC', 'V1', 'KA', 'KFM', 'Q', 'V2', 'V3'):
                    continue
                idx = a['theta_indices'][0]
                bindings.append({'theta_index': idx, 'symbol': symbol, 'comment': a['comment']})
            comparison = []
            if selected == run['run_id']:
                for binding in bindings:
                    final = next(
                        (f for f in run['final_estimates'] if f['index'] == binding['theta_index']),
                        None,
                    )
                    if not final or not final.get('unit'):
                        continue
                    code = quantity(final['value'], final['unit'])
                    matching = [
                        p
                        for p in rec['parameters']
                        if str(p.get('label_verbatim', '')).upper().replace(' ', '')
                        == binding['symbol']
                    ]
                    if len(matching) != 1:
                        continue
                    param = matching[0]
                    if code['value_si'] is None or param.get('value_si') is None:
                        continue
                    if code['unit_dimension'] != param.get('unit_dimension'):
                        continue
                    a, b = code['value_si'], param['value_si']
                    agrees = abs(a - b) <= 0.05 * max(abs(a), abs(b), 1e-12)
                    comparison.append(
                        {
                            'theta_index': binding['theta_index'],
                            'fact_id': param['fact_id'],
                            'agrees': agrees,
                            'code_source': final['source'],
                        }
                    )
                    if not agrees:
                        rec['interpretation_flags'].append(
                            'final_code_table_disagreement:' + param['fact_id']
                        )
            evidence.append(
                {
                    'run_id': run['run_id'],
                    'linear_in_states': run['linear_in_states'],
                    'bindings': bindings,
                    'initial_estimates': run['initial_estimates'],
                    'final_estimates': run['final_estimates'],
                    'comparison': comparison or 'requires_explicit_unit_and_final_run_match',
                }
            )
        rec['control_evidence'] = evidence
        # Solver choice never overrides table topology; equations remain reviewable evidence.
