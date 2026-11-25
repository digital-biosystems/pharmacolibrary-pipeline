"""Truth-directed matching for v3 composite parameter identities.

Legacy scorers collapse by Q-code. The benchmark exports an additional loss report so a
legacy score never silently claims to assess route/compartment/analyte binding.
"""

from __future__ import annotations

from collections import defaultdict


def identity_coverage(records: dict) -> dict:
    collisions = []
    for domain, entries in records.items():
        for key, r in entries.items():
            by_code = defaultdict(list)
            for p in r.get('parameters', []):
                pid = p.get('parameter_id')
                score_key = (pid, p.get('symbol') if pid == 'Q900' else None)
                by_code[score_key].append(p)
            for (pid, symbol), params in by_code.items():
                identities = {str(p.get('identity')) for p in params}
                if len(identities) > 1:
                    collisions.append(
                        {
                            'domain': domain,
                            'record': key,
                            'parameter_id': pid,
                            'symbol': symbol,
                            'identities': [p.get('identity') for p in params],
                        }
                    )
    return {
        'legacy_scorer_identity_collisions': collisions,
        'note': 'Legacy Q-code scores do not evaluate distinct route/analyte/edge identities; '
        'full facts remain in the v3 snapshot. Use identity-aware fixtures for these axes.',
    }
