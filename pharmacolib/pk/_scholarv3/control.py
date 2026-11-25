"""Run-aware NONMEM evidence; initial values never masquerade as final estimates."""

from __future__ import annotations

import ast
import re
from .units import label_unit


def linear_odes(code: str) -> bool | None:
    """Use symbolic state derivatives; a general-purpose solver implies no kinetics class."""
    expressions = re.findall(r'DADT\(\d+\)\s*=\s*([^;\n]+)', code, re.I)
    if not expressions:
        return None

    def degree(node):
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return 0
        if isinstance(node, ast.Name):
            return int(node.id.startswith('amount_'))
        if isinstance(node, ast.UnaryOp):
            return degree(node.operand)
        if isinstance(node, ast.BinOp):
            a, b = degree(node.left), degree(node.right)
            if isinstance(node.op, (ast.Add, ast.Sub)):
                return max(a, b)
            if isinstance(node.op, ast.Mult):
                return a + b
            if isinstance(node.op, ast.Div):
                return 2 if b else a
            if isinstance(node.op, ast.Pow):
                if a == 0 and b == 0:
                    return 0
                return a * node.right.value if isinstance(node.right, ast.Constant) else 2
        # Functions of the states can be nonlinear; functions of covariates are coefficients.
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            return 2 if any(degree(a) for a in node.args) else 0
        raise ValueError('unsupported expression')

    try:
        expressions = [re.sub(r'A\((\d+)\)', r'amount_\1', e, flags=re.I) for e in expressions]
        return all(degree(ast.parse(e.strip(), mode='eval').body) <= 1 for e in expressions)
    except (ValueError, TypeError, SyntaxError):
        return None


def parse_runs(body: str, source: str) -> list[dict]:
    body = re.sub(r'\$\s+([A-Z]+)', r'$\1', body.replace('−', '-'))
    chunks = re.split(r'(?=\$PROBLEM\b)', body, flags=re.I)
    # Some printed supplements omit $PROBLEM but repeat $SUBROUTINE.
    if len([c for c in chunks if '$THETA' in c.upper()]) <= 1:
        chunks = re.split(r'(?=\$SUBROUTINES?\b)', body, flags=re.I)
    runs = []
    for chunk in chunks:
        if '$THETA' not in chunk.upper():
            continue
        rid = f'{source}:run{len(runs)+1}'
        parts = re.split(r'\$([A-Z]+)', chunk)
        blocks = {}
        for i in range(1, len(parts) - 1, 2):
            blocks.setdefault(parts[i], []).append(parts[i + 1])
        assignments = []
        for kind in ('PK', 'PRED', 'DES', 'ERROR'):
            for b in blocks.get(kind, []):
                for line in b.splitlines():
                    code, _, comment = line.partition(';')
                    match = re.search(r'\b([A-Za-z]\w*)\s*=\s*(.+)', code)
                    if match:
                        assignments.append(
                            {
                                'symbol': match[1],
                                'expression': match[2].strip(),
                                'block': kind,
                                'comment': comment.strip(),
                                'theta_indices': [
                                    int(n) for n in re.findall(r'THETA\((\d+)\)', match[2], re.I)
                                ],
                            }
                        )
        # Propagate theta dependencies through assignment chains (TVCL -> CL -> KE).
        dependencies = {a['symbol']: set(a['theta_indices']) for a in assignments}
        for _ in range(len(assignments)):
            changed = False
            for a in assignments:
                deps = set(a['theta_indices'])
                for name in re.findall(r'\b[A-Za-z]\w*', a['expression']):
                    deps.update(dependencies.get(name, set()))
                before = dependencies.setdefault(a['symbol'], set()).copy()
                dependencies[a['symbol']].update(deps)
                changed |= before != dependencies[a['symbol']]
            if not changed:
                break
        for a in assignments:
            a['theta_dependencies'] = sorted(dependencies.get(a['symbol'], set()))
        theta = []
        for b in blocks.get('THETA', []):
            b = re.split(r'FINAL PARAMETER ESTIMATE[S]?|FINAL ESTIMATES', b, flags=re.I)[0]
            for line in b.splitlines():
                code, _, comment = line.partition(';')
                for token in re.findall(
                    r'\([^)]*\)\s*(?:FIX)?|[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s*(?:FIX)?', code
                ):
                    nums = re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', token)
                    if not nums:
                        continue
                    value = nums[1] if token.startswith('(') and len(nums) > 1 else nums[0]
                    theta.append(
                        {
                            'index': len(theta) + 1,
                            'value': value,
                            'fixed': 'FIX' in token,
                            'estimate_role': 'initial',
                            'comment': comment,
                            'source': f'{rid}:theta{len(theta)+1}',
                        }
                    )
        # Keep final-estimation output explicitly separate. Narrow parser for indexed lines;
        # unsupported output formats stay evidence for the contextual reader/table route.
        final = []
        marker = re.search(r'FINAL PARAMETER ESTIMATE[S]?|FINAL ESTIMATES', chunk, re.I)
        if marker:
            for m in re.finditer(
                r'THETA\s*\(?\s*(\d+)\)?\s*[=:]\s*([-+\d.eE]+)[^\n]*', chunk[marker.end() :], re.I
            ):
                final.append(
                    {
                        'index': int(m[1]),
                        'value': m[2],
                        'estimate_role': 'final',
                        'source': rid + f':final:theta{m[1]}',
                        'quote': m[0],
                        'unit': label_unit(m[0]),
                    }
                )
        runs.append(
            {
                'run_id': rid,
                'assignments': assignments,
                'initial_estimates': theta,
                'final_estimates': final,
                'linear_in_states': linear_odes(chunk),
                'code': chunk,
                'source': source,
            }
        )
    return runs
