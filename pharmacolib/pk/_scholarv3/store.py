"""Atomic generation pointer and per-paper/domain replacement. V2 caches are never inputs."""

from __future__ import annotations

import contextlib
import fcntl
import json
import os
from pathlib import Path
import tempfile
import uuid

from .evidence import digest

FILES = {
    'pk': ('_interpretv2.yaml', '_validatev2.yaml', 'scholar_validation'),
    'pd': ('_interpretpd.yaml', '_validatepd.yaml', 'pd_validation'),
    'pgx': ('_interpretpgx.yaml', '_validatepgx.yaml', 'pgx_validation'),
}


def upstream_hash(state: dict, domain: str) -> str:
    dependencies = {'pk': (), 'pd': ('pk',), 'pgx': ('pk', 'pd')}[domain]
    return digest({d: state.get('records', {}).get(d, {}) for d in dependencies})


def atomic_json(path: Path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix='.' + path.name, dir=path.parent)
    try:
        with os.fdopen(fd, 'w') as f:
            json.dump(data, f, ensure_ascii=False, sort_keys=True, indent=2)
            f.flush()
            os.fsync(f.fileno())
        os.replace(name, path)
    finally:
        if os.path.exists(name):
            os.unlink(name)


class Store:
    """All domains for a paper commit together; readers pin one immutable generation."""

    def __init__(self, pdir: Path):
        self.root = pdir / 'scholarv3'

    @contextlib.contextmanager
    def lock(self):
        self.root.mkdir(parents=True, exist_ok=True)
        with (self.root / '.lock').open('a') as f:
            fcntl.flock(f, fcntl.LOCK_EX)
            yield

    def read(self):
        pointer = self.root / 'current.json'
        if not pointer.exists():
            return {'papers': {}, 'records': {}, 'validation': {}}
        ref = json.loads(pointer.read_text())
        state = json.loads(
            (self.root / 'generations' / ref['generation'] / 'snapshot.json').read_text()
        )
        if digest(state) != ref['sha256']:
            raise ValueError('scholarv3 generation checksum mismatch')
        return state

    def commit(self, stem: str, payload: dict, domains: tuple[str, ...]):
        with self.lock():
            payload = dict(payload)
            actions = []
            for action in payload.get('actions', []):
                action = dict(action)
                if 'input_text' in action:
                    content = action.pop('input_text')
                    evidence_hash = digest(content)
                    artifact = self.root / 'inputs' / f'{evidence_hash}.json'
                    if not artifact.exists():
                        atomic_json(artifact, {'text': content})
                    action['input_artifact'] = str(artifact.relative_to(self.root))
                actions.append(action)
            if 'actions' in payload:
                payload['actions'] = actions
            state = self.read()
            old = state['papers'].get(stem, {})
            # Disabled domains remain intact, including their work/fingerprint state.
            work = {**old.get('domains', {}), **payload.get('domains', {})}
            # A failed forced run must not erase a last-good extraction. Keep it historical
            # and active, but mark work unresolved so the next invocation retries it.
            failed = bool(payload.get('error'))
            if failed:
                for domain in domains:
                    work[domain] = {
                        **work.get(domain, {}),
                        'state': 'unresolved',
                        'retained_previous_records': True,
                    }
            state['papers'][stem] = {**old, **payload, 'domains': work}
            if not failed:
                state['papers'][stem].pop('error', None)
                state['papers'][stem].pop('candidate_records', None)
                state['papers'][stem].pop('candidate_validation', None)
            for collection in ('observations', 'secondary', 'conflicts'):
                retained = [
                    r for r in old.get(collection, []) if failed or r.get('domain') not in domains
                ]
                state['papers'][stem][collection] = retained + payload.get(collection, [])
            for domain in domains:
                if failed:
                    continue
                records = state['records'].setdefault(domain, {})
                verdicts = state['validation'].setdefault(domain, {})
                for k in list(records):
                    if records[k].get('stem') == stem:
                        del records[k]
                for k in list(verdicts):
                    if k == stem or k.startswith(stem + '::'):
                        del verdicts[k]
                records.update(payload.get('records', {}).get(domain, {}))
                verdicts.update(payload.get('validation', {}).get(domain, {}))
                state['validation'][domain] = {k: v for k, v in verdicts.items() if k in records}
            state['papers'][stem].pop('records', None)
            state['papers'][stem].pop('validation', None)
            if not failed:
                for domain in domains:
                    state['papers'][stem]['domains'].setdefault(domain, {})['upstream_sha256'] = (
                        upstream_hash(state, domain)
                    )
            generation = uuid.uuid4().hex
            dest = self.root / 'generations' / generation
            atomic_json(dest / 'snapshot.json', state)
            # JSON is also valid YAML, so existing evaluation adapters can read these files.
            for domain, (iname, vname, _) in FILES.items():
                atomic_json(dest / iname, state['records'].get(domain, {}))
                atomic_json(dest / vname, state['validation'].get(domain, {}))
            atomic_json(
                self.root / 'current.json', {'generation': generation, 'sha256': digest(state)}
            )
        return state

    def export_benchmark(self, pdir: Path):
        """Compatibility projection only in the private benchmark; authoritative state is v3."""
        state = self.read()
        for domain, (iname, vname, _) in FILES.items():
            failed = {
                s
                for s, p in state['papers'].items()
                if p.get('domains', {}).get(domain, {}).get('state') == 'unresolved'
            }
            records = {
                k: r
                for k, r in state['records'].get(domain, {}).items()
                if r.get('stem') not in failed
            }
            atomic_json(pdir / iname, records)
            atomic_json(
                pdir / vname,
                {k: v for k, v in state['validation'].get(domain, {}).items() if k in records},
            )
        from .evaluate import identity_coverage

        atomic_json(pdir / '_v3_evaluation_coverage.json', identity_coverage(state['records']))
        return state


def status_counts(pdir: Path) -> dict:
    state = Store(pdir).read()
    out = {}
    for domain, label in [('pk', 'popPK'), ('pd', 'PD'), ('pgx', 'PGx')]:
        wrapper = FILES[domain][2]
        counts = {'extracted': 0, 'rejected': 0, 'other': 0}
        for key in state['records'].get(domain, {}):
            st = (
                state['validation']
                .get(domain, {})
                .get(key, {})
                .get(wrapper, {})
                .get('provisional_status')
            )
            counts[st if st in ('extracted', 'rejected') else 'other'] += 1
        out[label] = counts
    return out


def gate_counts(pdir: Path) -> dict:
    """{check family: how many records it blocked} across every domain.

    'extracted: 0' says a run produced nothing; it never says WHY. This is the histogram
    that turns that into a diagnosis — on 2026-09-22 it would have read
    ontology 325, binding 115, study_context 114, payload 71 and named the cause in one line."""
    state = Store(pdir).read()
    blocking: dict[str, int] = {}
    advisory: dict[str, int] = {}
    for domain in ('pk', 'pd', 'pgx'):
        wrapper = FILES[domain][2]
        for key in state['records'].get(domain, {}):
            val = state['validation'].get(domain, {}).get(key, {}).get(wrapper, {})
            for reason in val.get('blocking_reasons') or []:
                blocking[str(reason).split(':')[0]] = blocking.get(str(reason).split(':')[0], 0) + 1
            for reason in val.get('advisory_reasons') or []:
                advisory[str(reason).split(':')[0]] = advisory.get(str(reason).split(':')[0], 0) + 1
    return {'blocking': dict(sorted(blocking.items(), key=lambda kv: -kv[1])),
            'advisory': dict(sorted(advisory.items(), key=lambda kv: -kv[1]))}
