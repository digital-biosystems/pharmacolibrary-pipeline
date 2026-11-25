#!/usr/bin/env python3
"""Opt-in evidence-adaptive scholar. See scholarv3.md for artifacts and CLI usage.

V3 owns PK/PD/PGx work independently, reads paper evidence rather than v2/review outputs,
and commits immutable generations under papers/scholarv3/. The benchmark additionally
projects its validated records to the evaluator's established filenames in its overlay.
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

import os
from pathlib import Path
import time

from pharmacolib import paths
from pharmacolib.pk import agent, scholarv2 as v2
from ._scholarv3 import SCHEMA_VERSION, RULES_VERSION
from ._scholarv3.evidence import (
    inventory,
    inventory_summary,
    paper_stems,
    unique_stems,
    digest,
    load_yaml,
)
from ._scholarv3.interpret import build_records, resolve_drivers, resolve_pgx
from ._scholarv3.validate import validate_all
from ._scholarv3.reader import Budget, BudgetExhausted, SYSTEM
from ._scholarv3.store import (Store, status_counts, gate_counts, atomic_json,
                               upstream_hash)
from ._scholarv3.control import parse_runs
from ._scholarv3.reconcile import control_evidence, annotate_models
from ._scholarv3.tables import quality
from ._scholarv3.metrics import ledger
from ._scholarv3.schema import Profile


def _configuration(
    backend, model, domains, vision, max_calls, max_chars, cross_check, secondary_model
):
    helpers = Path(__file__).with_name('_scholarv3')
    return {
        'schema': SCHEMA_VERSION,
        'rules': RULES_VERSION,
        'backend': backend,
        'model': model,
        'domains': list(domains),
        'vision': vision,
        'max_calls': max_calls,
        'max_chars': max_chars,
        'cross_check': cross_check,
        'secondary_model': secondary_model,
        'code': digest(
            [p.read_text() for p in sorted(helpers.glob('*.py'))]
            + [Path(__file__).read_text(), Path(__file__).with_name('table_semantics.py').read_text()]
        ),
        'ontology': digest(v2._load_ontology()),
        'prompt': digest(SYSTEM),
        'generation': {
            k: os.environ.get(k)
            for k in ('PK_OLLAMA_NUM_CTX', 'PK_OLLAMA_THINK', 'OPENAI_REASONING_EFFORT')
        },
    }


def _local_supplements(drug_dir, stem):
    from pharmacolib.extract.supplement import extract_supplement_tables

    return extract_supplement_tables(drug_dir, only_stems={stem})


def _recover_table(drug_dir, stem, inv, *, backend, model, url):
    """A semantic grid failure can trigger recovery even if TEI has multiple rows."""
    pdf = drug_dir / 'papers' / f'{stem}.pdf'
    if not pdf.is_file():
        return False
    table = next((t for t in inv.tables.values() if quality(t)), None)
    root = v2._load_tei_root(drug_dir, stem)
    coord = v2._table_fig_page(root, table.id) if root is not None and table else None
    page = v2._locate_table_page(str(pdf), table.caption if table else '', coord)
    if page:
        return bool(
            v2._revise_table_page(str(pdf), drug_dir / 'extracted', stem, page, backend, url, model)
        )
    # No unbounded whole-paper vision pass: let the contextual reader locate a better region.
    return False


def _compare(primary: dict, secondary: dict) -> dict:
    def signatures(payload):
        return {
            digest(
                [r.get('paper_id'), r.get('analysis'), r.get('population'), p.get('identity')]
            ): (p.get('value'), p.get('unit_verbatim'), tuple(p.get('source') or []))
            for records in payload['records'].values()
            for r in records.values()
            for p in r.get('parameters') or []
        }

    a, b = signatures(primary), signatures(secondary)
    mismatches = [
        {'identity': k, 'primary': a.get(k), 'secondary': b.get(k)}
        for k in sorted(a.keys() | b.keys())
        if a.get(k) != b.get(k)
    ]
    return {
        'reliability': 'confirmed' if a and a == b else 'unconfirmed',
        'compared': len(a.keys() | b.keys()),
        'disagreements': mismatches,
        'independent_locator': True,
    }


def run_paper(
    drug_dir,
    drug,
    stem,
    aliases,
    backend,
    *,
    domains=('pk', 'pd', 'pgx'),
    config=None,
    max_calls=4,
    max_chars=90000,
    max_network=2,
    acquire=False,
    vision='tables',
    vision_backend='ollama',
    vision_model=None,
    vision_url=None,
    grobid_url=v2.GROBID_DEFAULT_URL,
    secondary=None,
    negative_sample=False,
    previous_pk=None,
    cached_profile=None,
):
    budget = Budget(
        max_calls=max_calls, max_input_chars=max_chars * max_calls, max_network=max_network
    )
    inv = inventory(drug_dir, stem)
    result = {
        'records': {d: {} for d in domains},
        'validation': {d: {} for d in domains},
        'domains': {},
        'actions': budget.actions,
    }
    profile = None
    error = None
    try:
        try:
            if cached_profile is not None:
                profile = Profile.model_validate(cached_profile)
                budget.actions.append(
                    {'action': 'rederive_from_grounded_profile', 'status': 'complete'}
                )
            else:
                profile = budget.call(backend, inv, drug, aliases, max_chars=max_chars)
        except ValueError:
            # Schema/grounding errors are retryable and distinct from a negative decision.
            profile = budget.call(
                backend,
                inv,
                drug,
                aliases,
                action='repair_schema',
                max_chars=max_chars,
                hint='Previous output was invalid. Use the schema and existing evidence IDs exactly.',
            )
        missing = set(profile.missing_evidence)
        # Acquire only in response to evidence needs, never because a drug has zero PK output.
        if cached_profile is None and profile.relevant and missing:
            if 'full_text' in missing and acquire:
                from ._scholarv3.acquire import full_text

                budget.network_action('fetch_full_text', lambda: full_text(drug_dir, stem))
                if (drug_dir / 'papers' / f'{stem}.pdf').is_file():
                    from pharmacolib.pk.extract_full import gather_text

                    gather_text(
                        drug_dir, stem, drug_dir / 'papers' / f'{stem}.pdf', 'grobid', grobid_url
                    )
            if 'supplement' in missing:
                if acquire:
                    from pharmacolib.literature.download import (
                        _save_supplementary,
                        fetch_zenodo_for_stem,
                    )

                    meta = load_yaml(drug_dir / 'papers' / f'{stem}_metadata.yaml')
                    budget.network_action(
                        'fetch_supplement',
                        lambda: _save_supplementary(
                            drug_dir / 'papers',
                            stem,
                            str(meta.get('pmid') or ''),
                            str(meta.get('doi') or ''),
                            False,
                        ),
                    )
                    if budget.network < budget.max_network:
                        budget.network_action(
                            'fetch_model_deposit', lambda: fetch_zenodo_for_stem(drug_dir, stem)
                        )
                _local_supplements(drug_dir, stem)
            if (
                'table' in missing
                and vision in ('tables', 'all')
                and budget.network < budget.max_network
            ):
                budget.network_action(
                    'recover_table_image',
                    lambda: _recover_table(
                        drug_dir,
                        stem,
                        inv,
                        backend=vision_backend,
                        model=vision_model,
                        url=vision_url,
                    ),
                )
            newer = inventory(drug_dir, stem)
            if newer.fingerprint() != inv.fingerprint():
                inv = newer
                profile = budget.call(
                    backend,
                    inv,
                    drug,
                    aliases,
                    action='read_recovered_evidence',
                    max_chars=max_chars,
                )
        built = build_records(drug, aliases, inv, profile)
        annotate_models(built['records'], control_evidence(inv))
        # Validate PK first so PD cannot attach to an unvalidated candidate.
        validate_all({'pk': built['records']['pk']})
        resolve_drivers(built['records'], inv, previous_pk)
        resolve_pgx(built['records'])
        verdicts = validate_all(built['records'])
        failed = [
            c
            for entries in verdicts.values()
            for v in entries.values()
            for wrapper in v.values()
            if isinstance(wrapper, dict)
            for c in wrapper.get('blocking_reasons', [])
        ]
        recoverable = failed or (
            not any(built['records'].values())
            and not built['observations']
            and not built['secondary']
        )
        if (
            cached_profile is None
            and profile.relevant
            and recoverable
            and budget.calls < budget.max_calls
        ):
            if (
                vision in ('tables', 'all')
                and any(quality(t) for t in inv.tables.values())
                and budget.network < budget.max_network
            ):
                budget.network_action(
                    'repair_semantic_grid',
                    lambda: _recover_table(
                        drug_dir,
                        stem,
                        inv,
                        backend=vision_backend,
                        model=vision_model,
                        url=vision_url,
                    ),
                )
                inv = inventory(drug_dir, stem)
            # Whole-paper recovery starts from evidence, not the primary answer's values.
            repaired = budget.call(
                backend,
                inv,
                drug,
                aliases,
                action='contextual_recovery',
                max_chars=max_chars,
                hint='Resolve these evidence/interpretation gaps: '
                + str(sorted(set(failed)))
                + '. Inspect companion tables, definitions, units, and separate analysis/analyte axes. '
                'Do not turn an outcome-only paper into a fitted model. Return a complete replacement profile.',
            )
            candidate = build_records(drug, aliases, inv, repaired)
            annotate_models(candidate['records'], control_evidence(inv))
            validate_all({'pk': candidate['records']['pk']})
            resolve_drivers(candidate['records'], inv, previous_pk)
            resolve_pgx(candidate['records'])
            cv = validate_all(candidate['records'])

            def score(rs):
                return sum(
                    sum(r['readiness']['evidence_supported'] for r in entries.values())
                    for entries in rs['records'].values()
                )

            if score(candidate) > score(built) or (not failed and repaired.relevant):
                built, verdicts, profile = candidate, cv, repaired
        xcheck = None
        if (
            cached_profile is None
            and secondary is not None
            and budget.calls < budget.max_calls
            and (failed or negative_sample)
        ):
            second = budget.call(
                secondary, inv, drug, aliases, action='independent_locator', max_chars=max_chars
            )
            alternative = build_records(drug, aliases, inv, second)
            xcheck = _compare(built, alternative)
            xcheck['primary_model'] = getattr(backend, 'model', 'unknown')
            xcheck['secondary_model'] = getattr(secondary, 'model', 'unknown')
            xcheck['independent_model_weights'] = (
                xcheck['primary_model'] != xcheck['secondary_model']
            )
            if (
                not any(built['records'].values())
                and any(alternative['records'].values())
                and budget.calls < budget.max_calls
            ):
                retry = budget.call(
                    backend,
                    inv,
                    drug,
                    aliases,
                    action='retry_missed_model',
                    max_chars=max_chars,
                    hint='An independent locator found potentially missed evidence. Reassess scientific relevance '
                    'and parameter-bearing regions. No secondary values are supplied; ground your own result.',
                )
                candidate = build_records(drug, aliases, inv, retry)
                annotate_models(candidate['records'], control_evidence(inv))
                validate_all({'pk': candidate['records']['pk']})
                resolve_drivers(candidate['records'], inv, previous_pk)
                resolve_pgx(candidate['records'])
                candidate_verdicts = validate_all(candidate['records'])
                if any(candidate['records'].values()):
                    built, verdicts, profile = candidate, candidate_verdicts, retry
                    xcheck.update(_compare(built, alternative))
            for entries in built['records'].values():
                for r in entries.values():
                    r['cross_check'] = xcheck
                    if xcheck['disagreements']:
                        r['interpretation_flags'].append(
                            'independent_source_or_identity_disagreement'
                        )
            verdicts = validate_all(built['records'])
        if acquire and cached_profile is None:
            from ._scholarv3.acquire import cited_primary

            for doi in profile.cited_primary_dois:
                if budget.network >= budget.max_network:
                    break
                citation = next(
                    (c for c in inv.citations.values() if c.get('doi', '').lower() == doi.lower()),
                    None,
                )
                if citation:
                    budget.network_action(
                        'inspect_cited_primary', lambda c=citation: cited_primary(drug_dir, c)
                    )
        result.update(
            records={d: built['records'][d] for d in domains},
            validation={d: verdicts[d] for d in domains},
            profile=profile.model_dump(),
            observations=[r for r in built['observations'] if r['domain'] in domains],
            secondary=[r for r in built['secondary'] if r['domain'] in domains],
            conflicts=built['conflicts'],
            cross_check=xcheck,
        )
    except BudgetExhausted as exc:
        # Exhausting a recovery budget does not erase an already supported primary result.
        if 'built' in locals():
            result.update(
                records={d: built['records'][d] for d in domains},
                validation={d: verdicts[d] for d in domains},
                observations=built['observations'],
                secondary=built['secondary'],
                conflicts=built['conflicts'],
                profile=profile.model_dump(),
                budget_exhausted=str(exc),
            )
        else:
            error = str(exc)
            result['error'] = error
    except Exception as exc:
        error = f'{type(exc).__name__}: {exc}'
        result['error'] = error
        if 'built' in locals() and 'verdicts' in locals():
            result['candidate_records'] = built['records']
            result['candidate_validation'] = verdicts
    result['inventory'] = inventory_summary(inv)
    result['control_runs'] = [
        r for src, body in inv.control_files.items() for r in parse_runs(body, src)
    ]
    result['cited_primary_queue'] = [
        {'doi': doi, 'status': 'needs_primary_evidence'}
        for doi in (profile.cited_primary_dois if profile else [])
        if any(doi.lower() in str(c).lower() for c in inv.citations.values())
    ]
    for domain in domains:
        rs = result['records'].get(domain, {})
        status = (
            'unresolved'
            if error
            else (
                'irrelevant'
                if profile and not profile.relevant
                else (
                    'complete'
                    if rs
                    and all(r.get('status') in ('extracted', 'evidence_only') for r in rs.values())
                    else 'partial'
                )
            )
        )
        if not rs and profile and domain not in {m.domain for m in profile.models} and not error:
            status = 'complete' if profile.relevant else 'irrelevant'
        if (
            profile
            and profile.relevant
            and profile.missing_evidence
            and status in ('complete', 'partial')
        ):
            missing = set(profile.missing_evidence)
            if 'full_text' in missing and inv.source_format == 'abstract':
                status = 'needs_full_text'
            elif 'supplement' in missing and not any(
                k.startswith('supplement:') for k in inv.regions
            ):
                status = 'needs_supplement'
            elif 'table' in missing and not inv.tables:
                status = 'needs_table_recovery'
        if any(a.get('incomplete_negative') for a in budget.actions) and not rs:
            status = 'partial'
        result['domains'][domain] = {
            'state': status,
            'fingerprint': digest([inv.fingerprint(), config, domain]),
            'rules_version': RULES_VERSION,
            'record_keys': list(rs),
        }
    result.update(
        cost={
            'calls': budget.calls,
            'input_chars': budget.input_chars,
            'network_actions': budget.network,
        },
        configuration=config,
    )
    return result


def scholar_agent_extract(
    drug: str,
    *,
    backend='ollama',
    model=None,
    ollama_url=ollama_host(),
    pk=True,
    pd=True,
    pgx=True,
    force=False,
    force_screen=False,
    force_extract_pdf=False,
    only_rejected=False,
    paper=None,
    max_papers=None,
    max_iterations=3,
    max_results=5,
    cached_only=False,
    do_refresh=False,
    redownload=False,
    out_dir=None,
    timings_out=None,
    vision=None,
    vision_backend=None,
    vision_model=None,
    vision_url=None,
    grobid_url=v2.GROBID_DEFAULT_URL,
    reviews=True,
    v3_max_calls=4,
    v3_max_chars=90000,
    cross_check=None,
    secondary_model=None,
    benchmark_mode=False,
    **_,
):
    from pharmacolib.pk import scholar_agent as sa

    if not sa.check_sources(drug):
        return {}
    start = time.monotonic()
    agent.reset_tokens(drug)
    drug_dir = paths.find_drug_dir(agent.slugify(drug))
    pdir = drug_dir / 'papers'
    if out_dir and not benchmark_mode:
        raise ValueError(
            'v3 uses papers/scholarv3; use --benchmark --out ROOT for an isolated output root'
        )
    if benchmark_mode and (
        not out_dir
        or Path(out_dir).resolve() != pdir.resolve()
        or paths.kb_root().resolve() == paths.KB.resolve()
    ):
        raise ValueError('v3 benchmark projections require a private KB overlay')
    store = Store(pdir)
    state = store.read()
    domains = tuple(
        d
        for d, on in [('pk', pk), ('pd', pd), ('pgx', pgx)]
        if on
        and os.environ.get('PK_SCHOLAR_' + d.upper(), '1').lower()
        not in ('0', 'false', 'no', 'off')
    )
    if not domains:
        return {}
    if v3_max_calls < 1 or v3_max_chars < 1000:
        raise ValueError('v3 requires max_calls >= 1 and max_chars >= 1000')
    model = model or agent.DEFAULT_MODELS[backend]
    vmode = sa.vision_mode(vision)
    vb, vm, vu = agent.resolve_vision(
        backend=backend,
        model=model,
        ollama_url=ollama_url,
        vision_backend=vision_backend or backend,
        vision_model=vision_model,
        vision_url=vision_url,
    )
    use_xcheck = (
        (os.environ.get('PK_SCHOLAR_XCHECK', '1').lower() not in ('0', 'false', 'no', 'off'))
        if cross_check is None
        else cross_check
    )
    use_xcheck = bool(use_xcheck and not out_dir)
    # Use the requested model for an independent evidence-selection pass unless explicitly set.
    # This is independence of the reading route, not a claim of independent model weights.
    secondary_model = secondary_model or model
    config = _configuration(
        backend, model, (), vmode, v3_max_calls, v3_max_chars, use_xcheck, secondary_model
    )
    config.update(
        vision_backend=vb,
        vision_model=vm,
        vision_url=vu,
        ollama_url=ollama_url,
        acquire=not cached_only and not out_dir and not paper,
        reviews=reviews,
    )
    manifest = paths.load_manifest(drug_dir) or {}
    config['manifest_sha256'] = digest(manifest)
    aliases = []
    for key in ('synonyms', 'brands'):
        values = manifest.get(key) or []
        aliases.extend([values] if isinstance(values, str) else map(str, values))
    if do_refresh and not paper and not out_dir:
        sa.refresh_papers(
            drug, max_results=max_results, redownload=redownload, cached_only=cached_only
        )
    if not paper and not cached_only and not out_dir and not paper_stems(drug_dir):
        sa.check_papers(
            drug, backend=backend, model=model, ollama_url=ollama_url, max_results=max_results
        )
    stems = [paper] if paper else paper_stems(drug_dir)
    if not stems and not paper and not cached_only and not out_dir:
        for attempt in range(2, max_iterations + 1):
            sa.check_papers(
                drug,
                backend=backend,
                model=model,
                ollama_url=ollama_url,
                max_results=max_results * attempt,
                force_requery=True,
                hint='No candidate articles were acquired; try verified drug synonyms.',
            )
            stems = paper_stems(drug_dir)
            if stems:
                break
    if paper and paper not in paper_stems(drug_dir):
        raise FileNotFoundError(f'No evidence for {paper}')
    duplicate_aliases = {}
    if not paper:
        stems, duplicate_aliases = unique_stems(drug_dir, stems)
    if only_rejected:
        rejected = {
            r['stem']
            for d in domains
            for r in state['records'].get(d, {}).values()
            if r.get('status') in ('rejected', 'needs_review')
        }
        stems = [s for s in stems if s in rejected]
        force = True
    if max_papers is not None:
        stems = stems[:max_papers]
    primary = None
    secondary = None
    processed = 0
    errors = []
    # Queue extensions are limited by acquisition rounds; no "first PK record means done".
    acquisition_round = 1
    queue = list(stems)
    seen = set()
    while queue:
        stem = queue.pop(0)
        seen.add(stem)
        try:
            inv = inventory(drug_dir, stem)
        except Exception as exc:
            error = f'{stem}: unreadable evidence: {type(exc).__name__}: {exc}'
            errors.append(error)
            state = store.commit(
                stem,
                {
                    'error': error,
                    'domains': {d: {'state': 'unresolved', 'record_keys': []} for d in domains},
                },
                domains,
            )
            continue
        work = state['papers'].get(stem, {}).get('domains', {})
        todo = tuple(
            d
            for d in domains
            if force
            or force_screen
            or force_extract_pdf
            or work.get(d, {}).get('state') == 'unresolved'
            or work.get(d, {}).get('upstream_sha256') != upstream_hash(state, d)
            or work.get(d, {}).get('fingerprint') != digest([inv.fingerprint(), config, d])
        )
        if not todo:
            continue
        print(f'[scholarv3] {drug}/{stem}: {",".join(todo)} ({inv.source_format})', flush=True)
        # Materialize local evidence before declaring it inaccessible. No relevance hard gate.
        try:
            if force_extract_pdf and (pdir / f'{stem}.pdf').is_file():
                sa.check_extracted(
                    drug,
                    grobid_url=grobid_url,
                    vision_backend=vb,
                    ollama_model=vm,
                    ollama_url=vu,
                    only_stems={stem},
                    force=True,
                    charts=False,
                )
            elif (
                not benchmark_mode
                and inv.source_format == 'abstract'
                and (pdir / f'{stem}.pdf').is_file()
            ):
                from pharmacolib.pk.extract_full import gather_text

                gather_text(drug_dir, stem, pdir / f'{stem}.pdf', 'grobid', grobid_url)
            _local_supplements(drug_dir, stem)
        except Exception as exc:
            # A damaged PDF/SI must not prevent the abstract route or other papers.
            print(f'[scholarv3] {stem}: local evidence preparation failed: {exc}', flush=True)
        old = state['papers'].get(stem, {})
        reader_keys = (
            'schema',
            'backend',
            'model',
            'prompt',
            'generation',
            'max_chars',
            'max_calls',
            'vision',
            'vision_model',
            'cross_check',
            'secondary_model',
            'manifest_sha256',
        )
        cached_profile = None
        if (
            not (force or force_screen or force_extract_pdf or old.get('error'))
            and old.get('profile')
            and old.get('inventory', {}).get('hashes') == inventory(drug_dir, stem).hashes
            and all(old.get('configuration', {}).get(k) == config.get(k) for k in reader_keys)
        ):
            cached_profile = old['profile']
        if cached_profile is None:
            if primary is None:
                primary = agent.make_backend(backend, model, ollama_url)
            if use_xcheck and secondary is None:
                secondary = agent.make_backend(backend, secondary_model, ollama_url)
        with agent.token_context(drug, 'scholarv3'):
            payload = run_paper(
                drug_dir,
                drug,
                stem,
                aliases,
                primary,
                domains=todo,
                config=config,
                max_calls=v3_max_calls,
                max_chars=v3_max_chars,
                acquire=not cached_only and not out_dir and not paper,
                vision=vmode,
                vision_backend=vb,
                vision_model=vm,
                vision_url=vu,
                grobid_url=grobid_url,
                secondary=secondary,
                negative_sample=int(digest(stem)[:8], 16) % 10 == 0,
                previous_pk=state['records'].get('pk', {}),
                cached_profile=cached_profile,
            )
        if not reviews:
            payload['secondary'] = []
        state = store.commit(stem, payload, todo)
        processed += 1
        if payload.get('error'):
            errors.append(f'{stem}: {payload["error"]}')
        if (
            not queue
            and not paper
            and not out_dir
            and not cached_only
            and not only_rejected
            and acquisition_round < max_iterations
            and (max_papers is None or len(seen) < max_papers)
        ):
            acquisition_round += 1
            new_stems, _aliases = unique_stems(drug_dir, paper_stems(drug_dir))
            fresh = [s for s in new_stems if s not in seen]
            if not fresh:
                # Widen only when retrieval produced no relevant evidence; extraction errors
                # remain local repair tasks. Process every new candidate before deciding again.
                any_relevant = any(
                    p.get('profile', {}).get('relevant') for p in state['papers'].values()
                )
                if not any_relevant:
                    sa.check_papers(
                        drug,
                        backend=backend,
                        model=model,
                        ollama_url=ollama_url,
                        max_results=max_results * acquisition_round,
                        force_requery=True,
                        hint='No relevant PK/PD/PGx evidence in the processed candidate set; seek additional primary studies.',
                    )
                    new_stems, _aliases = unique_stems(drug_dir, paper_stems(drug_dir))
                    fresh = [s for s in new_stems if s not in seen]
            queue = fresh[: max(0, max_papers - len(seen))] if max_papers is not None else fresh
    # Retire DOI/PMID aliases only after the chosen replacement has been committed.
    # A failed/missing replacement must not erase last-good evidence.
    for old_stem, target_stem in duplicate_aliases.items():
        if old_stem not in state['papers'] or target_stem not in state['papers']:
            continue
        target = state['papers'][target_stem]
        if target.get('error'):
            continue
        retired = tuple(d for d in domains if d in target.get('domains', {}))
        if retired:
            state = store.commit(
                old_stem,
                {
                    'superseded_by': target_stem,
                    'domains': {d: {'state': 'superseded', 'record_keys': []} for d in retired},
                    'records': {},
                    'validation': {},
                },
                retired,
            )
    if benchmark_mode:
        store.export_benchmark(pdir)
    usage = sa._persist_token_usage(drug, backend=backend, model=model)
    atomic_json(
        store.root / 'run.json',
        {
            'processed': processed,
            'errors': errors,
            'domains': domains,
            'configuration': config,
            'tokens': usage,
            'counts': status_counts(pdir),
            'gates': gate_counts(pdir),
            'duplicate_aliases': duplicate_aliases,
            'ledger': ledger(state),
            'search_state': (
                'candidate_set_exhausted' if max_papers is None else 'paper_budget_reached'
            ),
            'seconds': time.monotonic() - start,
        },
    )
    if timings_out is not None:
        timings_out['v3_extract'] = time.monotonic() - start
    gates = gate_counts(pdir)
    print(
        f'[scholarv3] {drug}: {processed} papers processed; {len(errors)} errors; {status_counts(pdir)}',
        flush=True,
    )
    print(f'[scholarv3] {drug}: gates blocking={gates["blocking"]} advisory={gates["advisory"]}',
          flush=True)
    if errors:
        # A paper that could not be read is a LOCAL repair task: it is committed as an error
        # record and named here. Raising instead made one unreadable paper of 178 fail the
        # whole drug — on 2026-09-22 that turned 116 extracted-but-held records into seven
        # FAILED drugs and a benchmark score of zero. PK_V3_STRICT_PAPERS=1 restores the old
        # behaviour for anyone who wants the run to stop.
        head = '; '.join(errors[:3]) + (f' (+{len(errors) - 3} more)' if len(errors) > 3 else '')
        if os.environ.get('PK_V3_STRICT_PAPERS', '').strip() in ('1', 'true', 'yes'):
            raise RuntimeError('scholarv3 paper failures: ' + head)
        print(f'[scholarv3] {drug}: {len(errors)} paper(s) could not be read — continuing: {head}',
              flush=True)
    return {k: r for d in domains for k, r in state['records'].get(d, {}).items()}


def extract_pk_params_variant(drug: str, **kwargs):
    """PK-only Python entry point; orchestration uses the independent-domain entry above."""
    return scholar_agent_extract(drug, pd=False, pgx=False, **kwargs)


if __name__ == '__main__':
    import sys
    from pharmacolib.pk.scholar_agent import main

    sys.argv[1:1] = ['--scholar-version', 'v3']
    main()
