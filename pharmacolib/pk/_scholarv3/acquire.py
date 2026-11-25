"""Targeted acquisition actions, restricted to the requested paper or verified citations."""

from __future__ import annotations

from pathlib import Path
from .evidence import load_yaml


def full_text(drug_dir: Path, stem: str):
    from pharmacolib.literature.download import process_article

    meta = load_yaml(drug_dir / 'papers' / f'{stem}_metadata.yaml')
    if not (meta.get('doi') or meta.get('pmid')):
        return 'no_resolvable_identifier'
    return process_article(meta, drug_dir / 'papers', force=False)


def cited_primary(drug_dir: Path, citation: dict):
    from pharmacolib.literature.download import process_article

    doi = citation.get('doi') or ''
    pmid = citation.get('pmid') or citation.get('pubmed') or ''
    if not doi and not pmid:
        return 'no_resolvable_identifier'
    # process_article matches an existing DOI/PMID before assigning a slot.
    return process_article(
        {
            'doi': doi,
            'pmid': pmid,
            'title': citation.get('text', ''),
            'authors': 'CitedPrimary',
            'year': '0000',
        },
        drug_dir / 'papers',
        force=False,
    )
