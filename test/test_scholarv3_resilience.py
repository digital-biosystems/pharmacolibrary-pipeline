"""The 2026-09-22 qwen3.8 run produced 116 popPK records and scored zero: one unreadable
paper failed a whole drug, truncated answers were discarded whole, and every record was held
by gates that compare re-typed quotes character by character. These are those regressions."""
from pathlib import Path

import pytest

from pharmacolib.pk._scholarv3 import validate as v3validate
from pharmacolib.pk._scholarv3.evidence import fold_quote, quote_support
from pharmacolib.pk._scholarv3.reader import _salvage_json, _truncated


class _Inv:
    def __init__(self, text):
        self._text = text
        self.regions = {'tab_1': text}

    def source_text(self, evidence_id):
        return self._text if evidence_id == 'tab_1' else ''


# ── quote support ────────────────────────────────────────────────────────────────
def test_verbatim_quote_still_matches():
    inv = _Inv('CL/F (L/h/70 kg) 96.4')
    assert quote_support(inv, 'tab_1', 'CL/F (L/h/70 kg) 96.4') == (True, 'verbatim')


@pytest.mark.parametrize('quote', [
    'CL/F (L/h/70 kg) 96.4',        # non-breaking space
    'CL/F (L/h/70 kg) 96.4 ',            # trailing space
    'cl/f (l/h/70 kg) 96.4',             # case
])
def test_retyped_characters_still_support_the_quote(quote):
    inv = _Inv('CL/F (L/h/70 kg) 96.4')
    ok, how = quote_support(inv, 'tab_1', quote)
    assert ok and how in ('verbatim', 'folded', 'tokens')


def test_unicode_minus_matches_ascii_hyphen():
    inv = _Inv('eGFR exponent -0.489')
    assert quote_support(inv, 'tab_1', 'eGFR exponent −0.489')[0]


def test_invented_quote_is_still_rejected():
    inv = _Inv('CL/F (L/h/70 kg) 96.4')
    assert quote_support(inv, 'tab_1', 'clearance was 42 L/h in dogs') == (False, 'none')


def test_empty_quote_is_not_support():
    assert quote_support(_Inv('x'), 'tab_1', '   ') == (False, 'none')


def test_fold_quote_normalises_dashes_and_spaces():
    assert fold_quote('A−B C') == 'a-b c'


# ── truncation salvage ───────────────────────────────────────────────────────────
def test_salvage_keeps_the_complete_prefix_of_a_cut_answer():
    text = ('{"relevant": true, "reason": "r", "evidence_ids": ["tab_1"], "models": ['
            '{"domain": "pk", "estimate_type": "NCA", "analyte": "metformin"}, '
            '{"domain": "pk", "estimate_ty')
    profile = _salvage_json(text)
    assert profile is not None and len(profile.models) == 1
    assert profile.models[0].analyte == 'metformin'


def test_salvage_returns_none_when_nothing_parses():
    assert _salvage_json('{"relev') is None


def test_truncation_is_told_apart_from_a_wrong_shape():
    from pydantic import ValidationError
    from pharmacolib.pk._scholarv3.schema import Profile
    try:
        Profile.model_validate_json('{"relevant": true, "reason": "r", "models": [')
    except ValidationError as exc:
        assert _truncated(exc)
    try:
        Profile.model_validate_json('{"relevant": "not-a-bool", "reason": "r"}')
    except ValidationError as exc:
        assert not _truncated(exc)


# ── flag severity ────────────────────────────────────────────────────────────────
def _record(flags, **kw):
    rec = {
        'identity_supported': True,
        'interpretation_flags': list(flags),
        'parameters': [],
        'context_evidence': {'supported': True},
        'species': 'human',
        'system': 'clinical',
        'topology_template': 'unknown',
        'driver': {'kind': 'dose'},
    }
    rec.update(kw)
    return rec


def _blocking(rec, domain='pgx'):
    out = v3validate.validate_record(rec, domain)
    wrapper = v3validate.FILES[domain][2]
    return out[wrapper]['blocking_reasons'], out[wrapper].get('advisory_reasons', [])


def test_a_label_the_checker_could_not_refind_is_advisory():
    blocking, advisory = _blocking(_record(['unsupported_parameter_label:CL/F']))
    assert 'binding' not in blocking
    assert 'binding_advisory' in advisory


def test_a_value_not_in_its_quote_still_blocks():
    blocking, _ = _blocking(_record(['unsupported_value:CL']))
    assert 'binding' in blocking


def test_a_cross_reading_value_disagreement_blocks():
    blocking, _ = _blocking(_record(['independent_source_or_identity_disagreement']))
    assert 'binding' in blocking


def test_inferred_study_context_does_not_block():
    """An inferred human/clinical context passes, but is marked advisory and says 'inferred'
    in its note, so a curator can tell it apart from a quoted one."""
    rec = _record([], context_evidence={'supported': False}, context_inferred='inferred:species,system')
    blocking, _ = _blocking(rec)
    assert 'study_context' not in blocking
    out = v3validate.validate_record(rec, 'pgx')[v3validate.FILES['pgx'][2]]
    ctx = [c for c in out['checks'] if c['id'] == 'study_context'][0]
    assert ctx['status'] == 'pass' and ctx['severity'] == 'advisory' and 'inferred' in ctx['note']


def test_unknown_species_still_blocks_without_inference():
    rec = _record([], species='unknown', system='unknown', context_evidence={'supported': False})
    blocking, _ = _blocking(rec)
    assert 'study_context' in blocking


# ── the gate histogram ───────────────────────────────────────────────────────────
def test_gate_counts_names_what_blocked_a_run(tmp_path):
    from pharmacolib.pk._scholarv3.store import Store, gate_counts, FILES
    pdir = tmp_path / 'papers'
    pdir.mkdir()
    store = Store(pdir)
    store.commit('Paper_2020', {
        'records': {'pk': {'Paper_2020': {'stem': 'Paper_2020'}}},
        'validation': {'pk': {'Paper_2020': {FILES['pk'][2]: {
            'provisional_status': 'needs_review',
            'blocking_reasons': ['study_context', 'ontology:abc'],
            'advisory_reasons': ['binding_advisory'],
        }}}},
        'domains': {'pk': {'state': 'done', 'record_keys': ['Paper_2020']}},
    }, ('pk',))
    gates = gate_counts(pdir)
    assert gates['blocking']['study_context'] == 1
    assert gates['blocking']['ontology'] == 1
    assert gates['advisory']['binding_advisory'] == 1
