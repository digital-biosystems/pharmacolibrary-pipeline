"""Evidence-integrity and adaptive orchestration regressions from the Astra audit."""

from pathlib import Path
import json

import pytest

from pharmacolib.pk._scholarv3.evidence import Inventory, inventory, grid
from pharmacolib.pk._scholarv3.tables import Table, facts, number
from pharmacolib.pk._scholarv3.schema import Profile, ModelSpec, Binding, Claim, Compound
from pharmacolib.pk._scholarv3.interpret import build_records, resolve_drivers
from pharmacolib.pk._scholarv3.validate import validate_all
from pharmacolib.pk._scholarv3.units import dimension, quantity
from pharmacolib.pk._scholarv3.control import parse_runs, linear_odes
from pharmacolib.pk._scholarv3.store import Store
from pharmacolib.pk import scholarv3, scholar_agent


def evidence(table):
    return Inventory(
        'Paper_2025',
        '10.123/paper',
        'full_text',
        regions={table.id: table.render()},
        tables={table.id: table},
        hashes={'table': 'one'},
    )


def profile(*models, compounds=()):
    return Profile(
        relevant=True,
        reason='fitted evidence',
        evidence_ids=['table'],
        models=list(models),
        compounds=list(compounds),
    )


def pk_spec(**kw):
    return ModelSpec(
        domain='pk',
        analyte='drug',
        estimate_type='fitted_population',
        species='human',
        system='clinical',
        **kw
    )


def test_dedicated_units_preserved_and_never_70kg_scaled():
    inv = evidence(
        Table(
            'table',
            'Final population model',
            [['Parameter', 'Unit', 'Estimate'], ['CL', 'L/h/kg', '0.18'], ['V1', 'L/kg', '0.12']],
        )
    )
    fs = facts(inv.tables['table'])
    assert [f['unit_verbatim'] for f in fs] == ['L/h/kg', 'L/kg']
    result = build_records('drug', [], inv, profile(pk_spec(bindings=[Binding(table_id='table')])))
    rec = result['records']['pk']['Paper_2025']
    assert len(rec['parameters']) == 2
    assert all(p['value_si'] is None and p['normalization'] for p in rec['parameters'])
    assert rec['parameters'][1]['value_si_normalized'] == pytest.approx(0.00012)


def test_ci_bounds_and_sir_do_not_become_estimates():
    table = Table(
        'table',
        'Final pharmacokinetic parameter estimates',
        [
            [
                'Parameter',
                'Description',
                'Parameter estimate',
                'Parameter estimate',
                'SIR results',
                'SIR results',
            ],
            ['', '', 'Median', '95% CI', 'Median', '95% CI'],
            ['CLcod', 'Codeine clearance (L/h)', '110', '(59.6–160.4)', '108.9', '(80.9–137.6)'],
        ],
    )
    fs = facts(table)
    primary = [f for f in fs if f['statistic'] == 'estimate']
    assert len(primary) == 1
    assert primary[0]['value'] == '110'
    assert primary[0]['unit_verbatim'] == 'L/h'
    assert primary[0]['interval'] == ['59.6', '160.4']
    assert number('0,18')['value'] == '0.18'
    assert number('(1.2-3.4)')['value'] is None


def test_three_compartments_and_route_parameters_survive():
    table = Table(
        'table',
        'Final pharmacokinetic model',
        [
            ['Parameter', 'Unit', 'Estimate'],
            ['V1', 'L', '10'],
            ['V2', 'L', '20'],
            ['V3', 'L', '30'],
            ['CL', 'L/h', '5'],
            ['Q 1', 'L/h', '2'],
            ['Q 2', 'L/h', '1'],
            ['ka po', '1/h', '0.6'],
            ['ka sc', '1/h', '0.31'],
            ['T lagpo', 'h', '0.25'],
            ['T lagsc', 'h', '0.06'],
        ],
    )
    inv = evidence(table)
    result = build_records('drug', [], inv, profile(pk_spec(bindings=[Binding(table_id='table')])))
    rec = result['records']['pk']['Paper_2025']
    assert len(rec['parameters']) == 10
    assert rec['topology_template'] == '3C'
    assert {p['identity']['edge'] for p in rec['parameters'] if p['identity']['edge']} == {
        'central-peripheral1',
        'central-peripheral2',
    }
    ka = [p for p in rec['parameters'] if p['parameter_id'] == 'Q49']
    assert {p['identity']['route'] for p in ka} == {'oral', 'subcutaneous'}


def test_nca_not_promoted_by_companion_table():
    inv = evidence(
        Table(
            'table',
            'Non-compartmental analysis of six cats',
            [['Parameter', 'Unit', 'Median'], ['CL', 'L/h', '5'], ['V', 'L', '20']],
        )
    )
    result = build_records('drug', [], inv, profile(pk_spec(bindings=[Binding(table_id='table')])))
    verdict = validate_all(result['records'])
    rec = result['records']['pk']['Paper_2025']
    assert not rec['parameters']
    assert rec['status'] != 'extracted'
    obs = pk_spec(bindings=[Binding(table_id='table')]).model_copy(update={'estimate_type': 'NCA'})
    result = build_records('drug', [], inv, profile(obs))
    assert not result['records']['pk'] and result['observations']


def test_molarity_is_concentration_and_micrometre_is_length():
    for u in ('μM', 'uM', 'µM', 'nM', 'mM', 'µmol/L'):
        assert dimension(u) == '[substance] / [length] ** 3'
    assert quantity(1, 'μM')['value_si'] == pytest.approx(0.001)
    assert dimension('μm') == '[length]'


def test_gene_blocks_not_overwritten_and_exposure_never_inverted():
    table = Table(
        'table',
        'Genotype pharmacokinetic associations',
        [
            ['Genotype', 'N', 'AUC72/DW (h*ng*kg/mL*mg)'],
            ['CYP2D6', '', ''],
            ['NM', '35', '2106.89'],
            ['IM', '21', '2166.75'],
            ['SLC22A1 rs34059508', '', ''],
            ['G/G', '66', '2110.77'],
            ['G/A', '3', '2638.62'],
            ['CYP3A4', '', ''],
            ['NM', '64', '2128.17'],
            ['IM', '5', '2231.76'],
        ],
    )
    inv = evidence(table)
    specs = [
        ModelSpec(
            domain='pgx',
            analyte='drug',
            estimate_type='observed_exposure',
            gene=g,
            bindings=[Binding(table_id='table', columns=[2])],
        )
        for g in ('CYP2D6', 'SLC22A1', 'CYP3A4')
    ]
    result = build_records('drug', [], inv, profile(*specs))
    recs = list(result['records']['pgx'].values())
    assert [[f['phenotype'] for f in r['observations']] for r in recs] == [
        ['NM', 'IM'],
        ['G/G', 'G/A'],
        ['NM', 'IM'],
    ]
    assert recs[0]['observations'][0]['value'] == '2106.89'
    assert recs[2]['observations'][0]['value'] == '2128.17'
    assert all(not r['theta'] and not r['exposure_inverted'] for r in recs)


def test_empty_off_target_pd_stays_rejected():
    inv = Inventory(
        'Paper', 'doi', 'full_text', regions={'text': 'zafirlukast inhibits the response'}
    )
    spec = ModelSpec(
        domain='pd',
        analyte='zafirlukast',
        estimate_type='assay',
        response='PPAR',
        driver_kind='assay_concentration',
        driver_unit='μM',
    )
    result = build_records('montelukast', [], inv, profile(spec))
    validate_all(result['records'])
    rec = next(iter(result['records']['pd'].values()))
    assert rec['status'] == 'rejected' and not rec['readiness']['simulation_ready']


def test_assay_binding_preserves_cell_line_time_and_sd():
    table = Table(
        'table',
        'IC50 in cell lines',
        [
            ['Exposure (h)', 'HEK293T', 'Vero E6'],
            ['24', '92.2 ± 0.8', '92.39 ± 3.8'],
            ['48', '35.3 ± 4.0', '38.80 ± 2.5'],
        ],
        note='Mean ± SD; IC50 (μM)',
    )
    inv = evidence(table)
    spec = ModelSpec(
        domain='pd',
        analyte='drug',
        estimate_type='assay',
        response='cell viability',
        analysis='HEK293T 24h',
        driver_kind='assay_concentration',
        driver_unit='μM',
        bindings=[Binding(table_id='table', rows=[1], columns=[1])],
    )
    result = build_records('drug', [], inv, profile(spec))
    rec = next(iter(result['records']['pd'].values()))
    assert len(rec['parameters']) == 1
    assert rec['parameters'][0]['uncertainty']['kind'] == 'SD'
    assert rec['parameters'][0]['rse_percent'] is None
    resolve_drivers(
        result['records'], inv, {'other': {'measured_compound': 'drug', 'status': 'extracted'}}
    )
    assert rec['driver']['kind'] == 'conc_no_pk'


def test_prose_values_require_own_paper_quote():
    inv = Inventory('Paper', 'doi', 'abstract', regions={'abstract': 'The clearance was 5 L/h.'})
    spec = pk_spec(
        claims=[
            Claim(evidence_id='Donor:review', quote='Volume 20 L', label='V', value='20', unit='L')
        ]
    )
    result = build_records('drug', [], inv, profile(spec))
    assert not result['records']['pk']['Paper']['parameters']
    assert result['records']['pk']['Paper']['interpretation_flags']


def test_nonlinear_solver_is_not_nonlinear_kinetics_and_runs_separate():
    code = '$PROBLEM PK\n$SUBROUTINE ADVAN6\n$PK\nCL=THETA(1)\n$DES\nDADT(1)=-KA*A(1)\nDADT(2)=KA*A(1)-KE*A(2)\n$THETA\n(0, 1742.83)\n'
    runs = parse_runs(code + code.replace('1742.83', '57013.5'), 'supplement')
    assert len(runs) == 2
    assert all(r['linear_in_states'] is True for r in runs)
    assert runs[0]['initial_estimates'][0]['value'] == '1742.83'
    assert not runs[0]['final_estimates']
    assert linear_odes('DADT(1)=-VMAX*A(1)/(KM+A(1))') is False


def test_generation_replaces_all_keys_for_paper_preserves_other_domains(tmp_path):
    store = Store(tmp_path)

    def payload(domain, key):
        return {
            'records': {domain: {key: {'stem': 'Paper', 'parameters': []}}},
            'validation': {domain: {key: {'status': 'one'}}},
            'domains': {domain: {'state': 'complete'}},
        }

    store.commit('Paper', payload('pk', 'Paper::old'), ('pk',))
    store.commit('Paper', payload('pd', 'Paper::response'), ('pd',))
    store.commit('Paper', payload('pk', 'Paper::new'), ('pk',))
    state = store.read()
    assert set(state['records']['pk']) == set(state['validation']['pk']) == {'Paper::new'}
    assert 'Paper::response' in state['records']['pd']
    assert len(list((store.root / 'generations').iterdir())) == 3
    assert not (tmp_path / '_interpretv2.yaml').exists()


def test_failed_force_attempt_preserves_last_good_generation(tmp_path):
    store = Store(tmp_path)
    store.commit(
        'Paper',
        {
            'records': {'pk': {'Paper': {'stem': 'Paper', 'value': 5}}},
            'validation': {'pk': {'Paper': {}}},
            'domains': {'pk': {'state': 'complete'}},
        },
        ('pk',),
    )
    store.commit(
        'Paper',
        {
            'error': 'host unavailable',
            'records': {'pk': {}},
            'validation': {'pk': {}},
            'domains': {'pk': {'state': 'unresolved'}},
        },
        ('pk',),
    )
    assert store.read()['records']['pk']['Paper']['value'] == 5
    assert store.read()['papers']['Paper']['domains']['pk']['state'] == 'unresolved'


def test_v2_default_and_variant_tag_are_unchanged():
    import inspect

    assert (
        inspect.signature(scholar_agent.scholar_agent_extract).parameters['scholar_version'].default
        == 'v2'
    )
    assert (
        scholar_agent.bench_tag('ollama', 'qwen3.8:27b-mtp-q8_0') == 'ollama__qwen3_8_27b_mtp_q8_0'
    )
    assert (
        scholar_agent.bench_tag('ollama', 'qwen3.8:27b-mtp-q8_0', 'v3')
        == 'v3__ollama__qwen3_8_27b_mtp_q8_0'
    )


class FakeBackend:
    def __init__(self, *answers):
        self.answers = list(answers)
        self.calls = 0

    def complete_json(self, system, user, schema):
        self.calls += 1
        return self.answers[min(self.calls - 1, len(self.answers) - 1)].model_dump_json()


def test_negative_replaces_stale_work_without_recovery(tmp_path):
    (tmp_path / 'papers').mkdir()
    (tmp_path / 'papers' / 'Paper_metadata.yaml').write_text(
        'title: outcome study\nabstract: Exposure and outcomes only.\n'
    )
    negative = Profile(relevant=False, reason='outcomes only', evidence_ids=['abstract'])
    backend = FakeBackend(negative)
    result = scholarv3.run_paper(tmp_path, 'drug', 'Paper', [], backend, vision='off')
    assert backend.calls == 1 and not any(result['records'].values())
    assert result['domains']['pk']['state'] == 'irrelevant'


def test_pdf_independent_single_paper_and_cache_domain_completion(tmp_path, monkeypatch):
    root = tmp_path / 'kb'
    d = root / 'drugs' / 'drug_test'
    p = d / 'papers'
    p.mkdir(parents=True)
    (d / 'sources').mkdir()
    (d / 'sources' / 'atc.yaml').write_text('name: test\n')
    (d / 'manifest.yaml').write_text('generic_name: test\n')
    (p / 'Paper_metadata.yaml').write_text('title: outcomes\nabstract: Only outcomes.\n')
    monkeypatch.setenv('PHARMACOLIB_KB_ROOT', str(root))
    monkeypatch.setenv('PK_SCHOLAR_XCHECK', '0')
    backend = FakeBackend(Profile(relevant=False, reason='outcomes', evidence_ids=['abstract']))
    monkeypatch.setattr(scholarv3.agent, 'make_backend', lambda *a, **k: backend)
    scholarv3.scholar_agent_extract('test', paper='Paper', pd=False, pgx=False, vision='off')
    assert backend.calls == 1
    scholarv3.scholar_agent_extract('test', paper='Paper', pd=False, pgx=False, vision='off')
    assert backend.calls == 1
    scholarv3.scholar_agent_extract('test', paper='Paper', pk=False, pgx=False, vision='off')
    assert backend.calls == 1  # the shared profile already classified all three domains
    assert 'pd' in Store(p).read()['papers']['Paper']['domains']
    assert not (p / '_interpretv2.yaml').exists()


def test_benchmark_isolated_and_all_three_projections(tmp_path, monkeypatch):
    root = tmp_path / 'kb'
    d = root / 'drugs' / 'drug_test'
    p = d / 'papers'
    p.mkdir(parents=True)
    (d / 'sources').mkdir()
    (d / 'sources' / 'atc.yaml').write_text('name: test\n')
    (d / 'manifest.yaml').write_text('generic_name: test\n')
    (p / 'Paper_metadata.yaml').write_text('title: outcomes\nabstract: Only outcomes.\n')
    (p / '_interpretv2.yaml').write_text('USER_RECORD: {}\n')
    (p / 'Paper_supplement').mkdir()
    (p / 'Paper_supplement' / 'model.ctl').write_text('$PROBLEM empty\n')
    monkeypatch.setenv('PHARMACOLIB_KB_ROOT', str(root))
    backend = FakeBackend(Profile(relevant=False, reason='outcomes', evidence_ids=['abstract']))
    monkeypatch.setattr(scholarv3.agent, 'make_backend', lambda *a, **k: backend)
    summary = scholar_agent.scholar_benchmark(
        'test',
        out_root=str(tmp_path / 'benchmark'),
        scholar_version='v3',
        backend='ollama',
        model='fake',
        vision='off',
    )
    assert summary['error'] is None
    assert summary['tag'] == 'v3__ollama__fake'
    assert (p / '_interpretv2.yaml').read_text() == 'USER_RECORD: {}\n'
    assert not (p / 'scholarv3').exists()
    overlay = tmp_path / 'benchmark' / 'v3__ollama__fake' / 'kb' / 'drugs' / 'drug_test' / 'papers'
    assert (overlay / '_interpretv2.yaml').exists()
    assert (overlay / '_interpretpd.yaml').exists()
    assert (overlay / '_interpretpgx.yaml').exists()
    assert (overlay / 'Paper_supplement' / 'model.ctl').is_file()


def test_budget_error_is_retryable_not_irrelevant(tmp_path):
    (tmp_path / 'papers').mkdir()
    (tmp_path / 'papers' / 'Paper_metadata.yaml').write_text(
        'title: model\nabstract: CL = 5 L/h.\n'
    )

    class Broken:
        def complete_json(self, *args):
            return '{}'

    result = scholarv3.run_paper(tmp_path, 'drug', 'Paper', [], Broken(), vision='off')
    assert result['error']
    assert all(w['state'] == 'unresolved' for w in result['domains'].values())


def test_valid_abstract_fit_and_recovery_share_grounding(tmp_path):
    p = tmp_path / 'papers'
    p.mkdir()
    text = 'In healthy human adults the fitted clearance CL was 5 L/h and volume V1 was 20 L.'
    (p / 'Paper_metadata.yaml').write_text('title: Population model\nabstract: ' + text + '\n')
    spec = pk_spec(
        family='1C',
        context_evidence_id='abstract',
        context_quote=text,
        claims=[
            Claim(evidence_id='abstract', quote=text, label='CL', value='5', unit='L/h'),
            Claim(evidence_id='abstract', quote=text, label='V1', value='20', unit='L'),
        ],
    )
    incomplete = spec.model_copy(update={'claims': spec.claims[:1]})
    backend = FakeBackend(
        profile(incomplete).model_copy(update={'evidence_ids': ['abstract']}),
        profile(spec).model_copy(update={'evidence_ids': ['abstract']}),
    )
    result = scholarv3.run_paper(tmp_path, 'drug', 'Paper', [], backend, vision='off')
    assert backend.calls == 2
    rec = result['records']['pk']['Paper']
    assert rec['status'] == 'extracted'
    assert rec['readiness']['simulation_ready']
    assert rec['provenance']['source'] == 'abstract'
    assert rec['estimate_type'] == 'fitted_population'
    assert result['actions'][1]['action'] == 'contextual_recovery'


def test_metabolite_relation_requires_source_support():
    table = Table(
        'table',
        'Final oxypurinol PK',
        [['Parameter', 'Unit', 'Estimate'], ['CL/Fm', 'L/h', '1.74'], ['V/Fm', 'L', '57']],
    )
    evidence_inv = evidence(table)
    evidence_inv.regions['relation'] = 'Allopurinol is converted to its metabolite oxypurinol.'
    spec = pk_spec(bindings=[Binding(table_id='table')]).model_copy(
        update={'analyte': 'oxypurinol'}
    )
    compound = Compound(
        name='oxypurinol',
        parent='allopurinol',
        role='metabolite',
        evidence_id='relation',
        quote=evidence_inv.regions['relation'],
    )
    built = build_records('allopurinol', [], evidence_inv, profile(spec, compounds=[compound]))
    assert built['records']['pk']['Paper_2025']['identity_supported']
    compound.quote = 'invented metabolite relation'
    built = build_records('allopurinol', [], evidence_inv, profile(spec, compounds=[compound]))
    assert not built['records']['pk']['Paper_2025']['identity_supported']


def test_control_initial_value_cannot_become_fitted_parameter():
    inv = Inventory('Paper', 'doi', 'full_text', regions={'supplement:code': '$THETA 5 ; CL L/h'})
    spec = pk_spec(
        claims=[
            Claim(
                evidence_id='supplement:code',
                quote='$THETA 5 ; CL L/h',
                label='CL',
                value='5',
                unit='L/h',
            )
        ]
    )
    built = build_records('drug', [], inv, profile(spec))
    assert not built['records']['pk']['Paper']['parameters']
    assert (
        'code_value_not_explicit_final_estimate:CL'
        in built['records']['pk']['Paper']['interpretation_flags']
    )


def test_set_forwards_v3_and_budget_to_benchmark(tmp_path, monkeypatch):
    from pharmacolib.pk import scholar_agent_set as sas

    directory = tmp_path / 'drug_test'
    directory.mkdir()
    monkeypatch.setattr(sas.paths, 'resolve_source_dirs', lambda _: [directory])
    captured = {}

    def benchmark(name, **kw):
        captured.update(kw)
        return {
            'drug': 'drug_test',
            'records': 0,
            'tag': 'v3__ollama__fake',
            'timings_s': {},
            'error': None,
        }

    monkeypatch.setattr(sas, 'scholar_benchmark', benchmark)
    result = sas.scholar_agent_set(
        source='ddd',
        benchmark=True,
        out_root=str(tmp_path / 'benchmark'),
        scholar_version='v3',
        backend='ollama',
        model='fake',
        v3_max_calls=2,
        vision='off',
    )
    assert captured['scholar_version'] == 'v3' and captured['v3_max_calls'] == 2
    assert result['errors'] == 0
    assert (tmp_path / 'benchmark' / 'v3__ollama__fake' / 'summary.json').is_file()


def test_body_weight_normalization_is_not_a_unitless_absolute():
    q = quantity(0.18, 'L/kg·h')
    assert q['normalization']
    assert q['value_si'] is None
    assert q['value_si_normalized'] == pytest.approx(0.18 / 3.6e6)
    assert quantity(33, '%')['value_si'] == pytest.approx(0.33)


def test_dispensing_volume_not_promoted_by_correct_dimension():
    text = 'A transfer volume per pin of 17 nL was used.'
    inv = Inventory('Paper', 'doi', 'full_text', regions={'methods': text})
    spec = pk_spec(
        claims=[Claim(evidence_id='methods', quote=text, label='volume', value='17', unit='nL')]
    )
    result = build_records('levothyroxine', [], inv, profile(spec))
    assert not result['records']['pk']['Paper']['parameters']


def test_merged_xml_cells_keep_origin_and_header_path():
    from xml.etree import ElementTree as ET

    el = ET.fromstring('''<table xmlns="http://www.tei-c.org/ns/1.0">
      <row><cell rows="2">Parameter</cell><cell cols="2">Estimate</cell></row>
      <row><cell>Median</cell><cell>95% CI</cell></row>
      <row><cell>CL (L/h)</cell><cell>110</cell><cell>(59.6–160.4)</cell></row>
    </table>''')
    rows, origins = grid(el)
    table = Table('arbitrary-id', 'Final model', rows, coordinates=origins)
    assert origins['1:0'] == [0, 0]
    primary = [f for f in facts(table) if f['statistic'] == 'estimate']
    assert len(primary) == 1 and primary[0]['value'] == '110'
    assert primary[0]['column_path'] == 'Estimate / Median'


def test_actual_same_paper_driver_claim_is_required():
    inv = Inventory(
        'Paper',
        'doi',
        'full_text',
        regions={'methods': 'Response used model_1 predicted drug concentration.'},
    )
    record = {
        'population': 'adults',
        'species': 'human',
        'interpretation_flags': [],
        'driver': {
            'experimental_kind': 'predicted_concentration',
            'kind': 'not_resolved',
            'driver_compound': 'drug',
        },
        'driver_claim': {
            'model': 'model_1',
            'citation': '',
            'evidence_id': 'methods',
            'quote': inv.regions['methods'],
        },
    }
    pk = {
        'model_id': 'model_1',
        'measured_compound': 'drug',
        'population': 'adults',
        'species': 'human',
        'status': 'extracted',
    }
    rs = {'pk': {'Paper': pk}, 'pd': {'response': record}, 'pgx': {}}
    resolve_drivers(rs, inv)
    assert record['driver']['pk_stem'] == 'Paper'
    assert record['driver']['resolved_via'] == 'verified_model_use'


def test_v3_out_dir_cannot_overwrite_canonical_v2(tmp_path, monkeypatch):
    root = tmp_path / 'kb'
    d = root / 'drugs' / 'drug_test'
    p = d / 'papers'
    p.mkdir(parents=True)
    (d / 'sources').mkdir()
    (d / 'sources' / 'atc.yaml').write_text('name: test\n')
    (p / '_interpretv2.yaml').write_text('USER_RECORD: {}\n')
    monkeypatch.setenv('PHARMACOLIB_KB_ROOT', str(root))
    with pytest.raises(ValueError, match='--benchmark'):
        scholarv3.scholar_agent_extract('test', out_dir=str(p))
    assert (p / '_interpretv2.yaml').read_text() == 'USER_RECORD: {}\n'


def test_reported_theta_is_not_linked_as_a_structural_phenotype():
    table = Table(
        'table',
        'CYP2D6 fitted covariate effects',
        [['Phenotype', 'Estimate'], ['NM', '0'], ['PM', '-0.5']],
    )
    inv = evidence(table)
    context = 'Healthy human adults. NM was the reference group for CL/F.'
    inv.regions['context'] = context
    spec = ModelSpec(
        domain='pgx',
        analyte='drug',
        estimate_type='reported_theta',
        species='human',
        system='clinical',
        gene='CYP2D6',
        target='CL/F',
        reference='NM',
        effect_form='categorical_fractional',
        context_evidence_id='context',
        context_quote=context,
        reference_evidence_id='context',
        reference_quote=context,
        bindings=[Binding(table_id='table', columns=[1])],
    )
    result = build_records('drug', [], inv, profile(spec))
    validate_all(result['records'])
    rec = next(iter(result['records']['pgx'].values()))
    assert rec['theta'] == {'NM': '0', 'PM': '-0.5'}
    assert rec['status'] == 'extracted'
    assert all(p['parameter_id'] == 'Q900' for p in rec['parameters'])


def test_pd_cross_response_cell_reuse_routes_to_review():
    table = Table(
        'table', 'IC50 (μM) of cell viability', [['Parameter', 'Estimate'], ['IC50 (μM)', '5']]
    )
    inv = evidence(table)
    specs = [
        ModelSpec(
            domain='pd',
            analyte='drug',
            estimate_type='assay',
            response=r,
            bindings=[Binding(table_id='table', rows=[1], columns=[1])],
        )
        for r in ('cell viability', 'protease activity')
    ]
    result = build_records('drug', [], inv, profile(*specs))
    assert all(
        any('incompatible_responses' in f for f in r['interpretation_flags'])
        for r in result['records']['pd'].values()
    )


def test_review_values_are_secondary_even_if_reader_calls_them_fitted():
    table = Table(
        'table',
        'Literature summary',
        [['Parameter', 'Unit', 'Value'], ['CL', 'L/h', '5'], ['V1', 'L', '20']],
    )
    inv = evidence(table)
    proposed = profile(pk_spec(bindings=[Binding(table_id='table')]))
    proposed.paper_type = 'review'
    result = build_records('drug', [], inv, proposed)
    assert not result['records']['pk']
    assert result['secondary'][0]['estimate_type'] == 'secondary'


def test_crosscheck_disagreement_preserves_primary_values_and_demotes(tmp_path):
    p = tmp_path / 'papers'
    p.mkdir()
    text = 'Healthy human adults: CL 5 L/h, V1 20 L; alternative analysis CL 6 L/h.'
    (p / 'Paper_metadata.yaml').write_text(json.dumps({'abstract': text}))

    def answer(cl):
        spec = pk_spec(
            family='1C',
            context_evidence_id='abstract',
            context_quote=text,
            claims=[
                Claim(evidence_id='abstract', quote=text, label='CL', value=cl, unit='L/h'),
                Claim(evidence_id='abstract', quote=text, label='V1', value='20', unit='L'),
            ],
        )
        return profile(spec).model_copy(update={'evidence_ids': ['abstract']})

    primary, secondary = FakeBackend(answer('5')), FakeBackend(answer('6'))
    result = scholarv3.run_paper(
        tmp_path,
        'drug',
        'Paper',
        [],
        primary,
        vision='off',
        secondary=secondary,
        negative_sample=True,
    )
    rec = result['records']['pk']['Paper']
    assert rec['parameters'][0]['value'] == '5'
    assert rec['cross_check']['disagreements']
    assert rec['status'] == 'needs_review'


def test_code_final_output_compares_only_explicit_matching_run_and_units():
    from pharmacolib.pk._scholarv3.reconcile import annotate_models

    code = (
        '$PROBLEM PK\n$PK\nCL=THETA(1) ; clearance\n$THETA\n5\n'
        'FINAL PARAMETER ESTIMATES\nTHETA(1) = 6 (L/h)\n'
    )
    runs = parse_runs(code, 'supplement:run.lst')
    table = Table(
        'table',
        'Final PK model',
        [['Parameter', 'Unit', 'Estimate'], ['CL', 'L/h', '5'], ['V1', 'L', '20']],
    )
    result = build_records(
        'drug',
        [],
        evidence(table),
        profile(pk_spec(control_run_id=runs[0]['run_id'], bindings=[Binding(table_id='table')])),
    )
    annotate_models(result['records'], runs)
    assert any(
        'final_code_table_disagreement' in f
        for f in result['records']['pk']['Paper_2025']['interpretation_flags']
    )


def test_explicit_reference_weight_unit_keeps_reference_without_evaluating_person():
    result = quantity(28, 'L/h/70 kg')
    assert result['unit_parse'] == 'parsed'
    assert result['normalization']['reference_value'] == 70
    assert result['value_si'] is None
    assert result['value_si_normalized'] == pytest.approx(28 / 70 / 3.6e6)


def test_cited_driver_requires_reference_in_model_use_paragraph():
    inv = Inventory(
        'Paper',
        'doi',
        'full_text',
        regions={'methods': 'We used model_1 for drug.'},
        citations={'b1': {'doi': '10.1/cited'}},
    )
    rec = {
        'population': 'adults',
        'species': 'human',
        'interpretation_flags': [],
        'driver': {
            'experimental_kind': 'predicted_concentration',
            'kind': 'not_resolved',
            'driver_compound': 'drug',
        },
        'driver_claim': {
            'model': 'model_1',
            'citation': 'b1',
            'evidence_id': 'methods',
            'quote': inv.regions['methods'],
        },
    }
    rs = {'pk': {}, 'pd': {'response': rec}, 'pgx': {}}
    other = {
        'Cited': {
            'paper_id': '10.1/cited',
            'model_id': 'model_1',
            'measured_compound': 'drug',
            'population': 'adults',
            'species': 'human',
            'status': 'extracted',
        }
    }
    resolve_drivers(rs, inv, other)
    assert rec['driver']['kind'] == 'not_resolved'
    rec['interpretation_flags'].clear()
    inv.reference_links['methods'] = ['b1']
    resolve_drivers(rs, inv, other)
    assert rec['driver']['kind'] == 'cited_pk'


def test_v3_failed_benchmark_cannot_score_last_good_records(tmp_path):
    store = Store(tmp_path)
    store.commit(
        'Paper',
        {
            'records': {'pk': {'Paper': {'stem': 'Paper'}}},
            'validation': {'pk': {'Paper': {}}},
            'domains': {'pk': {'state': 'complete'}},
        },
        ('pk',),
    )
    store.commit('Paper', {'error': 'failed', 'domains': {'pk': {'state': 'unresolved'}}}, ('pk',))
    store.export_benchmark(tmp_path)
    assert json.loads((tmp_path / '_interpretv2.yaml').read_text()) == {}
    assert store.read()['records']['pk']  # preserved for retry/history, not benchmark success
