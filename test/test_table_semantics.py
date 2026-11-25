"""General table invariants and offline producer checks (not frozen-cache replay)."""

import copy
import json
from xml.etree import ElementTree as ET

import pytest

from pharmacolib.pk import scholarv2 as v2, scholarpd, scholarpgx
from pharmacolib.pk.table_semantics import (
    PARSER_VERSION, Table, facts, from_export, from_markdown, from_rows, from_xml,
    header_count, header_paths, number, quality, select_representation,
)
from pharmacolib.pk.table_semantics import _column_role
from pharmacolib.pk._scholarv3.evidence import Inventory


def estimates(table):
    return [f for f in facts(table) if f['statistic'] == 'estimate']


def tei(body, caption='Table 2 Final model parameters', note=''):
    return ET.fromstring(f'<TEI xmlns="http://www.tei-c.org/ns/1.0"><text><body>'
                         f'<figure type="table" xml:id="arbitrary-id"><head>{caption}</head>'
                         f'<note>{note}</note><table>{body}</table></figure></body></text></TEI>')


def table_xml(rows):
    return ''.join('<row>' + ''.join(f'<cell>{c}</cell>' for c in r) + '</row>' for r in rows)


def test_unit_column_is_metadata_and_origin_is_the_original_data_row():
    rows = [['CL', 'L/h', '5'], ['V', 'L', '20']]
    saved = copy.deepcopy(rows)
    table = from_rows(rows, ['Parameter', 'Unit', 'Estimate'], table_id='T')
    fs = estimates(table)
    assert rows == saved
    assert [(f['value'], f['unit_verbatim']) for f in fs] == [('5', 'L/h'), ('20', 'L')]
    assert fs[0]['source'] == 'T:row0:col2'
    assert fs[0]['unit_source'] == ['T:row0:col1']
    assert fs[0]['header_path'][0]['source'] == 'T:header0:col2'
    assert table.source_text(fs[0]['source']) == '5'


def test_headers_are_not_parsed_as_data_and_numeric_headers_are_retained():
    table = Table('T', '', [['Exposure (h)', '24', '48'], ['IC50 (μM)', '5', '3']])
    fs = estimates(table)
    # Numeric condition headers remain unknown until their scientific role is bound.
    assert not fs
    assert 'unknown_column_role' in quality(table)
    assert header_count(table) == 1


def test_zero_survives_json_adapter_and_inventory_lookup():
    table = from_export({'headers': ['Parameter', 'Value'], 'rows': [['theta', 0]]}, 'T')
    f = estimates(table)[0]
    assert f['value'] == '0'
    inv = Inventory('P', 'doi', 'full_text', tables={'T': table})
    assert inv.source_text(f['source']) == '0'
    assert inv.source_text(f['header_sources'][0]) == 'Value'


def test_multilevel_headers_bind_ci_to_its_estimate_not_sir():
    table = Table('T', 'Final model', [
        ['Parameter', 'Description', 'Parameter estimate', 'Parameter estimate', 'SIR results', 'SIR results'],
        ['', '', 'Median', '95% CI', 'Median', '95% CI'],
        ['ka,cod', 'Absorption rate (1/h)', '8.74', '(6.49–11.6)', '8.7', '(7–10)'],
        ['CLcod', 'Clearance (L/h)', '110', '(59.6–160.4)', '108.9', '(80.9–137.6)'],
        ['Vc,cod', 'Volume (L)', '427.5', '(231.2–580)', '420', '(300–500)'],
        ['fmor', 'Fraction', '0.16', '(0.108–0.22)', '0.15', '(0.1–0.2)'],
    ])
    fs = estimates(table)
    assert [f['value'] for f in fs] == ['8.74', '110', '427.5', '0.16']
    assert fs[1]['interval'] == ['59.6', '160.4']
    assert fs[1]['interval_source'] == ['T:row3:col3']
    assert fs[0]['header_path'][0]['text'] == 'Parameter estimate'
    assert [f['statistic'] for f in facts(table)].count('alternative_estimate') == 4


def test_separate_ci_bounds_do_not_replace_point_value():
    table = Table('T', '', [['Parameter', 'Estimate', '95% CI', '95% CI'],
                           ['', '', 'Lower', 'Upper'], ['CL (L/h)', '5', '3', '7']])
    f = estimates(table)[0]
    assert f['value'] == '5'
    assert f['interval'] == ['3', '7']


def test_ci_bounds_under_same_model_header_bind_without_adjacency():
    table = Table('T', '', [['Parameter', 'Final', 'Final', 'Final', 'Final'],
                           ['', 'Upper CI', 'Estimate', 'Lower CI', 'RSE (%)'],
                           ['CL (L/h)', '7', '5', '3', '10']])
    f = estimates(table)[0]
    assert f['interval'] == ['3', '7']
    assert f['uncertainty']['kind'] == 'RSE'
    assert f['uncertainty']['unit_verbatim'] == '%'


def test_three_level_ci_headers_keep_model_scope():
    table = Table('T', '', [['Parameter', 'Final', 'Final', 'Final'],
                           ['', 'Estimate', '95% CI', '95% CI'],
                           ['', '', 'Lower', 'Upper'], ['CL (L/h)', '5', '3', '7']])
    assert estimates(table)[0]['interval'] == ['3', '7']


def test_flat_uncertainty_groups_use_semantics_not_nearest_column():
    table = Table('T', '', [['Parameter', 'FOCEi RSE (%)', 'SAEM Estimates', 'FOCEi Estimates', 'SAEM RSE (%)'],
                           ['CL (L/h)', '12', '5', '6', '10']])
    fs = estimates(table)
    assert [(f['value'], f['uncertainty']['value']) for f in fs] == [('5', '10'), ('6', '12')]
    assert all(f['uncertainty']['kind'] == 'RSE' for f in fs)


def test_ambiguous_uncertainty_is_not_attached_to_either_estimate():
    table = Table('T', '', [['Parameter', 'Mean', 'Median', 'SD'], ['CL (L/h)', '5', '6', '1']])
    assert all('uncertainty' not in f for f in estimates(table))
    assert 'ambiguous_uncertainty_binding' in quality(table)


@pytest.mark.parametrize('kind', ['SD', 'SE', 'RSE', 'CV'])
def test_packed_uncertainty_retains_its_kind(kind):
    table = Table('T', '', [[f'Parameter', f'Estimate ({kind})'], ['CL (L/h)', '5 (1)']])
    f = estimates(table)[0]
    assert f['uncertainty']['kind'] == kind


def test_unspecified_plus_minus_is_not_automatically_rse():
    f = estimates(Table('T', '', [['Parameter', 'Estimate'], ['CL (L/h)', '5 ± 1']]))[0]
    assert f['uncertainty']['kind'] == 'unspecified'


def test_merged_label_and_header_keep_origin_cells():
    element = ET.fromstring('<table><tr><th rowspan="2">Parameter</th><th colspan="2">Final</th></tr>'
                            '<tr><th>Estimate</th><th>RSE (%)</th></tr>'
                            '<tr><td rowspan="2">CL (L/h)</td><td>5</td><td>10</td></tr>'
                            '<tr><td>6</td><td>12</td></tr></table>')
    table = from_xml(element, 'T')
    fs = estimates(table)
    assert [f['value'] for f in fs] == ['5', '6']
    assert fs[1]['label_source'] == 'T:row2:col0'
    assert table.spans['0:1']['columns'] == 2
    assert fs[0]['header_sources'][0] == 'T:row0:col1'


def test_blank_labels_are_not_invented_by_fill_forward():
    table = Table('T', '', [['Parameter', 'Estimate'], ['CL (L/h)', '5'], ['', '6']])
    fs = facts(table)
    assert fs[1]['label_verbatim'] == ''
    assert 'missing_label' in fs[1]['issues']


def test_transposition_preserves_values_and_original_coordinates():
    row_table = Table('row', '', [['Parameter', 'Adult', 'Child'], ['CL (L/h)', '5', '3'], ['V (L)', '20', '10']])
    col_table = Table('col', '', [['Population', 'CL (L/h)', 'V (L)'], ['Adult', '5', '20'], ['Child', '3', '10']])
    signature = lambda t: sorted((f['label_verbatim'], f['column_path'], f['value'], f['unit_verbatim']) for f in estimates(t))
    assert signature(row_table) == signature(col_table)
    fs = estimates(col_table)
    assert next(f for f in fs if f['value'] == '3')['source'] == 'col:row2:col1'
    assert col_table.rows[0][1] == 'CL (L/h)'


def test_nonfirst_label_column_is_detected():
    table = Table('T', '', [['Unit', 'Parameter', 'Estimate'], ['L/h', 'CL', '5']])
    f = estimates(table)[0]
    assert f['label_verbatim'] == 'CL' and f['unit_verbatim'] == 'L/h'


def test_conflicting_explicit_units_are_unresolved():
    table = Table('T', '', [['Parameter', 'Unit', 'Estimate'], ['CL (L/h)', 'mL/min', '5']])
    f = estimates(table)[0]
    assert f['unit_verbatim'] == ''
    assert 'conflicting_units' in f['issues']
    assert len(f['unit_candidates']) == 2


def test_unit_scope_prefers_row_over_general_note():
    table = Table('T', '', [['Parameter', 'Unit', 'Estimate'], ['CL', 'L/h', '5']], note='Volume (L)')
    assert estimates(table)[0]['unit_verbatim'] == 'L/h'


def test_footnote_units_bind_to_the_named_quantity_not_the_last_unit():
    table = Table('T', '', [['Parameter', 'Estimate'], ['CL', '5'], ['V', '20']],
                  note='CL (L/h); V (L)')
    assert [f['unit_verbatim'] for f in estimates(table)] == ['L/h', 'L']


def test_other_quantity_footnote_does_not_manufacture_a_unit():
    table = Table('T', '', [['Parameter', 'Estimate'], ['CL', '5']], note='Volume (L)')
    assert estimates(table)[0]['unit_verbatim'] == ''


def test_gene_context_resets_at_section_boundary():
    table = Table('T', 'Genotype model', [['Phenotype', 'Estimate'], ['CYP2D6', ''], ['NM', '1'],
                                         ['CYP3A4', ''], ['NM', '2'], ['Other experiment', ''], ['NM', '3']])
    assert [f['gene'] for f in estimates(table)] == ['CYP2D6', 'CYP3A4', '']


def test_json_markdown_and_xml_produce_equivalent_facts():
    rows = [['CL', 'L/h', '5'], ['V', 'L', '20']]
    hs = ['Parameter', 'Unit', 'Estimate']
    tables = [from_export({'headers': hs, 'rows': rows}, 'J'),
              from_markdown('# Table\n|Parameter|Unit|Estimate|\n|---|---|---|\n|CL|L/h|5|\n|V|L|20|', 'M'),
              from_xml(ET.fromstring('<table>' + table_xml([hs] + rows) + '</table>'), 'X')]
    signatures = [[(f['label_verbatim'], f['value'], f['unit_verbatim']) for f in estimates(t)] for t in tables]
    assert signatures[0] == signatures[1] == signatures[2]


def test_adding_diagnostic_column_does_not_change_estimates():
    original = Table('T', '', [['Parameter', 'Estimate'], ['CL (L/h)', '5']])
    extra = Table('T', '', [['Parameter', 'Estimate', 'Shrinkage (%)'], ['CL (L/h)', '5', '30']])
    assert [f['value'] for f in estimates(original)] == [f['value'] for f in estimates(extra)]


def test_number_does_not_accept_arbitrary_trailing_text_or_a_ci_bound_as_estimate():
    assert number('0,18')['value'] == '0.18'
    assert number('5 ± 1 nonsense') is None
    assert number('(3–7)')['value'] is None
    assert number('5 (3-7)')['value'] == '5'
    assert number('1.1 (fixed)')['fixed']


@pytest.mark.parametrize('cell, value, interval', [
    ('12.6 (10.1 to 15.2)', '12.6', ['10.1', '15.2']),        # Trott_2026, Turner_2011
    ('-0.5 (-0.9 to -0.1)', '-0.5', ['-0.9', '-0.1']),
    ('5 (3; 7)', '5', ['3', '7']),
    ('(10.1 to 15.2)', None, ['10.1', '15.2']),                # an interval alone, no estimate
    ('10.1 to 15.2', None, ['10.1', '15.2']),
])
def test_to_and_semicolon_separate_interval_bounds(cell, value, interval):
    p = number(cell)
    assert p['value'] == value and p['interval'] == interval


def test_a_percent_in_brackets_is_an_uncertainty_never_the_value():
    # Estimate (RSE%) in a parameter table, n (%) in a demographics table: the header decides
    p = number('423 (33.2%)')
    assert p['value'] == '423' and p['uncertainty'] == {'value': '33.2', 'kind': 'unspecified',
                                                         'unit': '%'}


def test_a_lone_bracketed_number_is_an_annotation():
    assert number('86 [87]') == {'value': '86', 'statistic': 'estimate', 'printed': '86 [87]',
                                 'fixed': False, 'annotation': '87'}
    assert number('86 [ref]') is None
    assert number('2 to 3 days') is None
    assert number('n = 13 females') is None


def test_thousands_are_parsed_only_when_the_format_is_unambiguous():
    assert number('1,463.92')['value'] == '1463.92'
    assert number('1,234,567')['value'] == '1234567'
    assert number('0,123')['value'] == '0.123'
    assert number('1,234')['value'] is None
    assert number('1,234')['issues'] == ['ambiguous_numeric_format']


def test_alternative_selection_keeps_disagreement_and_raw_evidence():
    broken = Table('T', 'Table 2', [['Parameter', 'Estimate'], ['CL', '5']])
    clean = Table('cached', 'Table 2', [['Parameter', 'Unit', 'Estimate'], ['CL', 'L/h', '6']])
    selected, decision = select_representation([broken, clean])
    assert selected is clean
    assert decision['disagreements'][0]['selected'][0] == '6'
    assert broken.snapshot()['rows'][1] == ['CL', '5']
    assert decision['parser_version'] == PARSER_VERSION


def test_v2_producer_recovers_semantically_damaged_nonempty_grid(tmp_path):
    root = tei(table_xml([['Parameter', 'Estimate'], ['CL', '5']]))
    (tmp_path / 'Paper_table_2.json').write_text(json.dumps({
        'table_index': 2, 'title': 'Table 2 Final model parameters',
        'headers': ['Parameter', 'Unit', 'Estimate'], 'rows': [['CL', 'L/h', '5']]}))
    calls = []
    recs, notes, decision = v2._read_table_records(root, 'arbitrary-id', [], 'structural',
        extracted_dir=tmp_path, stem='Paper', revise_fn=lambda *args: calls.append(args))
    assert recs[0]['unit_verbatim'] == 'L/h'
    assert not calls
    assert decision['selected'] == 'Paper_table_2'
    assert len(decision['evidence']) == 2


def test_v2_recovery_is_bounded_and_preserves_unresolved_source(tmp_path):
    root = tei(table_xml([['Parameter', 'Estimate'], ['CL', '(3–7)']]))
    calls = []
    recs, notes, decision = v2._read_table_records(root, 'arbitrary-id', [], 'structural',
        extracted_dir=tmp_path, stem='Paper', revise_fn=lambda *args: calls.append(args) or False)
    assert len(calls) == 1
    assert recs[0]['value'] is None and recs[0]['role_hint'] == 'table_statistic'
    assert decision['recovery_attempted']


def test_v2_collapsed_grid_never_beats_a_readable_export_with_lesser_issues(tmp_path):
    # Van_2013: GROBID kept only the header row; the vision export reads every parameter but
    # prints an ω² cell '0.244 (49.4% CV)' that no parser splits. The empty grid must lose.
    root = tei(table_xml([['Parameter']]))
    (tmp_path / 'Paper_table_p8_1.json').write_text(json.dumps({
        'table_index': 'p8_1', 'title': 'Table 2. Final population PK model parameters',
        'headers': ['Parameter', 'Final estimate', '%SEM'],
        'rows': [['CL/F (l/h)', '16.0', '7.56'], ['ω2 for CL/F', '0.271 (52.1% CV)', '5.79']]}))
    recs, notes, decision = v2._read_table_records(root, 'arbitrary-id', [], 'structural',
        extracted_dir=tmp_path, stem='Paper', revise_fn=lambda *args: False)
    assert decision['selected'] == 'Paper_table_p8_1'
    cl = [r for r in recs if r['label_verbatim'].startswith('CL/F')]
    assert [(r['value'], r['statistic']) for r in cl] == [('16.0', 'estimate'), ('7.56', 'uncertainty')]


def test_quality_uses_the_callers_cell_parser():
    table = Table('T', 'Table 2', [['Parameter', 'Estimate'], ['F', '(Dose/30)^-0.111']])
    assert 'unparsed_numeric_cell' not in quality(table, parse_cell=v2._parse_numeric_cell)


@pytest.mark.parametrize('header,kind', [('%SEM', 'RSE'), ('SEM (%)', 'RSE'), ('SEM', 'SE')])
def test_sem_columns_are_uncertainty_not_competing_estimates(header, kind):
    table = Table('T', 'Table 2', [['Parameter', 'Estimate', header], ['CL (L/h)', '16.0', '7.56']])
    est = estimates(table)
    assert [f['value'] for f in est] == ['16.0']
    assert est[0]['uncertainty']['kind'] == kind


@pytest.mark.parametrize('header', ['Base Estimate (RSE%) [η-shrinkage%]',
                                    'Parameter Estimate, Shrinkage [%] (Relative Standard Error %)'])
def test_co_reported_shrinkage_does_not_make_an_estimate_column_diagnostic(header):
    # Nikolaidis_2026 / Keij_2023: every point estimate had become a table statistic.
    table = Table('T', 'Table 2', [['Parameter', header], ['θCL/F (L/h)', '71.5 (12.3) [8.1]']])
    assert [f['value'] for f in estimates(table)] == ['71.5']
    assert 'unparsed_numeric_cell' not in quality(table)


def test_shrinkage_alone_is_still_diagnostic():
    table = Table('T', 'Table 2', [['Parameter', 'Estimate', 'η-shrinkage (%)'], ['CL', '5', '12']])
    assert [f['value'] for f in estimates(table)] == ['5']
    assert any(f['statistic'] == 'diagnostic' for f in facts(table))


def test_variance_with_cv_transform_is_a_readable_estimate():
    parsed = number('0.244 (49.4% CV)')
    assert parsed['value'] == '0.244' and 'uncertainty' not in parsed
    assert parsed['derived'] == {'value': '49.4', 'kind': 'CV%'}


@pytest.mark.parametrize('label', ['k_a,fasted (h-1)', 'ka,fasted (h−1)'])
def test_subscript_underscore_does_not_block_a_qualified_boundary_link(label):
    assert v2.link_parameter(label)['parameter_id'] == 'Q49'


def test_legacy_interpret_keeps_point_sd_and_ci_without_promoting_statistics(tmp_path):
    recs, _ = v2._rows_to_records([['CL', 'L/h', '5', '1', '(3–7)'], ['V', 'L', '20', '2', '(15–25)']],
        ['Parameter', 'Unit', 'Estimate', 'SD', '95% CI'], 'T', ['drug'], 'structural')
    model = v2.interpret_paper('Paper', recs, {'primary_analyte': 'drug'},
                               {'final_model_source': {'kind': 'table'}}, extracted_dir=tmp_path)
    cl = next(p for p in model['parameters'] if p['parameter_id'] == 'Q22')
    assert cl['value'] == '5' and cl['unit_verbatim'] == 'L/h'
    assert cl['rse_percent'] is None and cl['uncertainty']['kind'] == 'SD'
    assert [cl['ci_low'], cl['ci_high']] == ['3', '7']


def test_nca_facts_cannot_supply_legacy_model_parameters():
    recs, _ = v2._rows_to_records([['CL', '5']], ['Parameter', 'Median'], 'T', [], 'structural',
                                  caption='Non-compartmental analysis')
    assert recs[0]['role_hint'] == 'observation'


def test_summary_columns_never_create_population_models(tmp_path):
    recs, _ = v2._rows_to_records([['CL (L/h)', '5', '6'], ['V (L)', '20', '21']],
                                 ['Parameter', 'Mean', 'Median'], 'T', [], 'structural')
    assert v2._population_split(recs) == {}
    model = v2.interpret_paper('P', recs, {}, {'final_model_source': {'kind': 'table'}}, extracted_dir=tmp_path)
    assert model['status'] == 'route_to_review'
    assert any('not population strata' in flag for flag in model['interpretation_flags'])


def test_genotype_adapter_excludes_n_rse_and_ci():
    records = scholarpgx._parse_genotype_stratified_table([
        ['Phenotype', 'Estimate', 'N', 'RSE (%)', '95% CI'],
        ['NM', '1', '20', '10', '(0.8–1.2)'], ['PM', '2', '10', '15', '(1.5–2.5)']], 'T')
    assert [r['value'] for r in records] == [1, 2]
    assert [r['phenotype_label'] for r in records] == ['NM', 'PM']


def test_assay_conditions_are_context_not_extra_estimates():
    table = Table('T', 'IC50 cell assay', [['Parameter', 'Cell line', 'Exposure time (h)', 'Unit', 'Estimate'],
                                         ['IC50', 'HEK293T', '24', 'μM', '5']])
    fs = estimates(table)
    assert len(fs) == 1 and fs[0]['value'] == '5'
    assert [c['value'] for c in fs[0]['conditions']] == ['HEK293T', '24']


def test_unit_source_points_to_the_ancestor_header_that_supplied_it():
    table = Table('T', '', [['Parameter', 'Final (L/h)'], ['', 'Estimate'], ['CL', '5']])
    assert estimates(table)[0]['unit_source'] == ['T:row0:col1']


def test_snapshot_distinguishes_missing_blank_and_merged_cells():
    table = from_xml(ET.fromstring('<table><tr><th>Parameter</th><th>Value</th><th>Note</th></tr>'
                                  '<tr><td rowspan="2">CL</td><td>5</td><td></td></tr>'
                                  '<tr><td>6</td></tr></table>'), 'T')
    snapshot = table.snapshot()
    assert snapshot['cell_states']['1:2'] == 'blank'
    assert snapshot['cell_states']['2:2'] == 'missing'
    assert snapshot['cell_states']['2:0'] == 'inherited'
    assert snapshot['raw_cells']['1:0']['text'] == 'CL'


def test_iqr_is_not_mislabelled_as_confidence_interval(tmp_path):
    recs, _ = v2._rows_to_records([['CL (L/h)', '5 (3-7)']], ['Parameter', 'Median (IQR)'], 'T', [], 'structural')
    model = v2.interpret_paper('P', recs, {}, {'final_model_source': {'kind': 'table'}}, extracted_dir=tmp_path)
    cl = model['parameters'][0]
    assert cl['interval_kind'] == 'IQR' and cl['interval'] == ['3', '7']
    assert cl['ci_low'] is None and cl['ci_high'] is None


def test_missing_unit_on_one_row_is_a_recovery_signal():
    table = Table('T', '', [['Parameter', 'Unit', 'Estimate'], ['CL', 'L/h', '5'], ['V', '', '20']])
    assert 'missing_unit_binding' in quality(table)


def test_sd_percent_uses_its_own_unit_not_the_parameter_unit():
    table = Table('T', '', [['Parameter', 'Unit', 'Estimate', 'SD (%)'], ['CL', 'L/h', '5', '10']])
    f = estimates(table)[0]
    assert f['unit_verbatim'] == 'L/h'
    assert f['uncertainty']['kind'] == 'SD' and f['uncertainty']['unit_verbatim'] == '%'


def test_representation_repair_is_not_a_numeric_disagreement():
    broken = Table('T', '', [['Parameter', 'Estimate'], ['CL', '5']])
    clean = Table('cached', '', [['Parameter', 'Unit', 'Estimate'], ['CL', 'L/h', '5']])
    assert not select_representation([broken, clean])[1]['disagreements']


def test_readonly_cli_exports_audit_without_creating_caches(tmp_path):
    from pharmacolib.pk.table_semantics import main
    source, output = tmp_path / 'T.json', tmp_path / 'audit.json'
    source.write_text(json.dumps({'headers': ['Parameter', 'Unit', 'Estimate'], 'rows': [['CL', 'L/h', '5']]}))
    original = source.read_bytes()
    assert main([str(source), '--out', str(output)]) == 0
    report = json.loads(output.read_text())
    assert report['facts'][0]['unit_source'] == ['T:row0:col1']
    assert report['tables'][0]['source_hash']
    assert source.read_bytes() == original
    assert not list(tmp_path.glob('_*yaml'))


@pytest.mark.parametrize('domain', ['pd', 'pgx'])
def test_domain_producers_use_shared_parser_with_footnote_context(tmp_path, monkeypatch, domain):
    directory = tmp_path / 'drug'
    (directory / 'papers').mkdir(parents=True)
    root = tei(table_xml([['Parameter', 'Estimate'], ['EC50', '5'], ['Emax', '10']]),
               note='Mean ± SD; potency (μM)')
    module = scholarpd if domain == 'pd' else scholarpgx
    monkeypatch.setattr(module.paths, 'find_drug_dir', lambda *args: directory)
    monkeypatch.setattr(module, 'papers_dir', lambda *args: directory / 'papers')
    monkeypatch.setattr(v2, '_load_tei_root', lambda *args, **kw: root)
    if domain == 'pgx':
        monkeypatch.setattr(module, '_drug_name_set', lambda *args: {'drug'})
        located = {'P': {'effect_table': {'table_id': 'arbitrary-id'}}}
        result = module.transcribe_pgx('drug', located, backend=None)
    else:
        located = {'P': {'pd_block': {'table_id': 'arbitrary-id'}}}
        result = module.transcribe_pd('drug', located, backend=None)
    assert result['P']['table_parser_version'] == PARSER_VERSION
    assert result['P']['table_evidence'][0]['evidence'][0]['note'].startswith('Mean')
    assert result['P']['records'][0]['unit_verbatim'] == 'μM'


@pytest.mark.parametrize('label,pid', [('ß (hr-1) x̄', 'Q47'), ('β (hr⁻¹)', 'Q47'),
                                       ('Va/F (L/kg) x̄', 'Q76'), ('Va/F (L/kg)', 'Q76')])
def test_ocr_beta_and_area_volume_link_deterministically(label, pid):
    # Brown_1998 (ibuprofen): a vision read 'ß' and the unlisted 'Va/F' both fell to the LLM
    # verifier, which linked them to MRT (Q53) and a weight-normalised V (Q353) — both records
    # were rejected and ibuprofen scored 0/14.
    link = v2.link_parameter(label)
    assert link['parameter_id'] == pid and link['link_method'] == 'exact'


@pytest.mark.parametrize('header', ['I.I.V. (%)', 'IIV (%)', 'B.S.V. (CV%)'])
def test_dotted_iiv_column_is_random_effect_not_a_second_estimate(header):
    # Dubbelboer_2025 (amoxicillin): 'I.I.V. (%)' typed as a value column, so V1's CV 13.31%
    # replaced its typical value 0.12 L/kg and the record was rejected.
    table = Table('T', 'Table 2', [['Parameter', 'Unit', 'Typical value', 'R.S.E. (%)', header],
                                   ['V1', 'L/kg', '0.12', '12.7', '13.31']])
    est = [f for f in estimates(table) if f['role'] == 'structural']
    assert [f['value'] for f in est] == ['0.12']
    assert est[0]['uncertainty']['kind'] == 'RSE'
    assert [f['value'] for f in estimates(table) if f['role'] == 'random_effect'] == ['13.31']


@pytest.mark.parametrize('label', ['k_a,fasted (h⁻¹)', 'ka,fasted (h-1)'])
def test_per_condition_ka_in_a_covariate_table_is_structural(tmp_path, label):
    # Mak_2023 (metformin): a vision read printed 'k_a,fasted'; the underscore defeated the
    # per-condition guard, so ka became a 'fasted' covariate level (Q900) and Q49 was lost.
    recs, _ = v2._rows_to_records([[label, '1.30'], ['CL (L/h)', '54.6'], ['V (L)', '259']],
                                  ['Parameter', 'Estimate'], 'T', ['metformin'], 'structural',
                                  caption='Table 2 Parameter estimates of the final covariate model')
    for r in recs:
        r['model_stage'] = 'final'     # a final-model table: bare covariate levels are recognised
    model = v2.interpret_paper('P', recs, {'primary_analyte': 'metformin'},
                               {'final_model_source': {'kind': 'table'}}, extracted_dir=tmp_path)
    ka = [p for p in model['parameters'] if p['parameter_id'] == 'Q49']
    assert [p['value'] for p in ka] == ['1.30']
    assert not any(p['parameter_id'] == 'Q900' for p in model['parameters'])


def test_dotted_iiv_column_never_supplies_the_typical_value(tmp_path):
    recs, _ = v2._rows_to_records(
        [['V1', 'L/kg', '0.12', '12.7', '13.31'], ['Cl', 'L/kg·h', '0.18', '4.97', '8.03']],
        ['Parameter', 'Unit', 'Typical value', 'R.S.E. (%)', 'I.I.V. (%)'], 'T', ['amoxicillin'],
        'structural')
    assert {r['value'] for r in recs if r['section_role'] == 'iiv'} == {'13.31', '8.03'}
    model = v2.interpret_paper('P', recs, {'primary_analyte': 'amoxicillin'},
                               {'final_model_source': {'kind': 'table'}}, extracted_dir=tmp_path)
    values = {p['parameter_id']: p['value'] for p in model['parameters']}
    assert values['Q22'] == '0.18' and '0.12' in (values.get('Q61'), values.get('Q63'))
    assert {i['value'] for i in model['iiv']} == {'13.31', '8.03'}


LANKE = [['', '', '', 'Bootstrap Value (n = 1000)', 'Bootstrap Value (n = 1000)',
           'Bootstrap Value (n = 1000)'],
          ['Parameter', 'Base Model Estimates Mean %RSE', 'Final Model Estimates Mean (%RSE)',
           'Mean Estimate', '5th Percentile', '95th Percentile'],
          ['CL/F (L/h)', '11.4', '12.6', '12.7', '11.8', '13.4'],
          ['Vd/F (L)', '109', '110', '111', '99.8', '120'],
          ['D1 (h)', '0.55', '0.58', '0.60', '0.39', '0.78']]
LANKE_CAPTION = 'Table 3. Summary of Pop PK Model Parameter Estimates and Bootstrap Results'


def test_percentile_header_row_is_read_as_a_header():
    # Lanke_2019 (tolvaptan): 'Percentile' was no header word, so the second header row was read
    # as data — the base and final estimate columns had no header and the table no estimate
    # column; the CL/F stored by the reader before is the bootstrap 95th percentile (13.4, not 12.6).
    table = Table('T', LANKE_CAPTION, [list(r) for r in LANKE])
    assert header_count(table) == 2
    row = {f['column']: f['statistic'] for f in facts(table) if f['row'] == 2}
    assert row == {1: 'estimate', 2: 'estimate', 3: 'alternative_estimate',
                   4: 'alternative_estimate', 5: 'alternative_estimate'}
    assert quality(table) == []


def test_bootstrap_percentiles_never_become_the_final_model(tmp_path):
    table = Table('T', LANKE_CAPTION, [list(r) for r in LANKE])
    recs, _ = v2._records_from_table(table, ['tolvaptan'], 'structural')
    assert {r['value'] for r in recs if r['role_hint'] == 'structural'} == {
        '11.4', '12.6', '109', '110', '0.55', '0.58'}
    axis = v2._classify_split_axis(sorted(v2._estimate_columns(recs)), LANKE_CAPTION)
    pops = v2._population_split(recs, axis)
    assert sorted(v2._stage_of(c) for c in pops) == ['base', 'final']
    final = next(c for c in pops if v2._stage_of(c) == 'final')
    model = v2.interpret_paper('P', pops[final], {'primary_analyte': 'tolvaptan'},
                               {'final_model_source': {'kind': 'table'}}, extracted_dir=tmp_path)
    values = {p['parameter_id']: p['value'] for p in model['parameters']}
    assert (values['Q27'], values['Q76'], values['Q310']) == ('12.6', '110', '0.58')


def test_percentile_bounds_bind_as_an_interval():
    table = Table('T', '', [['Parameter', 'Estimate', '5th percentile', '95th percentile'],
                           ['CL (L/h)', '5', '3', '7']])
    f = estimates(table)[0]
    assert f['value'] == '5'
    assert f['interval'] == ['3', '7'] and f['interval_kind'] == 'percentile'


def test_percentile_range_column_binds_to_the_estimate():
    # Kim_2021 (simvastatin): 'Bootstrap analysis' over 'Median | 5th–95th percentiles'
    table = from_export({'headers': ['Parameter (units)', 'Final model', '', 'Bootstrap analysis', ''],
                         'rows': [['', 'Estimate', 'RSE %', 'Median', '5th–95th percentiles'],
                                  ['Ka (h-1)', '1.83', '24.8', '1.89', '1.21–3.49']]}, 'T')
    f = estimates(table)[0]
    assert (f['value'], f['interval']) == ('1.83', ['1.21', '3.49'])


def test_fiftieth_percentile_is_the_median_estimate():
    table = Table('T', '', [['Duration', '20th percentile', '50th percentile', '80th percentile'],
                           ['12', '324', '623', '1244']])
    f = estimates(table)[0]
    assert f['value'] == '623' and f['interval'] == ['324', '1244']


def test_narrower_header_continuation_is_not_consumed():
    # Lv_2025 (clopidogrel): 'Parameters' spans two rows unmarked, so the second header row has
    # five cells under seven columns; read as a header, 'RSE (%)' sat under 'Final Model' and
    # CL's RSE 2.9 replaced its estimate 79.7.
    table = Table('T', '', [
        ['Parameters', 'Final Model', 'Final Model', 'Bootstrap', 'Bootstrap', 'Bootstrap', 'Bias (%)'],
        ['Estimate', 'RSE (%)', 'Median Estimate', '2.5th Percentile', '97.5th Percentile'],
        ['CL (L/h)', '79.7', '2.9', '79.54', '75.28', '84.39', '-0.21']])
    assert header_count(table) == 1
    assert '79.7' in [f['value'] for f in estimates(table)]


def test_short_header_row_aligns_under_the_spanned_columns():
    # Zhang_2025 (metformin): GROBID repeats 'Bootstrap' over its two columns but drops the
    # row-spanned cells below the others, so the second row is just 'Median | 95% CI'. Read from
    # the left, 'Median' labelled the parameter column and the estimate 26.1 became an interval.
    table = from_xml(tei(table_xml([
        ['Parameter', 'Estimate', 'SE (%)', 'Bootstrap', 'Bootstrap', 'Bias (%)'],
        ['Median', '95% Confidence Interval'],
        ['CL/F (L/h)', '26.1', '10.0', '26.7', '[20.9, 32.2]', '2.30']])), 'T')
    assert table.rows[1] == ['', '', '', 'Median', '95% Confidence Interval', '']
    assert header_count(table) == 2
    assert table.source(1, 3) == 'T:row1:col0'          # the locator stays the physical cell
    by = {f['source']: f for f in facts(table)}
    assert by['T:row2:col1']['statistic'] == 'estimate' and by['T:row2:col1']['value'] == '26.1'
    assert by['T:row2:col1']['uncertainty']['value'] == '10.0'
    assert by['T:row2:col4']['statistic'] == 'alternative_interval'
    assert 'ragged_grid' not in quality(table)


def test_short_header_row_aligns_in_an_export_too():
    # Lv_2025 (clopidogrel): five sub-headers under 'Final Model' x2 and 'Bootstrap' x3
    table = from_export({'headers': ['Parameters', 'Final Model', 'Final Model', 'Bootstrap',
                                     'Bootstrap', 'Bootstrap', 'Bias (%)'],
                         'rows': [['Estimate', 'RSE (%)', 'Median Estimate', '2.5th Percentile',
                                   '97.5th Percentile'],
                                  ['CL (L/h)', '79.7', '2.9', '79.54', '75.28', '84.39', '-0.21']]}, 'J')
    assert header_count(table) == 2
    f = next(f for f in estimates(table) if f['value'] == '79.7')
    assert f['uncertainty']['value'] == '2.9'
    assert '2.9' not in [f['value'] for f in estimates(table)]


def test_a_row_under_spanning_headers_is_their_sub_header():
    # Shoaf_2017 (tolvaptan): doses under 'Healthy adults' and 'SIADH patients' are no statistic
    # names, yet they are headers — read as data they made expressions without labels
    table = from_xml(tei(table_xml([
        ['Parameter', 'Healthy adults', 'Healthy adults', 'SIADH patients', 'SIADH patients'],
        ['3.75 mg ( N = 14)', '15 mg ( N = 14)', '3.75 mg ( N = 10)', '15 mg ( N = 8)'],
        ['C max (ng/mL)', '35.6 (13.2)', '119 (56.5)', '37.7 (12.6)', '157 (68.1)']])), 'T')
    assert header_count(table) == 2
    assert [f['value'] for f in estimates(table)] == ['35.6', '119', '37.7', '157']
    assert 'missing_label' not in quality(table)


def test_short_row_under_a_row_spanning_label_header():
    # Danielak_2017 (clopidogrel): 'Parameter' spans both rows, 'Final model' only one column,
    # so the second row's three cells belong under every column but the first
    table = from_xml(tei(table_xml([
        ['Parameter', 'Final model', 'Bootstrap results', 'Bootstrap results'],
        ['Estimate (RSE, %)', 'Mean', '95% CI'],
        ['k12 [1/h]', '0.592 (3.53)', '0.592', '0.556–0.626']])), 'T')
    assert table.rows[1] == ['Parameter', 'Estimate (RSE, %)', 'Mean', '95% CI']
    assert table.source(1, 0) == table.source(0, 0)    # the span, not a second 'Parameter'
    by = {f['source']: f for f in facts(table)}
    assert by['T:row2:col1']['statistic'] == 'estimate' and by['T:row2:col1']['value'] == '0.592'
    assert by['T:row2:col3']['statistic'] == 'alternative_interval'


def test_row_under_a_row_spanning_label_header_is_a_header_row():
    # Shoaf_2017 (tolvaptan) Table 1: group sizes under 'Healthy adults' and 'SIADH patients'
    # name no statistic; put back under their columns but read as data, the row had no label
    table = from_xml(tei(table_xml([
        ['Parameter', 'Healthy adults', 'SIADH patients', 'SIADH patients', 'SIADH patients'],
        ['( N = 14)', '3.75 mg ( N = 10)', '7.5 mg ( N = 10)', '15 mg ( N = 8)'],
        ['Age (year)', '32.3 (3.7)', '68.5 (8.7)', '70.2 (9.9)', '59.0 (16.4)']])), 'T')
    assert header_count(table) == 2
    assert [p['text'] for p in header_paths(table)[1]] == ['Healthy adults', '( N = 14)']
    assert 'missing_label' not in quality(table)


def test_value_printed_with_its_ci_is_an_estimate():
    # Matthews_2021 (islatravir): 'GM (95% CI)' over '2440 (2000–2990)'. Read as an interval
    # column, the table had no estimate at all.
    table = from_xml(tei(table_xml([
        ['Parameter', 'Doravirine alone', 'Doravirine + islatravir', 'Ratio'],
        ['GM (95% CI)', 'GM (95% CI)', 'GMR (90% CI)'],
        ['Cmax, nM', '2440 (2000–2990)', '2710 (2220–3310)', '1.11 (0.99–1.25)']])), 'T')
    fs = facts(table)
    assert [(f['statistic'], f['value'], f['interval']) for f in fs] == [
        ('estimate', '2440', ['2000', '2990']), ('estimate', '2710', ['2220', '3310']),
        ('estimate', '1.11', ['0.99', '1.25'])]
    assert {f['interval_kind'] for f in fs} == {'CI'}
    # a CI on its own, or a named bound, is still an interval column
    assert [_column_role([{'text': h}]) for h in ('95% CI', '(95% CI)', 'Lower (95% CI)')] == ['interval'] * 3


def test_short_row_skips_a_label_group_spanning_two_columns():
    # Campodónico_2022 (ibuprofen): 'Genotype or phenotype' over two label columns, then
    # Median | SD under each parameter
    table = from_xml(tei(table_xml([
        ['Genotype', 'Genotype', 'N', 'AUC (h*ng/mL)', 'AUC (h*ng/mL)', 'Cmax (ng/mL)', 'Cmax (ng/mL)'],
        ['Median', 'SD', 'Median', 'SD'],
        ['CYP2C8', '*1A/*1A', '12', '280.7', '85.2', '75.6', '23.8']])), 'T')
    assert table.rows[1] == ['', '', '', 'Median', 'SD', 'Median', 'SD']
    assert [_column_role(p) for p in header_paths(table)][3:] == ['estimate', 'uncertainty'] * 2


def test_only_the_header_is_aligned():
    # Hernández-Gago_2026: a review table's section row repeats across the table; the short
    # row below it is data, not a sub-header
    table = from_xml(tei(table_xml([
        ['', 'Study', 'Patients', 'Methods', 'Results'],
        ['Gentamicin', 'Empirical studies', 'Empirical studies', 'Empirical studies', 'Empirical studies'],
        ['Choi et al., 2011', 'Children', 'Compare serum levels', 'Obese patients higher']])), 'T')
    assert len(table.rows[2]) == 4


def test_short_data_row_is_not_aligned():
    # Thigpen_2019 (codeine) Table 4: the first data row is one cell short, and no cell of it
    # parses ('86 [87]', '19.2 ± 13.6 [89]') — still data, not a sub-header under 'Drug'
    table = from_export({'headers': ['Drug', 'Bioavailabilty (%)', 'Distribution', 'Metabolism',
                                     'Half-life (h)', 'Elimination'],
                         'rows': [['Methadone', '86 [87]', '2.53 L/kg [89]', 'CYP3A4, 2B6, 2D6',
                                   '19.2 ± 13.6 [89] 8.94 L/h/70 kg [89]']]}, 'J')
    assert table.rows[1][0] == 'Methadone' and header_count(table) == 1


def test_short_row_that_fits_nothing_stays_as_printed():
    # Mekahli_2023 (tolvaptan): five sub-headers under eight columns, four of them spanned
    table = from_xml(tei(table_xml([
        ['Outcome', 'Baseline', 'Baseline', 'Follow-up', 'Follow-up', 'Change', 'Difference', 'P'],
        ['n', 'Mean (SD)', 'n', 'Mean (SD)', 'LS Mean (SEM)'],
        ['Tolvaptan', '48', '635 (252)', '48', '250 (142)', '-390 (28)', '-301', '0.001']])), 'T')
    assert len(table.rows[1]) == 5 and header_count(table) == 1


@pytest.mark.parametrize('label,pid', [('k apo', 'Q49'), ('K asc', 'Q49'), ('Kasc', 'Q49'),
                                       ('T lagpo', 'Q83'), ('F oral', 'Q40'), ('FSC', 'Q40')])
def test_route_suffixed_symbols_link_deterministically(label, pid):
    # Dubbelboer_2025: every route-suffixed symbol went to the LLM verifier, which made the
    # oral ka an elimination rate (Q47).
    link = v2.link_parameter(label)
    assert link['parameter_id'] == pid and link['link_method'] == 'route_fold'


def test_three_compartment_route_table_keeps_q2_ka_and_its_sex_covariate(tmp_path):
    recs, _ = v2._rows_to_records(
        [['V1', 'L/kg', '0.12'], ['V2', 'L/kg', '0.092'], ['V3', 'L/kg', '0.021'],
         ['Cl', 'L/kg·h', '0.18'], ['Q 1', 'L/kg·h', '0.39'], ['Q 2', 'L/kg·h', '0.009'],
         ['k apo', '1/h', '0.6'], ['K apo_covariate sex “male”', '', '−1.7'], ['K asc', '1/h', '0.31']],
        ['Parameter', 'Unit', 'Typical value'], 'T', ['amoxicillin'], 'structural')
    model = v2.interpret_paper('P', recs, {'primary_analyte': 'amoxicillin'},
                               {'final_model_source': {'kind': 'table'}}, extracted_dir=tmp_path)
    values = {p['parameter_id']: p['value'] for p in model['parameters'] if p['parameter_id'] != 'Q900'}
    assert values['Q30'] == '0.39' and values['Q99'] == '0.009'
    assert values['Q49'] == '0.6'                      # the first (oral) row; 'K asc' is a duplicate
    sex = [p for p in model['parameters'] if p['parameter_id'] == 'Q900']
    assert [(p['covariate'], p['value'], p['appears_in']) for p in sex] == [('sex', '-1.7', ['Q49'])]


def test_population_columns_of_one_table_leave_another_tables_model_as_the_base():
    # Jung_2024 (clopidogrel): Table 2 is the model, Table 3 the fm per CYP2C19 phenotype.
    t2, _ = v2._rows_to_records([['CL (L/h)', '9257'], ['V1 (L)', '1464'], ['ka (1/h)', '19.6']],
                                ['Parameter', 'Population mean'], 'T2', ['clopidogrel'], 'structural')
    t3, _ = v2._rows_to_records([['fm1', '0.125', '0.083', '0.050'], ['fm2', '0.960', '0.852', '0.678']],
                                ['', 'EM', 'IM', 'PM'], 'T3', ['clopidogrel'], 'structural')
    pops = v2._population_split(t2 + t3)
    assert sorted(pops) == ['em', 'im', 'pm']
    base = v2._unsplit_table_records(t2 + t3, pops)
    assert {r['value'] for r in base if r['statistic'] == 'estimate'} == {'9257', '1464', '19.6'}
    # a single table split by population columns has no base
    assert v2._unsplit_table_records(t3, v2._population_split(t3)) == []


def test_phenotype_table_rows_become_a_supplement_of_the_base_model():
    # Jung_2024 Table 3: fm per CYP2C19 phenotype — kept beside the base model, fm symbols as
    # the paper's own symbols, an fm named after a metabolite as that metabolite's fraction.
    assert v2._phenotype_table({'headers': ['', 'fm1', 'fm2', 'fmH4'],
                                'rows': [['EM', '0.125', '0.96', '0.12'], ['PM', '0.05', '0.68', '0.03']]})
    assert not v2._phenotype_table({'headers': ['Parameter', 'Estimate'], 'rows': [['CL', '5'], ['V', '20']]})
    recs, _ = v2._rows_to_records([['fm1', '0.050'], ['fm2', '0.678'], ['fmH4', '0.034'],
                                   ['fmcarbo', '0.644'], ['fmothers', '0.322']],
                                  ['Parameter', 'PM'], 'T3', ['clopidogrel'], 'structural')
    base = {'measured_compound': 'clopidogrel', 'parameters': [],
            'metabolites': [{'name': 'clopidogrel H4'}, {'name': 'clopidogrel carboxylic acid'}]}
    sup = v2._phenotype_supplement('P', 'PM', recs, base)
    got = {(p['parameter_id'], p.get('symbol') or p.get('compound')): p['value'] for p in sup['parameters']}
    assert got == {('Q900', 'fm1'): '0.050', ('Q900', 'fm2'): '0.678', ('Q900', 'fmothers'): '0.322',
                   ('Q45', 'clopidogrel H4'): '0.034', ('Q45', 'clopidogrel carboxylic acid'): '0.644'}
    verdict = v2.validate_paper(sup, {}, v2._load_ontology())['scholar_validation']
    assert verdict['provisional_status'] == 'needs_review' and verdict['route_to'] == 'phenotype_supplement'


def test_flattened_group_header_keeps_the_two_estimation_methods_apart():
    # Mak_2023 vision export: 'SAEM' and 'FOCEi' came back as empty columns of their own.
    t = from_export({'title': 'Table 2', 'headers': ['Parameter (unit)', 'SAEM', 'Estimates', '%RSE',
                                                     'FOCEi', 'Estimates', '%RSE'],
                     'rows': [['ka,fasted (h-1)', '', '1.34', '32.8', '', '1.30', '66.3'],
                              ['CL (L·h-1)', '', '54.9', '0.841', '', '54.6', '1.1']]}, 'T')
    est = estimates(t)
    assert [(f['column_path'], f['value'], f['source']) for f in est[:2]] == [
        ('SAEM / Estimates', '1.34', 'T:row0:col2'), ('FOCEi / Estimates', '1.30', 'T:row0:col5')]
    assert est[0]['uncertainty']['value'] == '32.8'
    # an ordinary export with an empty comment column is left alone
    plain = from_export({'headers': ['Parameter', 'Estimate', 'Note'], 'rows': [['CL', '5', '']]}, 'P')
    assert plain.header_rows == 0


LEGEND = ('Abbreviations: a, residual error model parameter; CI, confidence interval; '
          'β, effect of exercise; θ, population value')


def test_beta_glued_to_a_parameter_is_its_covariate_effect():
    # Nikolaidis_2026: 'βV/Fexercise session A' became a peripheral volume of −0.37 L.
    assert v2._beta_effect('βV/Fexercise session A', LEGEND) == ('V/F', 'exercise session A')
    assert v2._beta_effect('β (hr-1)', LEGEND) is None                  # elimination rate
    assert v2._beta_effect('βCL/Fexercise', 'β, terminal rate constant') is None


def test_legend_symbol_lookup_reads_abbreviation_lists_and_ocr_greek():
    assert v2._legend_entry('α', LEGEND) == 'residual error model parameter'
    assert v2._legend_entry('β', LEGEND) == 'effect of exercise'
    assert v2._legend_entry('κ', LEGEND) == ''


def test_beta_effect_and_alpha_residual_in_interpret(tmp_path):
    (tmp_path / 'P_table_3.json').write_text(json.dumps({'title': 'Table 3', 'footnotes': LEGEND,
                                                          'headers': [], 'rows': []}))
    recs, _ = v2._rows_to_records([['θka (h−1)', '0.35'], ['θV/F (L)', '168.8'],
                                   ['βV/Fexercise session A', '−0.37'], ['θCL/F (l h−1)', '83.6'],
                                   ['α', '0.281']],
                                  ['Model Parameter', 'Final Estimate'], 'T', ['metformin'], 'structural')
    model = v2.interpret_paper('P', recs, {'primary_analyte': 'metformin'},
                               {'final_model_source': {'kind': 'table'}}, extracted_dir=tmp_path)
    ids = {p['parameter_id']: p for p in model['parameters'] if p['parameter_id'] != 'Q900'}
    assert set(ids) == {'Q49', 'Q76', 'Q27'}
    beta = [p for p in model['parameters'] if p['parameter_id'] == 'Q900']
    assert [(p['value'], p['appears_in']) for p in beta] == [('-0.37', ['Q76'])]
    assert [r['value'] for r in model['residual_error']] == ['0.281']


def test_pharmacogenetic_covariate_rows_are_pgx_domain_and_not_pk_scored(tmp_path):
    # Jung_2024: 'fm1~IM'/'fm1~PM' are CYP2C19 coefficients, curated in the PGx truth.
    from pharmacolib.evaluation import score_pk as eval_truth
    model = {'parameters': [
        v2._mk_eqvar(symbol='theta_fm_im_power', value='-0.450', compound='clopidogrel H4',
                     role_hint='covariate_effect', covariate='IM', form='power', expression='fm1~IM'),
        v2._mk_eqvar(symbol='theta_cl_sex_male', value='0.8', compound=None,
                     role_hint='covariate_effect', covariate='sex', reference_category='Male')]}
    v2._mark_pgx_covariates(model, [])
    pgx, sex = model['parameters']
    assert pgx['domain'] == 'pgx' and pgx['symbol'] == 'fm1_im'
    assert 'domain' not in sex
    scored = eval_truth._params_map({'parameters': model['parameters']})
    assert list(scored) == [('Q900', 'theta_cl_sex_male')]


def test_subscripted_variance_and_abbreviation_legend(tmp_path):
    # Van_2013 vision read: 'ω_3² for k_3' became a covariate shift; 'k_3' (legend 'k3
    # first-order absorption rate constant', past the 700-character linker context) became Q304.
    legend = ('Population mean CL/F = X·(Weight/80)0.372 where X=16.0 for a healthy subject. '
              'k3 first-order absorption rate constant; tlag absorption lag time')
    assert v2._random_effect_kind(v2._norm('ω_3² for k_3')) == 'iiv'
    assert v2._label_definition('k_3 (h⁻¹)', legend) == 'first-order absorption rate constant'
    assert v2.link_parameter('k_3 (h⁻¹)', caption=legend)['parameter_id'] == 'Q49'
    (tmp_path / 'P_table_2.json').write_text(json.dumps({'title': 'Table 2', 'footnotes': legend,
                                                          'headers': [], 'rows': []}))
    recs, _ = v2._rows_to_records([['k_3 (h⁻¹)', '0.832'], ['CL/F (l/h)', '16.0'],
                                   ['V_c/F (l)', '111'], ['ω_3² for k_3', '0.244']],
                                  ['Parameter', 'Final estimate'], 'T', ['tolvaptan'], 'structural')
    model = v2.interpret_paper('P', recs, {'primary_analyte': 'tolvaptan'},
                               {'final_model_source': {'kind': 'table'}}, extracted_dir=tmp_path)
    assert {p['parameter_id'] for p in model['parameters']} >= {'Q49'}
    assert not any(p['parameter_id'] == 'Q900' for p in model['parameters'])
    assert [i['value'] for i in model['iiv']] == ['0.244']


def test_whole_paper_vision_scan_is_remembered(tmp_path):
    assert v2._vision_scan_done(tmp_path, 'P') is None
    v2._mark_vision_scan(tmp_path, 'P', 3, backend='ollama', model='m', page=5)
    assert v2._vision_scan_done(tmp_path, 'P') is None       # its tables are not there
    for i in (1, 2, 3):
        (tmp_path / f'P_table_{i}.json').write_text('{}')
    assert v2._vision_scan_done(tmp_path, 'P') == 3
    (tmp_path / 'P_table_2.json').unlink()                   # a later table pass removed one
    assert v2._vision_scan_done(tmp_path, 'P') is None
    v2._mark_vision_scan(tmp_path, 'Q', 0)
    assert v2._vision_scan_done(tmp_path, 'Q') == 0          # ran, found nothing: not repeated
