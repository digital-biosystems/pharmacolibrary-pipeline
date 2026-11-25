"""Optional read-only integration checks against the audit's real cached evidence.

These skip on a fresh checkout without the gitignored KB. No LLM/network/cache writes.
"""

from pathlib import Path
import pytest

from pharmacolib import paths
from pharmacolib.pk._scholarv3.evidence import inventory
from pharmacolib.pk._scholarv3.tables import facts
from pharmacolib.pk._scholarv3.schema import Profile, ModelSpec, Binding, Compound
from pharmacolib.pk._scholarv3.interpret import build_records


def inv(drug, stem):
    directory = paths.REPO_ROOT / 'knowledgebase' / 'drugs' / f'drug_{drug}'
    if not (directory / 'extracted' / f'{stem}_extracted.tei.xml').exists():
        pytest.skip('local evidence not installed')
    return inventory(directory, stem)


def test_dubbelboer_clean_table_units_and_edges():
    evidence = inv('amoxicillin', 'Dubbelboer_2025')
    tid = 'jvp70003-tbl-0002'
    fs = facts(evidence.tables[tid])
    cl = next(f for f in fs if f['label_verbatim'] == 'Cl' and f['statistic'] == 'estimate')
    assert cl['value'] == '0.18' and 'kg' in cl['unit_verbatim']
    spec = ModelSpec(
        domain='pk',
        analyte='amoxicillin',
        estimate_type='fitted_population',
        species='cat',
        system='animal',
        bindings=[Binding(table_id=tid, columns=[2])],
    )
    profile = Profile(relevant=True, reason='fitted table', models=[spec])
    result = build_records('amoxicillin', [], evidence, profile)
    rec = result['records']['pk']['Dubbelboer_2025']
    assert rec['topology_template'] == '3C'
    assert len([p for p in rec['parameters'] if p['identity']['edge']]) == 2
    assert all(p['value_si'] is None for p in rec['parameters'] if '/kg' in p['unit_verbatim'])
    assert any(
        p['label_verbatim'] == 'k apo' and p['parameter_id'] == 'Q49' for p in rec['parameters']
    )


def test_ashraf_point_estimate_from_tei():
    evidence = inv('codeine', 'Ashraf_2024')
    fs = facts(evidence.tables['Tab2'])
    cl = [f for f in fs if f['label_verbatim'] == 'CLcod' and f['statistic'] == 'estimate']
    assert len(cl) == 1
    assert cl[0]['value'] == '110'
    assert cl[0]['unit_verbatim'] == 'L/h'


def test_vora_arbitrary_jats_id_and_final_table():
    evidence = inv('allopurinol', 'Vora_2021')
    fs = facts(evidence.tables['cts12992-tbl-0003'])
    cl = [f for f in fs if 'CL/Fm' in f['label_verbatim'] and f['statistic'] == 'estimate']
    assert cl and cl[0]['value'] == '1.74' and cl[0]['unit_verbatim'] == 'L/h'


def test_soria_gene_sections_and_repeated_phenotype_names():
    evidence = inv('amlodipine', 'Soria-Chacartegui_2023')
    fs = facts(evidence.tables['pharmaceutics-15-00404-t004'])
    nm = {f['gene']: f['value'] for f in fs if f['label_verbatim'] == 'NM' and f['column'] == 2}
    assert nm == {'CYP2D6': '2106.89', 'CYP3A4': '2128.17'}


def test_durdagi_assay_matrix_preserves_sd():
    evidence = inv('montelukast', 'Durdagi_2022')
    fs = [f for f in facts(evidence.tables['tbl1']) if f['statistic'] == 'estimate']
    assert len(fs) == 12
    assert all(f.get('uncertainty', {}).get('kind') == 'SD' for f in fs)
