"""export.pgx_formats: SBML, CellML and MATLAB of a PGx model, the phenotype as a parameter.

The merges take the format's own emitter output per phenotype and must (1) select each
phenotype's values by `metabolizer`, (2) keep the reference values as the default, and
(3) refuse variants that differ in more than parameter values.
"""
import re

import pytest

from pharmacolib.export import pgx_formats as pf
from pharmacolib.export import cellml as cellml_x
from pharmacolib.export import matlab as matlab_x
from pharmacolib.export import sbml as sbml_x


def _p(**kw):
    return sbml_x._fixed(2, "oral", Vp=[20.0], Q=[2.0], **kw)


VARIANTS = {"Normal": _p(CL=5.0), "Poor": _p(CL=2.0), "Intermediate": _p(CL=3.5)}


def test_sbml_merge_selects_phenotype_values():
    libsbml = pytest.importorskip("libsbml")
    pytest.importorskip("simplesbml")
    texts = {ph: sbml_x.build_pk_sbml(p, name="X_ref") for ph, p in VARIANTS.items()}
    out = pf.merge_sbml(texts, "X_ref_PGx_CYP2C19", "CYP2C19")
    m = libsbml.readSBMLFromString(out).getModel()
    assert m.getId() == "X_ref_PGx_CYP2C19"
    assert m.getParameter("metabolizer").getValue() == 4
    ias = {ia.getSymbol(): libsbml.formulaToL3String(ia.getMath()) for ia in m.getListOfInitialAssignments()}
    assert ias, "a changed parameter must be selected by an initial assignment"
    for f in ias.values():
        assert "metabolizer == 2" in f and "metabolizer == 3" in f


def test_sbml_merge_refuses_a_structural_difference():
    pytest.importorskip("simplesbml")
    texts = {"Normal": sbml_x.build_pk_sbml(_p(), name="X"),
             "Poor": sbml_x.build_pk_sbml(sbml_x._fixed(1, "oral"), name="X")}
    with pytest.raises(pf.MergeError):
        pf.merge_sbml(texts, "X_PGx_G", "G")


def test_cellml_merge_replaces_initial_values_with_piecewise():
    texts = {ph: cellml_x.build_pk_cellml(p, name="X_ref") for ph, p in VARIANTS.items()}
    out = pf.merge_cellml(texts, "X_ref_PGx_CYP2C19", "X_ref", "CYP2C19")
    assert 'name="X_ref_PGx_CYP2C19"' in out
    assert '<variable name="metabolizer" units="dimensionless" initial_value="4"/>' in out
    changed = re.findall(r"<apply><eq/><ci>(\w+)</ci><piecewise>", out)
    assert changed
    for n in changed:
        assert re.search(rf'<variable name="{n}" units="[^"]+"/>', out), f"{n} keeps no initial_value"
    lc = pytest.importorskip("libcellml")
    model = lc.Parser().parseModel(out)
    v = lc.Validator()
    v.validateModel(model)
    assert v.errorCount() == 0, v.error(0).description()


def test_cellml_merge_refuses_an_equation_difference():
    a = cellml_x.build_pk_cellml(_p(), name="X")
    b = a.replace("<minus/>", "<plus/>", 1)
    with pytest.raises(pf.MergeError):
        pf.merge_cellml({"Normal": a, "Poor": b}, "X_PGx_G", "X", "G")


def test_matlab_merge_switches_the_changed_fields():
    texts = {ph: matlab_x.params_m("X_ref_params", "drug", p, source="S / reference")
             for ph, p in VARIANTS.items()}
    out = pf.merge_matlab(texts, "X_ref_PGx_CYP2C19", "X_ref", "CYP2C19")
    assert out.startswith("function p = X_ref_PGx_CYP2C19_params(metabolizer)")
    assert "if nargin < 1, metabolizer = 4; end" in out
    assert "case 2   % Poor metabolizer" in out and "case 3   % Intermediate metabolizer" in out
    assert "case 4" not in out                       # the reference is the default body
    assert out.rstrip().endswith("end")
    assert "p.name  = 'X_ref_PGx_CYP2C19_params';" in out


def test_runners_take_the_phenotype():
    run_py = ('"""doc X_ref"""\nimport json\nimport os\nBASE = os.path.join("X_ref")\n'
              'r = te.loadSBMLModel(BASE + ".sbml")\n')
    t = pf.runner_sbml(run_py, "X_ref", "X_ref_PGx_G", "G")
    assert "METABOLIZER = int(sys.argv[1])" in t and 'BASE += "_" + PHENOTYPES' in t
    assert "X_ref_PGx_G" in t
    run_m = "% Run X_ref\nhere = 1;\np = X_ref_params();\nprint(fig, fullfile(here, 'X_ref.png'));\n"
    t = pf.runner_matlab(run_m, "X_ref", "X_ref_PGx_G", "G")
    assert "p = X_ref_PGx_G_params(metabolizer);" in t
    assert "['X_ref_PGx_G_' phenotypes{metabolizer} '.png']" in t
