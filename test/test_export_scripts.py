"""Shipped script templates: Octave-safe CSV writing, libCellML 0.6/0.7 runners, an output grid
fine enough for a fast model, and the MATLAB lag time."""
from pharmacolib.export import cellml, curated, matlab, pd_sweep, sbml


def test_no_writematrix_in_shipped_matlab():
    import inspect
    assert "writematrix(" not in pd_sweep._RUN_M
    assert "writematrix(" not in inspect.getsource(curated.emit_matlab_driver)


def test_cellml_runners_handle_both_libcellml_apis():
    for t in (cellml._RUNNER_PY, cellml._RUNNER_NETWORK_PY):
        assert 'hasattr(generator, "setModel")' in t and "analyserModel()" in t
    code = cellml._RUNNER_PY.format(name="M", tstop=24.0, npts=500)
    compile(code, "run_M.py", "exec")


def test_output_points_resolve_a_fast_iv_curve():
    fast = {"Vc": 10.0, "CL": 100.0, "route": "iv_bolus"}           # k = 10/h
    assert matlab.output_points(fast, 24.0) == 4801
    slow = {"Vc": 100.0, "CL": 5.0, "route": "oral", "ka": 1.0}
    assert matlab.output_points(slow, 24.0) == 500
    assert "{npts}" in sbml._RUNNER_PY and "{npts}" in cellml._RUNNER_PY


def test_simulate_pk_applies_tlag():
    assert "p.Tlag" in matlab._SIMULATE_PK_M and "tspan < tlag" in matlab._SIMULATE_PK_M


def test_matlab_abstol_scales_with_the_dose():
    # a fixed AbsTol of 1e-12 mg failed Octave's ode15s (IDA) at t = 0 for every model
    for t in (matlab._SIMULATE_PK_M, matlab._SIMULATE_NETWORK_M):
        assert "'AbsTol', 1e-10 * max(p.dose, realmin)" in t and "'AbsTol', 1e-12" not in t
        # ...and its first step under the fastest time constant (an IV dose into a stiff model)
        assert "'InitialStep', 1e-6 / kmax" in t


def test_sbml_abstol_scales_with_the_dose():
    # CVODE's fixed 1e-12 stalled at the Tlag switch for an 87.5 g dose (Triheptanoin Lee_2022)
    from pharmacolib.export import sbml
    for t in (sbml._RUNNER_PY, sbml._RUNNER_NETWORK_PY):
        assert "absolute_tolerance = 1e-10 * dose if dose > 0 else 1e-12" in t
