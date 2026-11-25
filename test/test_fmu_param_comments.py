"""export.fmu reads every modification of a template model, whatever comments sit between
them — the PD sweep emitter annotates each value, and a comment used to swallow the next one."""
from pharmacolib.export.fmu import parameters_from_text, strip_comments

MO = '''model M "desc // not a comment"
  extends Pharmacolibrary.Pharmacodynamic.IndirectTurnoverSweep(
    E0 = 212.67,      // [1]
    Emax = 57.84,  // type IV effect term
    EC50 = 6.732e-05,  // [kg/m3; ng/mL × 1e-06]
    gamma = 1.851, /* block */
    exposure_per_s = 1e-06);   // 1 ng/mL per second
end M;'''


def test_every_modification_survives_the_comments():
    assert parameters_from_text(MO) == {"E0": 212.67, "Emax": 57.84, "EC50": 6.732e-05,
                                        "gamma": 1.851, "exposure_per_s": 1e-06}


def test_comment_markers_inside_strings_are_kept():
    assert strip_comments('a = "x // y"; // gone') == 'a = "x // y"; '
