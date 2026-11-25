"""A PMC formula's TeX preamble neither enters the JATS-derived text nor a record key
(ibuprofen Morse_2022, 2026-11-03)."""
import xml.etree.ElementTree as ET

from pharmacolib.extract import jats
from pharmacolib.pk import scholarv2 as v2

MORSE = ("Sh\\documentclass[12pt]{minimal} \\usepackage{amsmath} \\usepackage{wasysym} "
         "\\setlength{\\oddsidemargin}{-69pt} \\begin{document}$$\\eta$$\\end{document}η%")


def test_jats_formula_alternatives_give_one_form():
    th = ET.fromstring(
        "<th>Sh<inline-formula><alternatives><tex-math>\\documentclass[12pt]{minimal} "
        "\\usepackage{amsmath} \\begin{document}$$\\eta$$\\end{document}</tex-math>"
        "<math><mi>η</mi></math><inline-graphic/></alternatives></inline-formula>%</th>")
    assert jats._txt(th) == "Shη%"


def test_jats_tex_only_formula_loses_its_preamble():
    p = ET.fromstring("<p>CL = <tex-math>\\documentclass{minimal}\\begin{document}$$\\theta_1$$"
                      "\\end{document}</tex-math> L/h</p>")
    assert jats._txt(p) == "CL = \\theta_1 L/h"


def test_population_slug_drops_tex_and_is_capped():
    assert v2._pop_slug(MORSE) == "sh"
    assert v2._pop_slug("5 mg/kg") == "5_mg_kg" and v2._pop_slug("HDP (n = 17)") == "hdp"
    long = "final s ibuprofen final model estimates rse shrinkage and bootstrap median ci"
    s = v2._pop_slug(long)
    assert len(s) <= 60 and not s.endswith("_")
    assert v2._pop_slug("final s-ibuprofen final model estimates (RSE) shrinkage") == \
        "final_s_ibuprofen_final_model_estimates_rse_shrinkage"
