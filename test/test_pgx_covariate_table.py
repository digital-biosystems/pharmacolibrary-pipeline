"""scholarpgx: a genotype effect fitted INTO the paper's model is read from the model table as
printed — θgenotype(CA)= cells (allopurinol Vora_2021), per-allele coefficients expanded by the
stated genetic model (allopurinol Wen_2023), target~phenotype rows (clopidogrel Jung_2024) —
and attached to the parameter the paper's own model carries."""
from pharmacolib.pk import scholarpgx as sp

VORA = [
    ["Parameter", "Estimate (%RSE) [95% CI]", "BSV (%RSE) [95% CI]"],
    ["PK model", "PK model", "PK model"],
    ["V/Fm(L)=θV/Fm×(1+θgender)", "θV/Fm = 57.0 (8.05) [48.1, 65.6]", "18.7% (41.7)"],
    ["", "θgender(female) = −0.248 (35.7) [−0.395, −0.067]", "—"],
    ["BaselineSUA(mg/dl)=θBasellineSUA×(1+θgenotype)×(1+θSCR×(SCr‐0.78))",
     "θBaselineSUA= 4.61 (5.64) [4.19, 5.23]", "13.3% (61.4)"],
    ["", "θgenotype(CC)= 0", "—"],
    ["", "θgenotype(CA)= 0.354 (29.3) [0.139, 0.543]", "—"],
    ["", "θgenotype(AA)= 0.244 (40.4) [0.047, 0.452]", "—"],
    ["", "θSCR= 0.488 (24.6) [0.246, 0.717]", "—"],
]
WEN = [
    ["Parameter", "Base model", "Final model", "SIR, median (95%CI)"],
    ["CL/fm (L/h)", "1", "1.05", "1.05 (0.92, 1.22)"],
    ["Effects of covariates on CL/f m"] * 4,
    ["Standardized creatinine clearance (power)", "-", "0.45", "0.45 (0.18, 0.73)"],
    ["SLC22A12 rs505802 T allelea", "-", "0.32", "0.32 (0.13, 0.55)"],
    ["Effects of covariates on SU"] * 4,
    ["PDZK1 rs12129861 A allele on IC50a", "-", "−0.27", "−0.27 (−0.38, −0.13)"],
]
WEN_NOTE = ("SU, serum urateaAn additive genetic model was assumed for the effect of SNPs on the "
            "PKPD parameters. The fractional effect of genotype was calculated as 1 + estimated "
            "effect per allele.")
WEN_TEXT = "The SLC22A12 (URAT1) rs505802C>T … PDZK1 rs12129861G>A on IC50"
JUNG = [
    ["Parameters", "Population mean", "Standard deviation"],
    ["fm1", "0.125 FIX", "0.255 (16.0)"],
    ["fm1~IM", "−0.450 (29.8)", ""],
    ["fm1~PM", "−0.996 (17.6)", ""],
    ["fm2", "0.960 FIX", "1.130 (16.7)"],
    ["fm2~IM", "−1.428 (29.8)", ""],
    ["fm2~PM", "−2.432 (24.2)", ""],
]


def test_theta_genotype_cells_under_the_equation_row():
    [e] = sp.covariate_effects(VORA, "", "", "t3")
    assert e["target_label"] == "Baseline SUA" and e["form"] == "fractional"
    assert e["theta"] == {"CC": 0.0, "CA": 0.354, "AA": 0.244} and e["reference"] == "CC"


def test_per_allele_coefficients_expand_by_the_stated_model():
    got = {e["gene"]: e for e in sp.covariate_effects(WEN, WEN_NOTE, WEN_TEXT, "T2")}
    assert got["SLC22A12"]["target_label"] == "CL/fm"            # from the section row
    assert got["SLC22A12"]["theta"] == {"CC": 0.0, "CT": 0.32, "TT": 0.64}
    assert got["PDZK1"]["target_label"] == "IC50"                # 'on IC50', footnote stripped
    assert got["PDZK1"]["theta"] == {"GG": 0.0, "GA": -0.27, "AA": -0.54}
    assert got["PDZK1"]["genetic_model"] == "additive" and got["PDZK1"]["reference"] == "GG"
    dom = sp.covariate_effects(WEN, "urateaA dominant genetic model", WEN_TEXT, "T2")
    assert {e["gene"]: e["theta"] for e in dom}["SLC22A12"] == {"CC": 0.0, "CT": 0.32, "TT": 0.32}


def test_target_phenotype_rows_take_the_unprinted_reference():
    got = {e["target_label"]: e for e in sp.covariate_effects(JUNG, "", "extensive metabolizers (EMs)", "T2")}
    assert got["fm1"]["theta"] == {"EM": 0.0, "IM": -0.45, "PM": -0.996}
    assert got["fm2"]["theta"] == {"EM": 0.0, "IM": -1.428, "PM": -2.432}
    assert got["fm1"]["reference"] == "EM"


def test_a_popk_table_without_genotype_rows_states_no_effect():
    assert sp.covariate_effects(WEN[:2] + [["V/fm (L)", "47.7", "59.3", "58.8"]], "", "", "T2") == []
    assert not sp._GENOTYPE_RE.match("CL/fm") and not sp._GENOTYPE_RE.match("V/F")
    assert sp._GENOTYPE_RE.match("C/T") and sp._GENOTYPE_RE.match("wt/mut")


def test_reference_named_in_the_text():
    text = "between the homozygous reference (CC) and heterozygous (CA) groups"
    assert sp._text_reference(text, ["CC", "CA", "AA"]) == "CC"
    assert sp._text_reference("no reference here", ["CC", "CA"]) is None


def test_target_decides_pk_or_pd_and_the_papers_own_code_wins():
    assert sp._applies_for("Q324", "transport") == "pd"         # BCRP on baseline urate
    assert sp._applies_for("Q351", "transport") == "pk"
    assert sp._applies_for(None, "target") == "pd"
    assert sp._prefer_paper_id("Q22", {"Q351", "Q290", "Q322"}) == "Q351"
    assert sp._prefer_paper_id("Q22", {"Q22", "Q351"}) == "Q22"
    assert sp._label_key("CL/fm (L/h)") == sp._label_key("CL/f m") == "cl/fm"


def test_effects_without_a_gene_go_to_the_papers_one_gene():
    effs = [{"gene": None, "target_label": "fm1"}, {"gene": "PDZK1", "target_label": "IC50"}]
    assert sp._effects_for_gene(effs, "CYP2C19", [{"gene": "CYP2C19"}]) == [effs[0]]
    assert sp._effects_for_gene(effs, "PDZK1", [{"gene": "PDZK1"}, {"gene": "SLC22A12"}]) == [effs[1]]
    assert sp._effects_for_gene([{"gene": "ABCG2", "target_label": "x"}], "BCRP",
                                [{"gene": "BCRP"}])[0]["gene"] == "ABCG2"


def test_a_metric_with_one_parsed_stratum_does_not_outrank_a_contrast():
    # brexpiprazole Elmokadem_2022: the EM CL/F cell '1473. 1' does not parse, so CL/F has
    # one stratum; AUC∞ has two and gives the clearance effect
    recs = [{"label_verbatim": "AUC inf — Extensive Metabolizer", "value": 1358},
            {"label_verbatim": "AUC inf — Poor Metabolizer", "value": 2002},
            {"label_verbatim": "CL/F — Poor Metabolizer", "value": 998.8}]
    got = sp._genotype_stratified_theta(recs, None, "brexpiprazole")
    assert got["exposure_inverted"] and round(got["theta"]["Poor Metabolizer"], 4) == -0.3217
