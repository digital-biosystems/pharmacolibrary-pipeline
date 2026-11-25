"""export.adme_sqlite.clinpgx_evidence: ClinPGx annotations (1A–2B), labels and strong
relationships become one evidence row per (drug, gene, role, kind)."""
from pharmacolib.export import adme_sqlite as A


def _w(p, header, rows):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in rows))


def test_clinpgx_rows(tmp_path, monkeypatch):
    monkeypatch.setattr(A, "CLINPGX", tmp_path)
    H = ["Clinical Annotation ID", "Variant/Haplotypes", "Gene", "Level of Evidence", "Level Override",
         "Level Modifiers", "Score", "Phenotype Category", "PMID Count", "Evidence Count", "Drug(s)",
         "Phenotype(s)", "Latest History Date (YYYY-MM-DD)", "URL", "Specialty Population"]
    row = lambda lvl, cat, url: ["1", "rs1", "CYP2C19", lvl, "", "", "", cat, "", "", "clopidogrel", "", "", url, ""]
    _w(tmp_path / "clinicalAnnotations" / "clinical_annotations.tsv", H,
       [row("1A", "Efficacy", "u1"), row("2A", "Efficacy", "u2"), row("3", "Toxicity", "u3"),
        row("1A", "Metabolism/PK", "u4")])
    _w(tmp_path / "drugLabels" / "drugLabels.tsv",
       ["PharmGKB ID", "Name", "Source", "Biomarker Flag", "Testing Level", "Has Prescribing Info",
        "Has Dosing Info", "Has Alternate Drug", "Has Other Prescribing Guidance", "Cancer Genome",
        "Prescribing", "Chemicals", "Genes", "Variants/Haplotypes", "Latest History Date (YYYY-MM-DD)"],
       [["PA1", "", "FDA", "", "Actionable PGx", "", "", "", "", "", "", "clopidogrel", "CYP2C19", "", ""],
        ["PA2", "", "EMA", "", "Actionable PGx", "", "", "", "", "", "", "clopidogrel", "CYP2C19", "", ""]])
    _w(tmp_path / "relationships" / "relationships.tsv",
       ["Entity1_id", "Entity1_name", "Entity1_type", "Entity2_id", "Entity2_name", "Entity2_type",
        "Evidence", "Association", "PK", "PD", "PMIDs"],
       [["PA124", "CES1", "Gene", "PA449053", "clopidogrel", "Chemical", "SummaryAnnotation", "associated", "", "PD", ""],
        ["PA125", "XYZ", "Gene", "PA449053", "clopidogrel", "Chemical", "VariantAnnotation", "associated", "", "", ""],
        ["PA126", "ABC", "Gene", "PA449053", "clopidogrel", "Chemical", "SummaryAnnotation", "not associated", "", "", ""]])
    out = A.clinpgx_evidence({"clopidogrel": "clopidogrel"}, {"PA449053": "clopidogrel"})["clopidogrel"]
    by = {(g, r, e): s for g, r, e, s, u in out}
    assert by[("CYP2C19", "efficacy", "clinpgx_annotation")] == "level 1A · 2 annotations"   # level 3 dropped
    assert by[("CYP2C19", "metabolism/PK", "clinpgx_annotation")] == "level 1A"
    assert ("CYP2C19", "toxicity", "clinpgx_annotation") not in by
    assert by[("CYP2C19", "actionable pgx", "clinpgx_label")] == "EMA, FDA label"
    assert by[("CES1", "associated (PD)", "clinpgx_relation")] == "SummaryAnnotation"
    assert not any(g in ("XYZ", "ABC") for g, *_ in out)      # variant-only / not associated
