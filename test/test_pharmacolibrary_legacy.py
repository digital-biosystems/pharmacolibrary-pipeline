"""export.pharmacolibrary_legacy: which 06/2025 generated models go, which stay and why.

The GPT mark alone misses 342 generated models (truncated names, combinations) that carry only
'06/2025 initial generated model'; and a model an Example extends must stay, or the library no
longer loads that Example.
"""
from pharmacolib.export import pharmacolibrary_legacy as lg
from pharmacolib.export import pharmacolibrary_models as pm

GEN = 'annotation (Documentation(revisions = "<html><li>06/2025 initial generated model</li></html>"));'
GPT = 'annotation (Documentation(revisions = "<html><li>06/2025 LLM(GPT4.1)</li></html>"));'


def _pkg(d, order):
    d.mkdir(parents=True, exist_ok=True)
    (d / "package.mo").write_text(f"package {d.name}\nend {d.name};\n")
    (d / "package.order").write_text("".join(n + "\n" for n in order))


def _model(d, name, body):
    (d / f"{name}.mo").write_text(f"model {name}\n  {body}\nend {name};\n")


def _lib(tmp_path):
    root = tmp_path / "lib"
    lib = root / "Pharmacolibrary"
    _pkg(lib, ["Examples", "Drugs"])
    _pkg(lib / "Examples", ["UsesBbb"])
    _model(lib / "Examples", "UsesBbb", "extends Pharmacolibrary.Drugs.N_Nervous.N02B_Analgesics.N02BA02_Bbb.Bbb;")
    _pkg(lib / "Drugs", ["N_Nervous", "V_Various"])
    l3 = lib / "Drugs" / "N_Nervous" / "N02B_Analgesics"
    _pkg(lib / "Drugs" / "N_Nervous", ["N02B_Analgesics"])
    _pkg(l3, ["N02BA01_Aaa", "N02BA02_Bbb", "N02BA03_Ccc", "N02BA04_Ddd", "N02BA05_Eee"])
    _pkg(l3 / "N02BA01_Aaa", ["Aaa"]); _model(l3 / "N02BA01_Aaa", "Aaa", GPT)            # goes
    _pkg(l3 / "N02BA02_Bbb", ["Bbb"]); _model(l3 / "N02BA02_Bbb", "Bbb", GEN)            # an Example extends it
    _pkg(l3 / "N02BA03_Ccc", ["Ccc", "Ccc_1", "Ccc_IM", "Ccc_Smith2020_reference"])
    _model(l3 / "N02BA03_Ccc", "Ccc", "extends Ccc_Smith2020_reference; // " + pm.MARK)  # the exporter's alias
    _model(l3 / "N02BA03_Ccc", "Ccc_Smith2020_reference", "// " + pm.MARK)
    _model(l3 / "N02BA03_Ccc", "Ccc_1", GEN)                                             # goes
    _model(l3 / "N02BA03_Ccc", "Ccc_IM", GEN)                                            # own variant
    _pkg(l3 / "N02BA04_Ddd", ["Ddd"]); _model(l3 / "N02BA04_Ddd", "Ddd", GPT)            # keep-list
    _pkg(l3 / "N02BA05_Eee", ["Eee", "Eee_hand"])
    _model(l3 / "N02BA05_Eee", "Eee", GEN)                                               # a hand-written model extends it
    _model(l3 / "N02BA05_Eee", "Eee_hand", "extends Eee;")
    l3v = lib / "Drugs" / "V_Various" / "V09I_Tumour"                                    # a whole level 3 of legacy
    _pkg(lib / "Drugs" / "V_Various", ["V09I_Tumour"])
    _pkg(l3v, ["V09IA01_Fff"])
    _pkg(l3v / "V09IA01_Fff", ["Fff"]); _model(l3v / "V09IA01_Fff", "Fff", GEN)
    (lib / lg.KEEP_REL).parent.mkdir(parents=True)
    (lib / lg.KEEP_REL).write_text("# kept by hand\nN02BA04_Ddd.Ddd  # why\n")
    return root


def test_plan_and_apply(tmp_path):
    root = _lib(tmp_path)
    lib = root / "Pharmacolibrary"
    p = lg.plan(root)
    assert [f.stem for f in p["remove"]] == ["Aaa", "Ccc_1", "Fff"]
    why = {f.stem: w for f, w in p["kept"]}
    assert why["Ddd"] == "keep-list" and why["Ccc_IM"] == "own variant name"
    assert why["Bbb"] == "referenced by Pharmacolibrary.Examples.UsesBbb"
    assert why["Eee"].endswith("N02BA05_Eee.Eee_hand")

    dry = lg.apply(root, p["remove"], dry_run=True)
    assert (lib / "Drugs" / "V_Various" / "V09I_Tumour" / "V09IA01_Fff" / "Fff.mo").is_file()
    pruned = lg.apply(root, p["remove"], dry_run=False)
    assert pruned == dry and {d.name for d in pruned} == {"N02BA01_Aaa", "V09IA01_Fff", "V09I_Tumour"}
    l3 = lib / "Drugs" / "N_Nervous" / "N02B_Analgesics"
    assert (l3 / "package.order").read_text().split() == ["N02BA02_Bbb", "N02BA03_Ccc", "N02BA04_Ddd", "N02BA05_Eee"]
    assert (l3 / "N02BA03_Ccc" / "package.order").read_text().split() == ["Ccc", "Ccc_IM", "Ccc_Smith2020_reference"]
    assert (lib / "Drugs" / "V_Various").is_dir()                       # ATC level 1 stays, empty
    assert (lib / "Drugs" / "V_Various" / "package.order").read_text().split() == []
    assert lg.plan(root)["remove"] == []                                # a second run finds nothing
