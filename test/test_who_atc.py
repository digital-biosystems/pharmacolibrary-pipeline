"""pharmacolib.inputs.who_atc: the WHO ATC/DDD index pages read into the CSV table (offline)."""
from pharmacolib.inputs import who_atc

HEAD = '<div id="content"><p align="right"><a href="./">New search</a></p>'


def link(code, name, desc="no"):
    return f'{code} <b><a href="./?code={code}&showdescription={desc}">{name}</a></b><br/>\n'


GROUP = (HEAD.replace('New search</a>', 'New search</a> <a href="./?code=A&showdescription=yes">Show text</a>')
         + link("A", "ALIMENTARY TRACT AND METABOLISM", "yes") + "<p>"
         + link("A01", "STOMATOLOGICAL PREPARATIONS") + link("A02", "DRUGS FOR ACID RELATED DISORDERS")
         + "</div>")
LEVEL4 = (HEAD + link("A", "ALIMENTARY TRACT AND METABOLISM", "yes") + link("A01", "STOMATOLOGICAL")
          + link("A01A", "STOMATOLOGICAL") + link("A01AA", "Caries prophylactic agents") + "<p><ul><table>"
          "<tr><td>ATC code&nbsp;&nbsp;</td><td>Name</td><td>DDD</td><td>U</td><td>Adm.R</td><td>Note</td></tr>"
          '<tr><td>A01AA01&nbsp;</td><td><a href="./?code=A01AA01&showdescription=yes">sodium fluoride</a>'
          '&nbsp;</td><td>1.1&nbsp;</td><td>mg&nbsp;</td><td>O&nbsp;</td><td>0.5 mg fluoride</td></tr>'
          "<tr><td>&nbsp;</td><td>&nbsp;</td><td>3&nbsp;</td><td>g</td><td>P</td><td></td></tr>"
          '<tr><td>A01AA51&nbsp;</td><td><a href="./?code=A01AA51">sodium fluoride, combinations</a></td>'
          "<td>&nbsp;</td><td>&nbsp;</td><td>&nbsp;</td><td></td></tr></table></ul></div>")


def test_a_group_page_names_its_code_and_lists_the_next_level():
    assert who_atc.code_names(GROUP)["A"] == "ALIMENTARY TRACT AND METABOLISM"
    assert who_atc.children(GROUP, "A") == [("A01", "STOMATOLOGICAL PREPARATIONS"),
                                            ("A02", "DRUGS FOR ACID RELATED DISORDERS")]


def test_the_codes_above_are_not_children():
    assert who_atc.children(LEVEL4, "A01A") == [("A01AA", "Caries prophylactic agents")]


def test_substance_rows_carry_the_code_and_name_onto_further_routes():
    assert who_atc.substances(LEVEL4) == [
        ["A01AA01", "sodium fluoride", "1.1", "mg", "O", "0.5 mg fluoride"],
        ["A01AA01", "sodium fluoride", "3", "g", "P", ""],
        ["A01AA51", "sodium fluoride, combinations", "", "", "", ""]]


def test_rows_walk_the_index_depth_first():
    pages = {"A": GROUP, "A01": HEAD + link("A01A", "STOMATOLOGICAL") + "</div>",
             "A01A": LEVEL4, "A01AA": LEVEL4, "A02": HEAD + "</div>"}

    class Fake:
        def page(self, code):
            return pages[code]

    out = list(who_atc.rows(Fake(), roots=("A",)))
    assert [r[0] for r in out] == ["A", "A01", "A01A", "A01AA", "A01AA01", "A01AA01", "A01AA51", "A02"]
