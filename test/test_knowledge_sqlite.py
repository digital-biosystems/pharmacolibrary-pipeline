"""export/knowledge_sqlite.py: the passages the Query chat's model reads."""
from pharmacolib.export import knowledge_sqlite as ks


def test_clean_drops_drugbank_reference_keys_and_keeps_linked_names():
    s = ks._clean("Superior to [aspirin] in outcomes.[L12207,A176173]\r\n\r\n**General** effects")
    assert s == "Superior to aspirin in outcomes.\nGeneral effects"


def test_chunks_split_at_sentences_within_the_limit():
    text = " ".join(f"Sentence number {i} says something about clearance." for i in range(40))
    parts = ks._chunks(text, limit=200)
    assert len(parts) > 1 and all(len(p) <= 200 for p in parts)
    assert " ".join(parts) == text


def test_an_overlong_sentence_is_cut_at_words():
    text = "word " * 600
    parts = ks._chunks(text.strip(), limit=300)
    assert all(len(p) <= 600 for p in parts) and all(not p.startswith(" ") for p in parts)


def test_drugbank_xml_gives_the_untruncated_top_level_fields(tmp_path):
    x = tmp_path / "drugbank.xml"
    x.write_text('<?xml version="1.0"?><drug xmlns="http://www.drugbank.ca">'
                 '<drugbank-id primary="true">DB00331</drugbank-id><drugbank-id>APRD01099</drugbank-id>'
                 '<description>Top.</description><clearance>Approximately 90% within 24 hours.</clearance>'
                 '<products><product><description>nested</description></product></products></drug>',
                 encoding="utf-8")
    d = ks._drugbank_xml(x)
    assert d == {"drugbank_id": "DB00331", "description": "Top.",
                 "clearance": "Approximately 90% within 24 hours."}
