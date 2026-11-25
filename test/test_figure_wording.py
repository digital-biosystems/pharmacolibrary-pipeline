"""The figure rewrites' guard and retry; no model is called."""
from __future__ import annotations

import json
from types import SimpleNamespace

from pharmacolib.export import figure_wording as fw, graph_policy as gp

SOURCE = {"title": "Figure 6. Mean plasma levels after one 600-mg tablet in patients with rheumatoid arthritis",
          "notes": "Circles = plasma; squares = synovial fluid."}


def test_a_good_rewrite_is_accepted_and_null_notes_are_not_a_rejection():
    ok, bad = fw.check(SOURCE, {"title": "Plasma drug level over time, 600-mg dose", "notes": None}, set())
    assert ok == {"title": "Plasma drug level over time, 600-mg dose"} and not bad


def test_the_word_null_is_empty_and_an_empty_title_is_rejected():
    ok, bad = fw.check(SOURCE, {"title": "null", "notes": "null"}, set())
    assert not ok and bad == {"title": "empty title"}


def test_eight_words_in_a_row_of_the_original_or_the_paper_are_rejected():
    close = "mean plasma levels after one 600-mg tablet in patients"
    _, bad = fw.check(SOURCE, {"title": close}, set())
    assert "repeats" in bad["title"]
    paper = fw.runs_of("the drug was given to adults with a long history of arthritis pain")
    _, bad = fw.check({"notes": "n=5"}, {"notes": "given to adults with a long history of arthritis"}, paper)
    assert "repeats" in bad["notes"]


def test_a_number_may_not_be_added_and_the_titles_numbers_stay_except_its_figure_number():
    _, bad = fw.check(SOURCE, {"title": "Plasma level after a 700-mg 600-mg dose"}, set())
    assert "adds numbers" in bad["title"]
    _, bad = fw.check(SOURCE, {"title": "Plasma level in patients with arthritis"}, set())
    assert bad["title"] == "loses numbers ['600']"
    ok, _ = fw.check(SOURCE, {"title": "Plasma level after a 600-mg dose"}, set())
    assert "title" in ok


def test_a_number_written_as_a_word_counts_as_its_digits_and_a_digit_in_a_name_does_not():
    source = {"title": "Levels after 600-mg tablets in eight patients"}
    _, bad = fw.check(source, {"title": "Drug levels after 600-mg tablets"}, set())
    assert bad["title"] == "loses numbers ['8']"
    assert "title" in fw.check(source, {"title": "Drug levels after 600-mg tablets in 8 people"}, set())[0]
    assert "title" in fw.check(source, {"title": "Drug levels after 600-mg tablets in eight people"}, set())[0]
    _, bad = fw.check({"title": "Binding in T3 rats"}, {"title": "Binding in 3 rats"}, set())
    assert bad["title"] == "adds numbers ['3']"
    # "one" need not stay, and may become a digit
    assert "title" in fw.check({"title": "Levels after one tablet"}, {"title": "Levels after a tablet"}, set())[0]
    assert "title" in fw.check({"title": "Levels after one tablet"}, {"title": "Levels after 1 tablet"}, set())[0]


def test_a_number_may_move_between_fields_of_one_figure():
    ok, bad = fw.check(SOURCE, {"title": "Plasma level by dose", "notes": "Given as 600-mg tablets"}, set())
    assert ok == {"title": "Plasma level by dose", "notes": "Given as 600-mg tablets"} and not bad


def test_too_long_is_rejected():
    _, bad = fw.check({"notes": "x"}, {"notes": " ".join(f"word{i}" for i in range(fw.MAX_WORDS + 1))}, set())
    assert "limit" in bad["notes"]


class _Client:
    def __init__(self, answers):
        self.answers, self.asked = list(answers), []
        self.chat = SimpleNamespace(completions=SimpleNamespace(create=self._create))

    def _create(self, **kw):
        self.asked.append(kw["messages"])
        content = json.dumps(self.answers.pop(0))
        return SimpleNamespace(choices=[SimpleNamespace(message=SimpleNamespace(content=content))])


def test_a_rejected_field_is_asked_again_with_the_reason():
    client = _Client([{"title": None, "notes": "Given as tablets"},
                      {"title": "Plasma level after a 600-mg dose", "notes": None}])
    row = fw.rewrite(client, "m", "einfracz", SOURCE, set())
    assert len(client.asked) == 2 and "empty title" in client.asked[1][-1]["content"]
    assert row["title"] == "Plasma level after a 600-mg dose" and row["notes"] == "Given as tablets"
    assert "rejected" not in row and row["sha"] == gp.wording_sha(SOURCE["title"], SOURCE["notes"])


def test_a_field_still_rejected_is_recorded_and_left_out():
    client = _Client([{"title": None}, {"title": "null"}])
    row = fw.rewrite(client, "m", "einfracz", SOURCE, set())
    assert "title" not in row and row["rejected"] == {"title": "empty title"}


def test_the_rewrite_file_holds_no_original_text_and_the_latest_row_wins(tmp_path):
    path = tmp_path / "w.jsonl"
    row = fw.rewrite(_Client([{"title": "Plasma level after a 600-mg dose"}]), "m", "einfracz", SOURCE, set())
    path.write_text(json.dumps(dict(row, title="old")) + "\n" + json.dumps(row) + "\n", encoding="utf-8")
    assert fw.load(path)[row["sha"]]["title"] == "Plasma level after a 600-mg dose"
    assert "arthritis" not in path.read_text(encoding="utf-8")
    assert fw.load(tmp_path / "absent.jsonl") == {}
