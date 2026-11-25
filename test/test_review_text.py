"""review_text: frequent mechanical causes are templated with the record's own values; any
other cause is put into words by the LLM, whose answer must use only the facts' numbers and no
software vocabulary; without an LLM such a cause keeps the checker's own words."""
import json

from pharmacolib.pk import review_text as rt

REC = {"stem": "Choi_2025", "measured_compound": "dulaglutide", "topology_template": "2C",
       "parameters": [{"name": "CL/F", "value": 0.044, "unit_verbatim": "L/h"},
                      {"name": "V1", "value": 2.8, "unit_verbatim": "L"},
                      {"name": "V2", "value": 3.96, "unit_verbatim": "L"}]}
C8 = ["C8 unreachable/orphan compartment or unlinked metabolite"]


class Backend:
    def __init__(self, *answers):
        self.answers, self.calls = list(answers), []

    def complete_json(self, system, user, schema):
        self.calls.append(user)
        return json.dumps(self.answers.pop(0))


def test_a_templated_cause_needs_no_llm():
    b = Backend()
    out = rt.plain_verdict(REC, drug="dulaglutide", status="model_quarantined",
                           blocking=["model_quarantined: Vd left at base-class defaults"],
                           make_backend_fn=lambda: b)
    assert out["generated_by"] == "template" and not b.calls
    assert out["summary"].startswith("No value for dulaglutide's volume of distribution")


def test_a_cause_without_template_is_written_by_the_llm_from_the_facts():
    b = Backend({"summary": "The peripheral compartment (V2 3.96 L) is not linked to the "
                            "central one.", "detail": "No intercompartmental clearance."})
    out = rt.plain_verdict(REC, drug="dulaglutide", status="rejected", blocking=C8,
                           make_backend_fn=lambda: b)
    assert out["generated_by"] == "llm" and out["facts_hash"]
    assert out["summary"].startswith("The peripheral compartment")
    assert "Extracted — dulaglutide: CL/F 0.044 L/h" in out["detail"]
    assert "V2" in b.calls[0] and "3.96" in b.calls[0]           # the record is in the facts


def test_an_invented_number_or_software_term_is_sent_back_then_dropped():
    b = Backend({"summary": "CL is 12.5 L/h, set by the engineer.", "detail": ""},
                {"summary": "Uses the base-class default.", "detail": ""})
    out = rt.plain_verdict(REC, drug="dulaglutide", status="rejected", blocking=C8,
                           make_backend_fn=lambda: b)
    assert len(b.calls) == 2 and "12.5" in b.calls[1] and "engineer" in b.calls[1]
    assert out["generated_by"] == "raw"                        # the checker's own words
    assert out["summary"].startswith("C8 unreachable/orphan compartment")


def test_llm_text_is_reused_while_the_facts_are_unchanged():
    b = Backend({"summary": "Peripheral compartment unreachable.", "detail": "x"})
    first = rt.plain_verdict(REC, drug="dulaglutide", status="rejected", blocking=C8,
                             make_backend_fn=lambda: b)
    again = rt.plain_verdict(REC, drug="dulaglutide", status="rejected", blocking=C8,
                             make_backend_fn=lambda: b, previous=first)
    assert again["summary"] == first["summary"] and len(b.calls) == 1


def test_without_an_llm_an_untemplated_cause_keeps_the_checkers_words():
    out = rt.plain_verdict(REC, drug="dulaglutide", status="rejected", blocking=C8)
    assert out["generated_by"] == "raw"
    assert out["summary"] == "C8 unreachable/orphan compartment or unlinked metabolite."


def test_prompt_is_overridable(monkeypatch):
    from pharmacolib import config_loader
    monkeypatch.setitem(config_loader.PROMPTS, "reviewer", {"verdict_system": "CUSTOM"})
    seen = {}

    class B:
        def complete_json(self, system, user, schema):
            seen["system"] = system
            return json.dumps({"summary": "Unlinked compartment.", "detail": ""})
    rt.plain_verdict(REC, drug="dulaglutide", status="rejected", blocking=C8,
                     make_backend_fn=lambda: B())
    assert seen["system"] == "CUSTOM"


def test_the_note_names_its_model_and_another_model_re_asks():
    who = {"model": "glm-5.3-flash", "backend": "ollama", "host": "ollama.com"}
    b = Backend({"summary": "Peripheral compartment unreachable.", "detail": ""},
                {"summary": "V2 is not linked to the central compartment.", "detail": ""})
    first = rt.plain_verdict(REC, drug="dulaglutide", status="rejected", blocking=C8,
                             make_backend_fn=lambda: b, written_by=who)
    assert first["written_by"] == who and first["written_at"]
    same = rt.plain_verdict(REC, drug="dulaglutide", status="rejected", blocking=C8,
                            make_backend_fn=lambda: b, written_by=who, previous=first)
    assert same == first and len(b.calls) == 1
    other = rt.plain_verdict(REC, drug="dulaglutide", status="rejected", blocking=C8,
                             make_backend_fn=lambda: b, previous=first,
                             written_by={**who, "model": "qwen3.8:27b-mtp-q8_0"})
    assert len(b.calls) == 2 and other["written_by"]["model"] == "qwen3.8:27b-mtp-q8_0"


def test_written_by_label_keeps_only_the_hostname():
    assert rt.written_by_label("ollama", "glm-5.3-flash", "https://ollama.com") == \
        {"model": "glm-5.3-flash", "backend": "ollama", "host": "ollama.com"}


def test_docs_show_who_reviewed():
    from pharmacolib.docs import build as B
    rv = {"final_status": "rejected", "blocking_reasons": C8,
          "reviewer_guidance": {"summary": "V2 is unlinked.", "detail": "",
                                "generated_by": "llm",
                                "written_by": {"model": "glm-5.3-flash"}}}
    out = "\n".join(B._render_guidance(rv))
    assert out.startswith("### Reviewer guidance") and "<sub>reviewed by glm-5.3-flash</sub>" in out
    raw = "\n".join(B._render_guidance({"final_status": "rejected", "blocking_reasons": C8}))
    assert "not yet put into words by an LLM" in raw
