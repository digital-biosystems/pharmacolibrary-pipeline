"""Every key a screen parser reads must be a field of that screen's schema: a schema-constrained
answer carries ONLY the schema's fields, so a missing one is silently 'unknown' forever
(PDScreen lacked has_exposure_response for a week and the descriptive PD tier admitted nothing)."""
import inspect
import re

import pytest

from pharmacolib.pk import scholarpd, scholarpgx, scholarv2, screen_schema as S


@pytest.mark.parametrize("cls,parser", [
    ("PDScreen", scholarpd._parse_pd_screen),
    ("PGxScreen", scholarpgx._parse_pgx_screen),
    ("PopPKScreen", scholarv2._parse_screen_response),
])
def test_schema_has_every_parsed_key(cls, parser):
    keys = set(re.findall(r'\b(?:d|data|parsed)\.get\(\s*"(\w+)"', inspect.getsource(parser)))
    assert keys, "parser keys not found — update the regex"
    assert keys <= set(getattr(S, cls).model_fields), keys - set(getattr(S, cls).model_fields)
