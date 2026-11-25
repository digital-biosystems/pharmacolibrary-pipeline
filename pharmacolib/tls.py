"""TLS verification of outgoing requests: on. One switch turns it off, for a network whose proxy
re-signs HTTPS with a CA that is not in the system bundle:

    PK_AGENT_INSECURE_SSL=1        (also accepted: PK_INSECURE_SSL=1)

Prefer REQUESTS_CA_BUNDLE (or SSL_CERT_FILE) pointing at the proxy's CA: `requests` and the
OpenAI/Anthropic clients then verify against it and nothing is switched off.
"""
from __future__ import annotations

import os

_TRUE = {"1", "true", "yes", "on"}


def insecure() -> bool:
    """True only when the operator asked for verification to be skipped."""
    return any(os.environ.get(v, "").strip().lower() in _TRUE
               for v in ("PK_AGENT_INSECURE_SSL", "PK_INSECURE_SSL"))


def verify() -> bool:
    """The `verify=` argument of a requests call. Silences urllib3's per-request warning when (and
    only when) verification is off by request."""
    if insecure():
        silence_warnings()
        return False
    return True


def silence_warnings() -> None:
    try:
        import urllib3
        urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)
    except Exception:
        pass
