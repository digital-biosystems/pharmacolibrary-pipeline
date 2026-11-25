"""Patterns shared by public run summaries and the tracked-tree publication check."""
from __future__ import annotations

import re

# Match common private DNS suffixes in URLs and site-specific unqualified/decorated names.
PRIVATE_HOST = re.compile(
    r"\bsasds[n]ode[\w-]*|\bvito(?:[._-]|%2e)[l]ocal\b|"
    r"\bgrafana[.][i]nternal\b|"
    r"\b(?:[a-z0-9-]+\.)+svc[.]cluster[.]local\b|"
    r"https?://(?:[a-z0-9-]+\.)+(?:local|internal|lan|corp)(?=[:/\s\"']|$)|"
    r"https?://(?:10(?:\.\d{1,3}){3}|(?:192\.168|169\.254|172\.(?:1[6-9]|2\d|3[01]))"
    r"(?:\.\d{1,3}){2})(?=[:/\s\"']|$)|"
    r"https?://\[(?:f[cd]|fe[89ab])[0-9a-f:]+\]",
    re.IGNORECASE,
)
# A path of one machine: a home directory of a named user, a VM shared mount.
# (character classes keep this file from matching its own patterns)
PRIVATE_PATH = re.compile(r"/hom[e]/[A-Za-z_][\w.-]*/|/User[s]/[A-Za-z][\w.-]*/"
                          r"|(?<![\w/.-])/medi[a]/[A-Za-z_][\w.-]*/|/vagrant[_]data\b")
SECRET = re.compile(
    r"-----BEGIN (?:[A-Z]+ )?PRIVATE KEY-----|"
    r"(?<!\w)sk-(?:(?:proj|ant-api\d+)-)?[A-Za-z0-9_-]{25,}|"
    r"\bgh[pousr]_[A-Za-z0-9]{30,}|\bgithub_pat_[A-Za-z0-9_]{30,}|"
    r"\b(?:AKIA|ASIA)[A-Z0-9]{16}\b|"
    r"[?&](?:api_?key|access_token|token)=[A-Za-z0-9_-]{20,}|"
    r"https?://[^/@:\s\"']+:[^/@\s\"']+@",
)
_LOG_URL = re.compile(r"https?://[^\s'\"<>]+", re.IGNORECASE)
_LOG_HOST = re.compile(r"\bhost(?:name)?[=: ]+['\"]?[a-z0-9_.:-]+", re.IGNORECASE)
_LOG_KEY = re.compile(
    r"((?:api[_-]?key|key|token)\s*[=:]\s*['\"]?|authorization:\s*(?:bearer\s+)?)"
    r"[^&\s'\"]+", re.IGNORECASE,
)
_BACKEND_LABELS = {"einfracz", "openai", "anthropic", "claudecli", "local", "ollama"}
ENDPOINT_LABEL = "configured endpoint"
# A credential carried in a request URL's query string (NCBI E-utilities: ...&api_key=<hex>).
# requests puts the whole URL into the text of its exceptions, so a logged warning, a findings
# example or a notebook output would copy the key. Only the value goes; the host and path stay.
_URL_SECRET = re.compile(
    r"([?&](?:api[_-]?key|apikey|access[_-]?token|token|key)=)[^&\s'\"<>)]+", re.IGNORECASE)


def public_host(host: str | None) -> str | None:
    return ENDPOINT_LABEL if host and host not in _BACKEND_LABELS else host


def redact_url_secret(text: str) -> str:
    """Mask the value of a credential query parameter, keep the rest of the URL."""
    return _URL_SECRET.sub(r"\1<redacted>", text)


def scrub_exception(exc: BaseException) -> BaseException:
    """Rewrite the message of an exception raised by `requests` so it carries no credential.

    `exc.request` and `exc.response` stay as they are, so handlers that read the status code
    still work. Raise the result with `from None`: the exception chain behind it (urllib3's
    MaxRetryError) holds the same URL and is printed with a traceback."""
    exc.args = tuple(redact_url_secret(a) if isinstance(a, str) else redact_url_secret(str(a))
                     for a in exc.args)
    return exc


def redact_log(text: str) -> str:
    """Do not copy request URLs (even custom DNS names) or credential markers into Git."""
    text = _LOG_URL.sub("<url omitted>", text)
    text = PRIVATE_HOST.sub("<host omitted>", text)
    text = SECRET.sub("<credential omitted>", text)
    text = _LOG_KEY.sub(r"\1<redacted>", text)
    return _LOG_HOST.sub("host <omitted>", text)


# ── scrubbing generated text that is shipped (the research dataset) ───────────────────────
# A host name of the private LLM pool ("<node>.<domain>[:port]").
_PRIVATE_NAME = re.compile(r"[\w.-]*(?:sasds[n]ode|vito[.]local)[\w.-]*(?::\d+)?", re.IGNORECASE)
# A whole path of one machine: the prefix PRIVATE_PATH names, then the rest of the path.
_PRIVATE_PATH_FULL = re.compile(PRIVATE_PATH.pattern + r"[^\s\"'`<>)\]},;]*")
# The default a generated run script gives PHARMACOLIBRARY_MO: ("PHARMACOLIBRARY_MO", "<default>")
_LIB_DEFAULT = re.compile(r"""(PHARMACOLIBRARY_MO["']\s*,\s*)(["'])([^"'\n]*)\2""")
PUBLIC_HOST_LABEL = "configured-endpoint"
PUBLIC_PATH_LABEL = "<local-path>"


def scrub_private(text: str) -> str:
    """The text with the names of private hosts and the paths of one machine replaced.

    For files that ship: a stage file records which host answered (`host: <node>.<domain>`), a
    generated run script names the library path of the machine that wrote it. A library default
    that is a private path becomes empty (the script then asks for PHARMACOLIBRARY_MO); every
    other private path becomes <local-path>, every private host configured-endpoint."""
    def lib(m):
        return m.group(1) + m.group(2) + ("" if PRIVATE_PATH.search(m.group(3)) else m.group(3)) + m.group(2)
    text = _LIB_DEFAULT.sub(lib, text)
    text = _PRIVATE_NAME.sub(PUBLIC_HOST_LABEL, text)
    text = PRIVATE_HOST.sub(PUBLIC_HOST_LABEL, text)
    return _PRIVATE_PATH_FULL.sub(PUBLIC_PATH_LABEL, text)


def has_private(text: str) -> bool:
    """True when the text still names a private host or a path of one machine."""
    return bool(PRIVATE_HOST.search(text) or PRIVATE_PATH.search(text) or _PRIVATE_NAME.search(text))
