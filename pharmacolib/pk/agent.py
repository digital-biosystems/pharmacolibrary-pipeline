#!/usr/bin/env python3
"""
pk/agent.py — iterative PK-parameter agent + shared LLM/schema primitives.

Two roles:

1. PRIMITIVES (imported across the package): the disposition/absorption schema
   (DispositionModel / AbsorptionModel), the tolerant YAML loader (yaml_loads),
   the LLM backends (make_backend → Ollama/OpenAI/Anthropic, each exposing a
   single-shot complete(system, user)), papers_dir / slugify, and the PDF text
   helpers re-exported from pharmacolib.extract.pdf.

2. AGENT: an iterative wrapper around pk.extract_full.extract_full(). For a drug it
   runs extraction round by round and, instead of blindly overwriting the per-source
   pk/{author}_{year}_pk.yaml, it COMPARES a new round against what already exists
   (by LLM-judge / completeness score) and keeps whichever is better. It stops when a
   round yields no improvement. All real extraction (evidence reuse, line-based
   text→records via pk.refine, LLM-as-judge) lives in extract_full — the agent only
   orchestrates and decides.

Usage:
  python -m pharmacolib.pk.agent tolvaptan
  python -m pharmacolib.pk.agent tolvaptan --backend local --rounds 3
  python -m pharmacolib.pk.agent warfarin --backend anthropic --no-judge
"""

from __future__ import annotations

from pharmacolib.llm_defaults import deployment_setting, local_ollama_host, ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND, EINFRACZ_DEFAULT_MODEL
import argparse
import contextlib
import os
import re
import sys
import threading
from pathlib import Path
from typing import List, Optional, Union
from urllib.parse import urlsplit

# A PK parameter is either a plain number OR — when a paper defines it via a covariate
# model — a verbatim equation string (e.g. "12.6*(WT/70)^0.75*(1-0.3*CYP2D6)"). Such
# strings are preserved through extraction and evaluated later by the engineer agent, so
# the scholar side never has to estimate a number for a covariate-defined parameter.
PKValue = Union[float, str]

import yaml
from pydantic import BaseModel, Field, model_validator

from pharmacolib import paths
REPO_ROOT = paths.REPO_ROOT
DRUGS_DIR = REPO_ROOT / "knowledgebase" / "drugs"
# Max characters of a single paper sent to the model.  Override with PHARMACOLIB_MAX_PAPER_CHARS.
MAX_PAPER_CHARS = int(os.environ.get("PHARMACOLIB_MAX_PAPER_CHARS", "120000"))


# ── output schema ───────────────────────────────────────────────────────────────
class AbsorptionModel(BaseModel):
    administering_route: str = ""
    bioavailability: Optional[float] = Field(default=None, ge=0, le=1)
    ka: Optional[PKValue] = None                 # number or covariate-equation string
    ka_unit: Optional[str] = "1/h"
    Tlag: Optional[float] = None
    Tlag_unit: Optional[str] = "min"
    dose: Optional[float] = None
    dose_unit: Optional[str] = "mg"
    dose_duration: Optional[float] = None
    source: str = "estimated"     # "literature" | "estimated"
    notes: str = ""


class DispositionModel(BaseModel):
    # PK parameters extracted from the literature. Physicochemical / identity fields
    # (ATC, description, molar_mass, logP, logS, doi) are intentionally NOT here — they
    # are not extracted from papers; they come from public databases / the drug manifest.
    drug: str
    pk_description: str = ""
    number_of_compartments: int = 1
    # CL / V / Vp / Q may each be a number OR a covariate-equation string (see PKValue).
    volume_of_distribution: Optional[PKValue] = None
    volume_of_distribution_unit: str = "L"
    clearance: Optional[PKValue] = None
    clearance_unit: str = "L/h"
    peripheral_vd: List[PKValue] = []
    peripheral_vd_unit: List[str] = []
    central_peripheral_clearance: List[PKValue] = []
    central_peripheral_clearance_unit: List[str] = []
    routes: List[AbsorptionModel] = []
    source: str = "estimated"
    notes: str = ""
    llm_id: str = ""

    @model_validator(mode="after")
    def _reconcile(self):
        n = max(int(self.number_of_compartments or 1), 1)
        if self.peripheral_vd:
            n = max(n, len(self.peripheral_vd) + 1)
        self.number_of_compartments = n
        k = n - 1
        self.peripheral_vd = self.peripheral_vd[:k]
        self.peripheral_vd_unit = self.peripheral_vd_unit[:k]
        self.central_peripheral_clearance = self.central_peripheral_clearance[:k]
        self.central_peripheral_clearance_unit = self.central_peripheral_clearance_unit[:k]
        return self


# ── YAML helpers (tolerant of unquoted colons, a common LLM failure) ────────────
def _quote_colon_scalars(text: str) -> str:
    out = []
    for line in text.splitlines():
        m = re.match(r"^(\s*(?:- )?[A-Za-z_][\w]*):\s+(\S.*)$", line)
        if m:
            key, val = m.group(1), m.group(2).strip()
            if (": " in val or val.endswith(":")) and val[:1] not in {'"', "'", "[", "{", "|", ">", "&", "*", "#"}:
                safe = val.replace("\\", "\\\\").replace('"', '\\"')
                out.append(f'{key}: "{safe}"')
                continue
        out.append(line)
    return "\n".join(out)


def yaml_loads(text: str):
    if not text:
        return None
    m = re.search(r"```(?:ya?ml|json)?\s*(.*?)```", text, re.DOTALL)
    body = m.group(1) if m else text
    try:
        return yaml.safe_load(body)
    except yaml.YAMLError:
        pass
    try:
        return yaml.safe_load(_quote_colon_scalars(body))   # repair unquoted colons
    except yaml.YAMLError:
        return None                                          # best-effort: never raise


# ── drug / paper access ─────────────────────────────────────────────────────────
def slugify(name: str) -> str:
    return "drug_" + re.sub(r"[^a-z0-9]+", "_", name.strip().lower()).strip("_")


def papers_dir(name: str) -> Path:
    """The drug's papers/ directory, spanning drugs/ + drugs_non_atc/.

    slugify() drops every non-ASCII letter, so a drug whose name carries one —
    '2_deoxy_2_fluoro_α_d_glucose', 36 of them in the KB, nearly all IUPAC names under
    drugs_non_atc/ — slugs to a directory that does not exist while its REAL directory keeps
    the character. paths.find_drug_dir resolves those (it matches directory names, not a
    re-slug), so the raw name is tried too before giving up. Found by pk.crosscheck --source
    all, which failed on each of them in turn and skipped the drug."""
    from pharmacolib import paths as kb_paths
    for candidate in (slugify(name), name):
        d = kb_paths.find_drug_dir(candidate)
        if d is not None and (d / "papers").is_dir():
            return d / "papers"
    raise FileNotFoundError(
        f"no papers directory for {name!r} "
        f"(looked in {kb_paths.find_drug_dir(slugify(name))})")


from pharmacolib.extract.pdf import (
    GROBID_DEFAULT_URL,
    grobid_available,
    grobid_text,
    pdfplumber_text,
    read_pdf_text as _pdf_text,
)


def _drug_matches(submitted: str, target: str) -> bool:
    """Return True if the submitted drug name is close enough to the target."""
    s, t = submitted.strip().lower(), target.strip().lower()
    return s == t or s in t or t in s


# ── LLM backends (single-shot complete(); refine/extract_full drive the prompts) ──
class Backend:
    """One model behind a single-shot complete(system, user) -> str call."""
    def complete(self, system: str, user: str) -> str:  # pragma: no cover
        raise NotImplementedError

    def complete_json(self, system: str, user: str, schema: dict) -> str:
        """Structured-output variant: return text that is a JSON object matching *schema*.
        Base implementation embeds the schema in the prompt (best-effort) — backends that
        support grammar / schema-constrained decoding override this for guaranteed-valid
        output. Callers still parse tolerantly."""
        import json as _json
        aug = (user + "\n\nReturn ONLY a JSON object matching this JSON Schema exactly — "
               "no prose, no markdown fences:\n" + _json.dumps(schema))
        return self.complete(system, aug)


# Local-Ollama fallback used when a remote host is unreachable. Worse model, but keeps
# the pipeline moving; the primary host is retried on the very next call (no state change).
FALLBACK_OLLAMA_MODEL = "qwen3.6:35b"


def _is_ollama_conn_error(e: Exception) -> bool:
    """True when an Ollama call failed for a transport/connection reason (host down,
    reset, timeout) — as opposed to a model/prompt error."""
    if isinstance(e, (ConnectionError, TimeoutError, OSError)):
        return True
    try:
        import httpx
        if isinstance(e, httpx.HTTPError):
            return True
    except Exception:
        pass
    msg = str(e).lower()
    return any(s in msg for s in
               ("connection", "refused", "reset", "timed out", "timeout", "unreachable",
                "max retries", "broken", "failed to establish"))


# ── host-down policy ──────────────────────────────────────────────────────────
# Two ways to survive an unreachable Ollama host:
#
#   fallback (default)  reroute THIS call to the local Ollama. Keeps a long unattended run
#                       moving, but silently swaps the MODEL — fatal for a benchmark or a
#                       regression run, whose whole output is "how did THIS model score".
#   --no-fallback       never swap the model. Log loudly and poll the primary host every
#                       PK_OLLAMA_WAIT_SECONDS until it answers, then retry the same call.
#                       A dropped VPN/host can be fixed by hand while the run waits.
#
# Set by --no-fallback on the run scripts, or PK_OLLAMA_NO_FALLBACK=1 directly.
NO_FALLBACK_ENV = "PK_OLLAMA_NO_FALLBACK"
WAIT_SECONDS_ENV = "PK_OLLAMA_WAIT_SECONDS"        # poll interval while a host is down
WAIT_MAX_ENV = "PK_OLLAMA_WAIT_MAX_SECONDS"        # give up after this long (0/unset = wait forever)


def no_fallback() -> bool:
    """True when the local-Ollama fallback is disabled (wait for the primary instead)."""
    return os.environ.get(NO_FALLBACK_ENV, "").strip().lower() in {"1", "true", "yes", "on"}


def _wait_seconds() -> float:
    try:
        return max(1.0, float(os.environ.get(WAIT_SECONDS_ENV, "") or 20))
    except ValueError:
        return 20.0


def _wait_max_seconds() -> float:
    try:
        return max(0.0, float(os.environ.get(WAIT_MAX_ENV, "") or 0))
    except ValueError:
        return 0.0


_OLLAMA_CLIENT_ENV_LOCK = threading.RLock()


def ollama_api_key() -> str:
    """Read the hosted Ollama key from env, then its private config file."""
    with _OLLAMA_CLIENT_ENV_LOCK:
        key = os.environ.get("OLLAMA_API_KEY", "").strip()
        if key:
            return key
        from pathlib import Path as _P
        key_file = _P(os.environ.get("OLLAMA_API_KEY_FILE") or
                      "~/.config/pharmacolibrary/ollama_api_key").expanduser()
        try:
            return key_file.read_text(encoding="utf-8").strip()
        except OSError:
            return ""


def ollama_auth_headers(url: str | None = None) -> dict:
    """Bearer auth only for the hosted Ollama endpoint, from env or its private key file.

    Never forward a cloud key to an internal Ollama host.
    """
    if not url or "ollama.com" not in (urlsplit(url).hostname or "").lower():
        return {}
    key = ollama_api_key()
    return {"Authorization": f"Bearer {key}"} if key else {}


def ollama_client(host: str, **kwargs):
    """Create an Ollama client without leaking a hosted API key to an internal endpoint."""
    from ollama import Client

    headers = ollama_auth_headers(host)
    # The ollama SDK reads OLLAMA_API_KEY during Client construction for every host. Mask it
    # while constructing an internal client; the explicit cloud header is passed above.
    with _OLLAMA_CLIENT_ENV_LOCK:
        saved = os.environ.pop("OLLAMA_API_KEY", None)
        try:
            return Client(host=host, headers=headers, **kwargs)
        finally:
            if saved is not None:
                os.environ["OLLAMA_API_KEY"] = saved


def ollama_host_up(url: str, timeout: float = 5.0) -> bool:
    """Cheap liveness probe — /api/tags answers only when the server is actually serving."""
    try:
        import requests
        return requests.get(f"{url.rstrip('/')}/api/tags", timeout=timeout,
                            headers=ollama_auth_headers(url), verify=not _insecure_ssl()).ok
    except Exception:
        return False


def diagnose_host(url: str) -> str:
    """One line saying WHICH link is broken, so a 6-hour outage in the log reads 'DNS' and
    not 'host down'. The two 21,600 s outages of Sep 14 hit node03 and node07 in the same
    minute — the GPUs were fine, the guest's resolver set had gone stale. Order: name → TCP → HTTP."""
    import socket
    from urllib.parse import urlparse
    u = urlparse(url)
    host, port = u.hostname or url, u.port or 80
    try:
        ip = socket.gethostbyname(host)
    except OSError as e:
        return f"DNS: {host!r} does not resolve ({e}) — a resolver problem on THIS machine, not the host"
    try:
        with socket.create_connection((ip, port), timeout=3):
            pass
    except OSError as e:
        return f"TCP: {host} resolves to {ip} but port {port} refuses/times out ({e}) — host or Ollama down"
    return f"HTTP: {host}:{port} accepts connections but /api/tags fails — Ollama is up but not serving"


def wait_for_ollama_host(url: str, err: Exception | str, *, what: str = "call") -> bool:
    """Block until *url* answers again, logging loudly on every poll. True when it came
    back, False when PK_OLLAMA_WAIT_MAX_SECONDS elapsed first.

    Deliberately noisy and deliberately slow: the whole point is that a human watching the
    log can restore the VPN/host/tunnel and have the run pick up where it stopped, instead
    of the run either dying or silently finishing on a different model.
    """
    import time
    interval, limit = _wait_seconds(), _wait_max_seconds()
    t0 = time.monotonic()
    bar = "!" * 78
    print(f"\n{bar}\n[ollama] HOST DOWN: {url}\n"
          f"[ollama]   {type(err).__name__ if isinstance(err, Exception) else 'error'}: {err}\n"
          f"[ollama]   cause: {diagnose_host(url)}\n"
          f"[ollama]   --no-fallback is set, so the model will NOT be swapped for a local one.\n"
          f"[ollama]   WAITING for the host to come back — fix the connection and the run\n"
          f"[ollama]   resumes this {what} by itself. Polling every {interval:.0f}s"
          + (f", giving up after {limit:.0f}s" if limit else ", indefinitely (Ctrl-C to abort)")
          + f".\n{bar}", flush=True)
    n = 0
    while True:
        # Sleep BEFORE probing: the call just failed, so give the host a moment rather than
        # hammering it — and never spin hot if it answers /api/tags but fails the real call.
        time.sleep(interval)
        n += 1
        waited = time.monotonic() - t0
        if ollama_host_up(url):
            print(f"[ollama] host {url} is BACK after {waited:.0f}s "
                  f"({n} poll(s)) — resuming the {what}.", flush=True)
            return True
        if limit and waited >= limit:
            print(f"[ollama] host {url} still down after {waited:.0f}s "
                  f"({WAIT_MAX_ENV}) — giving up.", flush=True)
            return False
        # Re-diagnose every ~10 min: the cause can change (DNS fixed, host still booting).
        extra = f" [{diagnose_host(url)}]" if n % max(1, int(600 / interval)) == 0 else ""
        print(f"[ollama] still down after {waited:.0f}s ({n} poll(s)) — "
              f"retrying {url} in {interval:.0f}s ...{extra}", flush=True)


# ── token accounting ──────────────────────────────────────────────────────────
# Ollama / OpenAI / Anthropic already return exact token counts in every response; the
# pipeline discarded them. Every LLM call is attributed to the (drug, stage) currently active
# (a contextvar the orchestrator sets) and the ACTUAL model used (a fallback-host swap uses a
# different model), and accumulated. Each call also logs a greppable [tokens] line. The
# accumulator is read back per-drug for persistence to papers/_token_usage.yaml and a run
# TOTALS line — see scholar_agent / scholar_agent_set.
import contextvars

_token_ctx: "contextvars.ContextVar[tuple]" = contextvars.ContextVar(
    "pk_token_ctx", default=("", ""))          # (drug, stage)
_TOKENS: dict = {}                             # (drug, stage, model) -> {"in","out","calls"}


@contextlib.contextmanager
def token_context(drug: str | None = None, stage: str | None = None):
    """Scope subsequent LLM calls to a (drug, stage) for token attribution. Either field
    inherits the current value when None, so `token_context(stage='pgx')` keeps the drug."""
    d, s = _token_ctx.get()
    tok = _token_ctx.set((drug if drug is not None else d, stage if stage is not None else s))
    try:
        yield
    finally:
        _token_ctx.reset(tok)


def set_token_context(drug: str | None = None, stage: str | None = None) -> None:
    """Non-scoped setter (persists until changed) for call sites where a `with` block is
    awkward. Either field inherits the current value when None."""
    d, s = _token_ctx.get()
    _token_ctx.set((drug if drug is not None else d, stage if stage is not None else s))


def record_tokens(model: str, in_tok, out_tok) -> None:
    """Attribute one LLM call's reported token counts to the active (drug, stage, model)."""
    try:
        i, o = int(in_tok or 0), int(out_tok or 0)
    except (TypeError, ValueError):
        return
    if i == 0 and o == 0:
        return
    drug, stage = _token_ctx.get()
    t = _TOKENS.setdefault((drug, stage or "?", model or "?"), {"in": 0, "out": 0, "calls": 0})
    t["in"] += i
    t["out"] += o
    t["calls"] += 1
    print(f"[tokens] {drug or '-'}/{stage or '-'}/{model}: in=+{i} out=+{o}", flush=True)


def token_totals() -> dict:
    """Raw accumulator snapshot: {(drug, stage, model): {in, out, calls}}."""
    return {k: dict(v) for k, v in _TOKENS.items()}


def _acc(dst: dict, key: str, v: dict) -> None:
    a = dst.setdefault(key, {"in": 0, "out": 0, "calls": 0})
    a["in"] += v["in"]; a["out"] += v["out"]; a["calls"] += v["calls"]


def token_usage_for_drug(drug: str) -> dict:
    """A drug's token usage rolled up as {total, by_stage, by_model}."""
    by_stage: dict = {}; by_model: dict = {}
    total = {"in": 0, "out": 0, "calls": 0}
    for (d, s, m), v in _TOKENS.items():
        if d != drug:
            continue
        _acc(by_stage, s, v); _acc(by_model, m, v); _acc({"_": total}, "_", v)
    return {"total": total, "by_stage": by_stage, "by_model": by_model}


def token_usage_all() -> dict:
    """Whole-run rollup as {total, by_stage, by_model, by_drug}."""
    by_stage: dict = {}; by_model: dict = {}; by_drug: dict = {}
    total = {"in": 0, "out": 0, "calls": 0}
    for (d, s, m), v in _TOKENS.items():
        _acc(by_stage, s, v); _acc(by_model, m, v)
        _acc(by_drug, d or "-", v); _acc({"_": total}, "_", v)
    return {"total": total, "by_stage": by_stage, "by_model": by_model, "by_drug": by_drug}


def reset_tokens(drug: str | None = None) -> None:
    """Clear the accumulator (all, or just one drug's rows)."""
    if drug is None:
        _TOKENS.clear()
    else:
        for k in [k for k in _TOKENS if k[0] == drug]:
            del _TOKENS[k]


def _num_predict() -> int:
    """Ollama output cap. 8192 truncates a whole-paper structured answer — 51 of 1086 calls
    in the 2026-09-22 scholarv3 run ended exactly there and the JSON was unparseable.
    PK_OLLAMA_NUM_PREDICT raises it for a reader that answers with a whole profile."""
    try:
        return int(os.environ.get("PK_OLLAMA_NUM_PREDICT", "8192") or 8192)
    except ValueError:
        return 8192


def _num_ctx() -> int:
    """Ollama context window. 32k fits the staged pipeline's per-table/per-section calls; a
    whole-paper call (evaluation.naive) needs more and sets PK_OLLAMA_NUM_CTX for itself."""
    try:
        return int(os.environ.get("PK_OLLAMA_NUM_CTX", "32768") or 32768)
    except ValueError:
        return 32768


def _think_off(model: str):
    """The closest a model gets to think=False. gpt-oss cannot stop reasoning, only reduce it:
    sent think=False it still reasons, and with a format= schema Ollama then returns EMPTY
    content (the reasoning tokens are generated and discarded). Every schema-constrained
    gpt-oss call came back '' that way — 417 of 417 review cross-checks read as
    'secondary_empty'. "low" returns JSON on a short region but gives up on a real one
    (amoxicillin Albanell-Fernández_2025, 6,000 characters: 82 tokens, reasoning "Too long …
    Provide empty array", records []); "medium" transcribes it.

    PK_OLLAMA_THINK_LEVEL (low/medium/high/true/false) overrides it for every call. The hosted
    glm-5.3-flash on ollama.com needs "low": sent think=False it writes its reasoning INTO the
    answer ('The user wants me to extract … {"CL": 4.2}'), even under a JSON schema."""
    lvl = os.environ.get("PK_OLLAMA_THINK_LEVEL", "").strip()
    if lvl:
        return {"true": True, "false": False}.get(lvl.lower(), lvl)
    m = (model or "").lower()
    if "gpt-oss" in m:
        return "medium"
    # per model, so one run can mix them: a glm primary checked by gpt-oss needs "low" for the
    # one and "medium" for the other, which a single PK_OLLAMA_THINK_LEVEL cannot express
    return "low" if m.startswith("glm-") else False


class OllamaBackend(Backend):
    # Read/connect timeout (s) for every Ollama HTTP call. Without it the httpx client
    # blocks forever if the server accepts a request but never answers (model hung/OOM),
    # freezing the whole multi-drug run on one paper. On timeout httpx raises a ReadTimeout
    # (an httpx.HTTPError) → _is_ollama_conn_error → complete() fails over to local Ollama.
    # Override with PK_OLLAMA_TIMEOUT (seconds); a big num_predict vision transcription
    # still needs several minutes, so keep it generous.
    _TIMEOUT = float(os.environ.get("PK_OLLAMA_TIMEOUT", "600"))

    def __init__(self, model: str, host: str, **_):
        self.client = ollama_client(host, timeout=self._TIMEOUT,
                                    **({"verify": False} if _insecure_ssl() else {}))
        self.model = model
        self.host = host

    @staticmethod
    def _chat(client, model: str, msgs: list, opts: dict, fmt: dict | None = None) -> str:
        # These are STRUCTURED extraction / classification calls (verbatim numbers, label→
        # Q-code), not reasoning tasks — chain-of-thought adds nothing but spends thousands of
        # thinking tokens per call (qwen3.6 ≈ 4k tokens ≈ minutes each), which dominated the
        # transcribe/interpret runtime. Default think=False (≈3–4× faster); a thinking model
        # otherwise also often burns the whole generation and returns EMPTY. Set
        # PK_OLLAMA_THINK=1 to restore reasoning. Either way, retry once on an empty response.
        # *fmt* (a JSON Schema dict) enables Ollama's grammar-constrained decoding (format=),
        # which makes malformed JSON impossible — the reliability lever the transcribe step
        # needs for open-weight models; thinking is forced off when a schema is in force.
        think = (os.environ.get("PK_OLLAMA_THINK", "").strip().lower() in {"1", "true", "yes", "on"}
                 and fmt is None) or _think_off(model)
        extra = {"format": fmt} if fmt is not None else {}
        resp = client.chat(model=model, messages=msgs, think=think, options=opts, **extra)
        record_tokens(model, resp.get("prompt_eval_count"), resp.get("eval_count"))
        txt = resp["message"].get("content", "") or ""
        if not txt.strip():
            resp = client.chat(model=model, messages=msgs, think=_think_off(model), options=opts,
                               **extra)
            record_tokens(model, resp.get("prompt_eval_count"), resp.get("eval_count"))
            txt = resp["message"].get("content", "") or ""
        return txt

    def _complete(self, system: str, user: str, fmt: dict | None) -> str:
        # num_ctx large enough for full-paper evidence; num_predict so the answer is not truncated.
        if fmt is not None and os.environ.get("PK_OLLAMA_SCHEMA_IN_PROMPT", "").strip().lower() \
                in {"1", "true", "yes", "on"}:
            # The hosted API (ollama.com) ignores format= and answers in markdown; stating the
            # schema in the prompt is what makes it return the JSON object.
            import json as _json
            system = (f"{system}\n\nOutput ONLY a JSON object matching this JSON Schema — no "
                      f"prose, no markdown:\n{_json.dumps(fmt, separators=(',', ':'))}")
        msgs = [{"role": "system", "content": system}, {"role": "user", "content": user}]
        temp = getattr(self, "temperature", 0.0)
        opts = {"temperature": temp, "seed": getattr(self, "seed", 1),
                "top_p": 0.9 if temp > 0 else 1,
                "num_ctx": _num_ctx(), "num_predict": _num_predict()}
        while True:
            try:
                return self._chat(self.client, self.model, msgs, opts, fmt=fmt)
            except Exception as e:
                # Only a transport failure is recoverable here, and only on a remote host —
                # a model/prompt error means the request itself is wrong.
                fallback_url = local_ollama_host()
                if self.host.rstrip("/") == fallback_url.rstrip("/") or not _is_ollama_conn_error(e):
                    raise
                if no_fallback():
                    # Never swap the model: wait for the primary and retry the SAME call, so
                    # the run stays a measurement of the model it was asked to measure.
                    if wait_for_ollama_host(self.host, e, what="call"):
                        continue
                    raise
                # Default: fall back to the local Ollama for THIS call only; the primary host
                # is tried again on the next call.
                print(f"[ollama] host {self.host} failed ({type(e).__name__}: {e}) — falling "
                      f"back to local {fallback_url} / {FALLBACK_OLLAMA_MODEL} for this "
                      f"call (primary retried next call). Use --no-fallback to wait for the "
                      f"primary instead of switching model.", flush=True)
                return self._chat(ollama_client(fallback_url, timeout=self._TIMEOUT),
                                  FALLBACK_OLLAMA_MODEL, msgs, opts, fmt=fmt)

    def complete(self, system: str, user: str) -> str:
        return self._complete(system, user, None)

    def complete_json(self, system: str, user: str, schema: dict) -> str:
        # Ollama grammar-constrained decoding: format=<JSON Schema> guarantees a valid JSON
        # object matching the schema (no regex salvage, no dropped regions).
        return self._complete(system, user, schema)


def _insecure_ssl() -> bool:
    """TLS verification escape hatch for corporate MITM proxies (off by default)."""
    return os.environ.get("PK_AGENT_INSECURE_SSL", "").strip().lower() in {"1", "true", "yes", "on"}


# ── OpenAI-compatible providers ─────────────────────────────────────────────────────────────
# Every provider here speaks OpenAI's /v1/chat/completions protocol and differs only in its
# base URL and key. "openai" is api.openai.com (the SDK's default URL, or OPENAI_BASE_URL);
# "einfracz" is the e-INFRA CZ service. A provider's key comes from its environment variable,
# else from a private key file (mode 600, outside git; <KEY_ENV>_FILE overrides the path). It
# has no default model: pass --model, or set its model_env.
OPENAI_COMPATIBLE = {
    "openai": {"label": "OpenAI", "base_url": None, "url_env": "OPENAI_BASE_URL",
               "key_env": "OPENAI_API_KEY",
               "key_file": "~/.config/pharmacolibrary/openai_api_key", "model_env": None},
    "einfracz": {"label": "e-INFRA CZ", "base_url": "https://llm.ai.e-infra.cz/v1/",
                 "url_env": "EINFRACZ_BASE_URL", "key_env": "EINFRACZ_API_KEY",
                 "key_file": "~/.config/pharmacolibrary/einfracz_api_key",
                 "model_env": "EINFRACZ_MODEL"},
}


# The model families whose reasoning enable_thinking=False is measured to switch off safely
# (see openai_extra_body); every other model on e-INFRA CZ is left as the provider serves it.
THINK_OFF_MODELS = ("qwen3", "kimi")


def openai_extra_body(provider: str, model: str | None) -> dict | None:
    """Provider-specific request fields. e-INFRA CZ serves Qwen with reasoning ON: qwen3.8-27b
    averaged 3,075 output tokens and 19 s per call (dg-L01X-3/-4, 2026-10-06) against ~100
    tokens on the Ollama lane, which sends think=False. vLLM's chat template switch turns it
    off (16 tokens, 0.3 s on the same question), so a Qwen run here matches the Ollama lane.
    EINFRACZ_THINK=1 keeps the reasoning (the 'thinking' benchmark variant).

    Kimi reasons by default too: kimi-k3 spent ~15 min and 7,818 output tokens on one popPK
    call of the ddd benchmark (2026-10-14); the same switch answers in ~1 s with no reasoning.

    Only the families the switch was measured on are switched off. qwen4.0-35b is not one of
    them: with reasoning off it refused 4 of 10 openFDA labels outright, answering NONE in 2
    output tokens, and over-reported two of the rest (54 rows for 26 sentences on axitinib);
    with reasoning on it answered all 10, at ~1,230 output tokens a label against ~157
    (openfda_labels, 2026-12-17). So a model this function does not name reasons as served."""
    if provider != "einfracz" or not str(model or "").lower().startswith(THINK_OFF_MODELS):
        return None
    if (os.environ.get("EINFRACZ_THINK") or "").strip().lower() in {"1", "true", "yes", "on"}:
        return None
    return {"chat_template_kwargs": {"enable_thinking": False}}


def openai_provider(name: str) -> tuple[str | None, str]:
    """(base_url, api_key) of an OpenAI-compatible provider; RuntimeError without a key."""
    p = OPENAI_COMPATIBLE[name]
    url = deployment_setting(p["url_env"], p["url_env"].lower()) or p["base_url"]
    key = (os.environ.get(p["key_env"]) or "").strip()
    if not key and p["key_file"]:
        from pathlib import Path as _P
        f = _P(os.environ.get(p["key_env"] + "_FILE") or p["key_file"]).expanduser()
        if f.is_file():
            key = f.read_text(encoding="utf-8").strip()
    if not key:
        raise RuntimeError(f"{p['key_env']} is not set" +
                           (f" (and no key file {p['key_file']})" if p["key_file"] else ""))
    return url, key


# 502/503: a transient Bad Gateway / Service Unavailable from the API's gateway cost the screen
# a paper (e-INFRA CZ, dulaglutide Gonzalez_2026, 2026-10-22), so it is waited out like a 429.
_RETRY_STATUS = {429, 502, 503}


def _rate_limited(e: Exception) -> bool:
    return getattr(e, "status_code", None) in _RETRY_STATUS or type(e).__name__ == "RateLimitError"


def _rate_limit_retry(call, label: str):
    """Run *call*, waiting out HTTP 429 (and 502/503) instead of raising it. e-INFRA CZ caps a key at
    max_parallel_requests=4; with a dozen groups sharing the key the SDK's own two quick
    retries are spent at once, and a raised 429 costs the caller its paper (the screen skips
    it, PD v3 loses the record) — 330 calls in one afternoon. Backoff 5 s doubling to 60 s,
    with jitter so the waiting processes do not retry in lockstep; gives up (re-raises) after
    PK_RATE_LIMIT_MAX_WAIT seconds (default 1800)."""
    import random
    import time
    limit = float(os.environ.get("PK_RATE_LIMIT_MAX_WAIT") or 1800)
    waited, delay, n = 0.0, 5.0, 0
    while True:
        try:
            return call()
        except Exception as e:
            if not _rate_limited(e) or waited >= limit:
                raise
            n += 1
            if n == 1 or n % 10 == 0:
                code = getattr(e, "status_code", None) or 429
                why = "rate limit" if code == 429 else "gateway"
                print(f"[pk_agent] {label}: HTTP {code} ({why}) — waiting and retrying "
                      f"(attempt {n}, {waited:.0f}s so far)", flush=True)
            d = delay * random.uniform(0.7, 1.3)
            time.sleep(d)
            waited += d
            delay = min(delay * 2, 60.0)


def _connection_error(e: Exception) -> bool:
    """The OpenAI SDK's connection errors, and requests' (the vision call posts with requests:
    'HTTPSConnectionPool … [Errno 101] Network is unreachable' cost Gregoire_2008 its table
    re-read on 2026-11-03)."""
    if type(e).__name__ in {"APIConnectionError", "APITimeoutError"}:
        return True
    try:
        import requests
    except ImportError:
        return False
    return isinstance(e, (requests.exceptions.ConnectionError, requests.exceptions.Timeout))


def _endpoint_up(base_url: str | None) -> bool:
    """True when a TCP connection to the API host opens (any HTTP answer, even 401, is up)."""
    import socket
    from urllib.parse import urlparse
    u = urlparse(base_url or "https://api.openai.com/v1")
    try:
        socket.create_connection((u.hostname, u.port or (80 if u.scheme == "http" else 443)),
                                 timeout=8).close()
        return True
    except OSError:
        return False


def _connection_retry(call, label: str, base_url: str | None):
    """Run *call*, waiting out a lost network instead of raising APIConnectionError. A raised
    connection error costs the caller its paper (PD v3 loses the reading, the summaries come
    back empty): the 2026-10-15 outage of 01:15-03:00 UTC did that to 4 dg groups, while the
    Ollama path waited and resumed. Polls the endpoint every PK_OLLAMA_WAIT_SECONDS (20) until
    it accepts a connection, then retries the same call; gives up after PK_CONNECTION_WAIT_MAX
    seconds (default 21600). An endpoint that is up while the call keeps failing (bad TLS, a
    request the server drops) is retried 3 times, then raised. PK_CONNECTION_WAIT=0 disables."""
    import time
    if os.environ.get("PK_CONNECTION_WAIT", "1").strip().lower() in {"0", "false", "no", "off"}:
        return call()
    try:
        limit = float(os.environ.get("PK_CONNECTION_WAIT_MAX") or 21600)
    except ValueError:
        limit = 21600.0
    interval = _wait_seconds()
    t0, polls, up_fails, was_down = time.monotonic(), 0, 0, False
    while True:
        try:
            result = call()
            if was_down:
                print(f"[pk_agent] {label}: network is BACK after "
                      f"{time.monotonic() - t0:.0f}s ({polls} poll(s)) — call resumed.",
                      flush=True)
            return result
        except Exception as e:
            if not _connection_error(e):
                raise
            waited = time.monotonic() - t0
            if waited >= limit:
                print(f"[pk_agent] {label}: network still down after {waited:.0f}s "
                      f"(PK_CONNECTION_WAIT_MAX) — giving up.", flush=True)
                raise
            if _endpoint_up(base_url):
                up_fails += 1
                if up_fails > 3:
                    raise
            else:
                up_fails = 0
                if not was_down:
                    was_down = True
                    print(f"[pk_agent] {label}: NETWORK DOWN ({e}) — waiting for {base_url} "
                          f"and resuming this call by itself, polling every "
                          f"{interval:.0f}s", flush=True)
            polls += 1
            if was_down and polls % 30 == 0:
                print(f"[pk_agent] {label}: still waiting for the network "
                      f"({waited:.0f}s, {polls} poll(s))", flush=True)
            time.sleep(interval)


class OpenAIBackend(Backend):
    def __init__(self, model: str, provider: str = "openai", **_):
        self.provider = provider
        self.base_url, self.api_key = openai_provider(provider)
        self.model = model
        self._extra = openai_extra_body(provider, model)
        self._insecure = _insecure_ssl()
        self.client = self._build(self._insecure)
        # Reasoning effort for the gpt-5 / o-series reasoning models. Set via the CLI --effort
        # flag (which exports OPENAI_REASONING_EFFORT) or the env var directly; unset ⇒ the
        # API's per-model default (medium for gpt-5). Non-reasoning models reject the parameter,
        # so _reasoning_kw() self-disables (self.effort→None) on the first 400 and retries.
        self.effort = (os.environ.get("OPENAI_REASONING_EFFORT") or "").strip() or None

    def _guarded(self, once):
        """429 backoff; and, once the TLS probe has run (a MITM proxy raises the same error),
        a lost network is waited out instead of raised."""
        label = f"{self.provider}/{self.model}"
        if not self._insecure:
            return _rate_limit_retry(once, label)
        return _connection_retry(lambda: _rate_limit_retry(once, label), label, self.base_url)

    def _reasoning_kw(self) -> dict:
        return {"reasoning_effort": self.effort} if self.effort else {}

    def _effort_unsupported(self, e: Exception) -> bool:
        """True if the error looks like this model rejecting reasoning_effort."""
        msg = str(e).lower()
        return "reasoning_effort" in msg or (
            "unsupported" in msg and "effort" in msg) or (
            "unknown" in msg and "reasoning" in msg)

    def _build(self, insecure: bool):
        from openai import OpenAI
        http_client = None
        if insecure:
            import httpx
            http_client = httpx.Client(verify=False)
            print("[pk_agent] WARNING: TLS verification disabled for OpenAI "
                  "(PK_AGENT_INSECURE_SSL)", flush=True)
        return OpenAI(timeout=900, http_client=http_client, api_key=self.api_key,
                      **({"base_url": self.base_url} if self.base_url else {}))

    def complete(self, system: str, user: str) -> str:
        kw: dict = {}
        # Only send sampling params when actually varying (rounds > 1): some reasoning
        # models (o-series / gpt-5) reject temperature/seed, and round-1 default (0) matches
        # the prior no-argument behavior.
        if getattr(self, "temperature", 0.0) > 0:
            kw = {"temperature": self.temperature, "seed": getattr(self, "seed", 1)}

        def _once():
            resp = self.client.chat.completions.create(
                model=self.model, **kw, **self._reasoning_kw(),
                **({"extra_body": self._extra} if self._extra else {}),
                messages=[{"role": "system", "content": system},
                          {"role": "user", "content": user}])
            u = getattr(resp, "usage", None)
            if u is not None:
                record_tokens(self.model, getattr(u, "prompt_tokens", 0),
                              getattr(u, "completion_tokens", 0))
            return resp.choices[0].message.content or ""

        def _call():
            return self._guarded(_once)
        try:
            return _call()
        except Exception as e:
            if self.effort and self._effort_unsupported(e):
                print(f"[pk_agent] {self.model} rejected reasoning_effort={self.effort} "
                      f"— disabling it for this backend and retrying", flush=True)
                self.effort = None
                return _call()
            # No silent downgrade: a TLS failure behind a re-signing proxy is the operator's to fix
            # (SSL_CERT_FILE pointing at the proxy's CA, or PK_AGENT_INSECURE_SSL=1 on purpose).
            raise

    def complete_json(self, system: str, user: str, schema: dict) -> str:
        # Native structured output: response_format=json_schema forces a valid JSON object.
        kw: dict = {}
        if getattr(self, "temperature", 0.0) > 0:
            kw = {"temperature": self.temperature, "seed": getattr(self, "seed", 1)}
        rf = {"type": "json_schema",
              "json_schema": {"name": "records", "schema": schema}}

        def _once():
            resp = self.client.chat.completions.create(
                model=self.model, **kw, **self._reasoning_kw(),
                **({"extra_body": self._extra} if self._extra else {}), response_format=rf,
                messages=[{"role": "system", "content": system},
                          {"role": "user", "content": user}])
            u = getattr(resp, "usage", None)
            if u is not None:
                record_tokens(self.model, getattr(u, "prompt_tokens", 0),
                              getattr(u, "completion_tokens", 0))
            return resp.choices[0].message.content or ""

        def _call():
            return self._guarded(_once)
        try:
            return _call()
        except Exception as e:
            if self.effort and self._effort_unsupported(e):
                print(f"[pk_agent] {self.model} rejected reasoning_effort={self.effort} "
                      f"— disabling it for this backend and retrying", flush=True)
                self.effort = None
                try:
                    return _call()
                except Exception:
                    return super().complete_json(system, user, schema)
            # Older models / endpoints may reject json_schema — fall back to the prompt-embedded
            # schema (base implementation) rather than failing the extraction.
            return super().complete_json(system, user, schema)


class AnthropicBackend(Backend):
    """Uses the official Anthropic SDK (claude-opus-4-8 by default, adaptive thinking)."""
    def __init__(self, model: str, **_):
        self.api_key = deployment_setting("ANTHROPIC_API_KEY", "anthropic_api_key")
        if not self.api_key:
            raise RuntimeError("Configure ANTHROPIC_API_KEY or the private anthropic_api_key file")
        self.model = model
        self._insecure = _insecure_ssl()
        self.client = self._build(self._insecure)

    def _build(self, insecure: bool):
        import anthropic
        if insecure:
            print("[pk_agent] WARNING: TLS verification disabled for Anthropic "
                  "(PK_AGENT_INSECURE_SSL)", flush=True)
            return anthropic.Anthropic(api_key=self.api_key,
                                       http_client=anthropic.DefaultHttpxClient(verify=False))
        return anthropic.Anthropic(api_key=self.api_key)

    def complete(self, system: str, user: str) -> str:
        def _call():
            resp = self.client.messages.create(
                model=self.model, max_tokens=16000, thinking={"type": "adaptive"},
                system=system, messages=[{"role": "user", "content": user}])
            u = getattr(resp, "usage", None)
            if u is not None:
                record_tokens(self.model, getattr(u, "input_tokens", 0),
                              getattr(u, "output_tokens", 0))
            return "".join(b.text for b in resp.content if b.type == "text")
        return _call()


class ClaudeCLIBackend(Backend):
    """Claude via the logged-in Claude Code CLI (`claude -p`) — uses the claude.ai
    subscription session, NO ANTHROPIC_API_KEY required.

    System prompt passed via --system-prompt (replaces the default), the user/evidence
    via stdin (avoids ARG_MAX), and a neutral cwd so the repo's CLAUDE.md is not injected.
    """
    def __init__(self, model: str = "", **_):
        import shutil
        if not shutil.which("claude"):
            raise RuntimeError("claude CLI not found on PATH (install Claude Code / log in)")
        self.model = model

    def complete(self, system: str, user: str) -> str:
        import subprocess, tempfile
        cmd = ["claude", "-p", "--output-format", "text",
               "--exclude-dynamic-system-prompt-sections"]
        if system:
            cmd += ["--system-prompt", system]
        if self.model:
            cmd += ["--model", self.model]
        r = subprocess.run(cmd, input=user, capture_output=True, text=True,
                           cwd=tempfile.gettempdir(), timeout=1800)
        if r.returncode != 0:
            raise RuntimeError(f"claude CLI failed (rc={r.returncode}): {r.stderr[:300]}")
        return r.stdout.strip()


def make_backend(name: str, model: str, ollama_url: str | None,
                 temperature: float = 0.0, seed: int = 1) -> Backend:
    """Build an LLM backend. *temperature*/*seed* control sampling: 0/1 is the deterministic
    best-guess default; raise temperature (and vary seed) to draw a DIFFERENT sample — used
    by agent_extract for rounds > 1 so each round yields a distinct candidate to compare."""
    if name == "ollama":
        b: Backend = OllamaBackend(model, host=ollama_url or ollama_host())
    elif name == "local":
        b = OllamaBackend(model, host=local_ollama_host())
    elif name in OPENAI_COMPATIBLE:
        if name == "einfracz":                 # the default backend has a default model
            model = model or DEFAULT_MODELS["einfracz"]
        if not model:
            env = OPENAI_COMPATIBLE[name]["model_env"]
            raise ValueError(f"backend {name!r} has no default model: pass --model"
                             + (f" or set {env}" if env else ""))
        b = OpenAIBackend(model, provider=name)
    elif name == "anthropic":
        b = AnthropicBackend(model)
    elif name == "claudecli":
        b = ClaudeCLIBackend(model)
    else:
        raise ValueError(f"unknown backend {name!r}")
    b.temperature = float(temperature)      # read by each backend's complete()
    b.seed = int(seed)
    return b


DEFAULT_MODELS = {"ollama": "qwen3.8:27b-mtp-q8_0", "local": "qwen3.8:27b-q4_K_M",
                  "openai": "gpt-5.4-mini", "anthropic": "claude-opus-4-8",
                  "claudecli": "claude-sonnet-4-6",
                  # EINFRACZ_MODEL, else qwen3.8-27b (pharmacolib.llm_defaults)
                  "einfracz": os.environ.get("EINFRACZ_MODEL") or EINFRACZ_DEFAULT_MODEL}
DEFAULT_VISION_MODELS = {"ollama": "qwen3.8:27b-mtp-q8_0", "local": "qwen3.8:27b-q4_K_M",
                  "openai": "gpt-5.4-mini", "anthropic": "claude-opus-4-8",
                  "claudecli": "claude-sonnet-4-6",
                  "einfracz": (os.environ.get("EINFRACZ_VISION_MODEL") or os.environ.get("EINFRACZ_MODEL")
                               or EINFRACZ_DEFAULT_MODEL)}

# Backends that speak an Ollama-style base URL. The hosted ones route by API key instead, so
# handing them a URL is meaningless.
_SELF_HOSTED = ("ollama", "local")


def resolve_vision(*, backend: str | None, model: str | None, ollama_url: str | None,
                   vision_backend: str | None, vision_model: str | None = None,
                   vision_url: str | None = None) -> tuple[str, str | None, str | None]:
    """Resolve (vision_backend, vision_model, vision_url) from the run's main model/host.

    Most models are multimodal, so a run launched with --model X should digitise figures with
    X too. The old fixed defaults (qwen3.6:27b-q8_0 on private-worker) meant a run silently used
    TWO models — its own token summary reported both, and a benchmark comparing models was
    quietly measuring a blend of them.

    Inheriting the main model is only valid while the vision backend IS the main backend: an
    OpenAI model id means nothing to an Ollama host, so a differing vision backend falls back
    to that backend's own default. Likewise the URL is inherited only for the self-hosted
    backends. An explicitly passed vision_model/vision_url always wins.
    """
    vb = vision_backend or backend or DEFAULT_BACKEND
    same = vb == backend or _VISION_BACKEND_OF.get(backend or "") == vb
    vu = vision_url or (ollama_url if vb in _SELF_HOSTED else None)
    vm = vision_model or (model if same else None)
    # A text-only model (gpt-oss) cannot read a page image: keep the backend's vision default
    # rather than send it pictures. Only an inherited model is checked — an explicit
    # --vision-model is the caller's decision — and an unreachable host (None) keeps it.
    if vm and not vision_model and vb in _SELF_HOSTED and ollama_has_vision(vm, vu) is False:
        fallback = DEFAULT_VISION_MODELS.get(vb)
        print(f"[vision] {vm} has no vision capability — table re-reads use {fallback}",
              flush=True)
        vm = None
    return vb, vm or DEFAULT_VISION_MODELS.get(vb), vu


# The vision backend that speaks to the same provider as a text backend. A benchmark reads its
# page images with the model under test (scholar_agent_set --benchmark), so an OpenAI run's
# table re-reads go to that OpenAI model, not to a local Ollama one.
_VISION_BACKEND_OF = {"ollama": "ollama", "local": "local", "openai": "openai",
                      "einfracz": "einfracz", "anthropic": "claude", "claudecli": "claude"}


def vision_backend_for(backend: str | None) -> str:
    return _VISION_BACKEND_OF.get(backend or DEFAULT_BACKEND, "ollama")


_VISION_CAPS: dict = {}


def ollama_has_vision(model: str, url: str | None) -> bool | None:
    """True/False from the host's /api/show 'capabilities'; None when it cannot be asked
    (host down, older Ollama without the field). Cached per (model, url)."""
    key = (model, url)
    if key in _VISION_CAPS:
        return _VISION_CAPS[key]
    got = None
    if url:
        try:
            import requests
            h = ollama_auth_headers(url)
            r = requests.post(url.rstrip("/") + "/api/show", json={"model": model}, headers=h,
                              timeout=20,
                              verify=not os.environ.get("PK_AGENT_INSECURE_SSL"))
            caps = (r.json() or {}).get("capabilities") if r.ok else None
            got = ("vision" in caps) if isinstance(caps, list) else None
        except Exception:
            got = None
    _VISION_CAPS[key] = got
    return got


# ── iterative agent (reuses pk.extract_full; compares vs existing output) ─────────

def record_quality(records: list[dict]) -> float:
    """Quality score (0-10) for a set of records: mean LLM-judge 'overall', else
    mean completeness × 10, else 0. Used to decide whether a new round beats the
    existing pk/{stem}_pk.yaml."""
    if not records:
        return 0.0
    judged = []
    for r in records:
        ov = (r.get("_judge") or {}).get("overall")
        try:
            judged.append(float(ov))
        except (TypeError, ValueError):
            pass
    if judged:
        return sum(judged) / len(judged)
    compl = [r.get("_completeness") for r in records if r.get("_completeness") is not None]
    return (sum(compl) / len(compl)) * 10 if compl else 0.0


def _group_by_source(records: list[dict]) -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = {}
    for r in records:
        out.setdefault(r.get("_source_paper") or "unknown", []).append(r)
    return out


def _write_records(path: Path, records: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(records, sort_keys=False, allow_unicode=True), encoding="utf-8")


def _load_records(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except yaml.YAMLError:
        return []
    return data if isinstance(data, list) else []


def reconcile_consensus(
    pk_dir: Path, stem: str, new_recs: list[dict] | None = None,
) -> tuple[list[dict], float] | tuple[None, None]:
    """Pick the best record set for one paper (*stem*) across every model that has
    ever extracted it — not just successive rounds of the SAME model.

    Candidate pool: the just-produced *new_recs* (if any), the existing canonical
    pk/{stem}_pk.yaml, and every pk/{stem}_pk__{backend}_{model}.yaml on disk.  Each
    candidate's model identity comes from the records' own "_model" field (stamped
    by extract_full()) rather than re-parsing filenames, so it works uniformly for
    the canonical file too. record_quality() picks the winner; ties keep the first
    seen (new_recs, if present, wins ties since it's most likely to be wanted).

    Returns (winner_records, winner_quality) with a "_consensus" block — listing the
    chosen model and every candidate considered — stamped onto each winning record.
    Returns (None, None) if there is nothing to reconcile (no candidates at all).
    """
    candidates: list[tuple[str, list[dict]]] = []
    seen_models: set[str] = set()

    def _add(tag: str | None, recs: list[dict]) -> None:
        if not recs:
            return
        tag = tag or "unknown"
        if tag in seen_models:
            return
        seen_models.add(tag)
        candidates.append((tag, recs))

    if new_recs:
        _add(new_recs[0].get("_model"), new_recs)

    canon_path = pk_dir / f"{stem}_pk.yaml"
    canon_recs = _load_records(canon_path)
    if canon_recs:
        _add(canon_recs[0].get("_model"), canon_recs)

    for f in sorted(pk_dir.glob(f"{stem}_pk__*.yaml")):
        recs = _load_records(f)
        if recs:
            _add(recs[0].get("_model") or f.stem.split("__", 1)[-1], recs)

    if not candidates:
        return None, None

    scored = [(tag, recs, record_quality(recs)) for tag, recs in candidates]
    scored.sort(key=lambda c: c[2], reverse=True)
    winner_tag, winner_recs, winner_q = scored[0]

    consensus_meta = {
        "chosen_model": winner_tag,
        "candidates": [{"model": t, "quality": round(q, 2)} for t, _, q in scored],
    }
    annotated = [dict(r, _consensus=consensus_meta) for r in winner_recs]
    return annotated, winner_q


def agent_extract(drug: str, *, rounds: int = 1, min_gain: float = 0.5,
                  round_temperature: float = 0.5,
                  out_dir: str | None = None, **extract_kwargs) -> dict:
    """Iteratively extract PK parameters for one drug, reusing pk.extract_full.

    Each round runs extract_full WITHOUT writing (print_only), persists this round's
    own contribution as pk/{stem}_pk__{model}.yaml (so it stays visible to future
    runs with a DIFFERENT model/backend), then reconciles a consensus per source
    paper across EVERY model that has ever extracted that paper — this round's
    result, the existing canonical file, and any other pk/{stem}_pk__*.yaml on disk
    (see reconcile_consensus()). The canonical pk/{stem}_pk.yaml is overwritten only
    when the best candidate beats it by at least *min_gain*; otherwise it's left
    untouched. Stops early once a round improves nothing. Returns {stem: decision}.

    ROUNDS (default 1): round 1 is the deterministic best guess (temperature 0, seed 1).
    For rounds > 1 the SAME model would otherwise repeat itself (and extract_full would skip
    the paper whose {stem}_pk__{model}.yaml round 1 already wrote), so this function now, for
    every round > 1:
      * raises the sampling temperature to *round_temperature* (default 0.5) and sets
        seed = round number, so the model draws a genuinely DIFFERENT candidate (top_p drops
        to 0.9 when temperature > 0); and
      * forces re-extraction (force=True) so the round actually re-runs instead of reusing
        the cached per-paper output.
    Each round's fresh candidate is reconciled against the running best (the canonical
    {stem}_pk.yaml) and adopted only if it beats it by >= min_gain — so higher rounds is
    best-of-N sampling: more attempts, keep the best, never regress. (Anthropic runs adaptive
    thinking and ignores temperature; its round variance comes from the thinking itself.
    Not yet applied automatically: larger num_ctx / re-framed evidence, or a self-refine
    critic pass — see git history / TODO.)
    """
    # Lazy import: extract_full imports this module, so import at call time to avoid a cycle.
    from pharmacolib.pk.extract_full import extract_full

    pdir = papers_dir(drug)
    pk_dir = Path(out_dir) if out_dir else pdir.parent / "pk"
    decisions: dict[str, str] = {}
    last_report: list = []

    for rnd in range(1, rounds + 1):
        # Round 1: deterministic best guess (temperature 0, seed 1) using the caller's
        # settings. Rounds > 1: draw a DIFFERENT candidate — raise temperature, vary the
        # seed, and force re-extraction (bypass the per-paper skip) so the round actually
        # re-runs the model; the new candidate is then reconciled against the running best
        # and adopted only if it beats it by >= min_gain (see below).
        rk = dict(extract_kwargs)
        if rnd > 1:
            rk["temperature"] = round_temperature
            rk["seed"] = rnd
            rk["force"] = True
        print(f"\n=== agent round {rnd}/{rounds}: {drug} "
              f"(temperature={rk.get('temperature', 0.0)}, seed={rk.get('seed', 1)}"
              f"{', force-regen' if rnd > 1 else ''}) ===")
        records, report = extract_full(drug, out_dir=str(pk_dir), print_only=True, **rk)
        last_report = report
        if not records:
            print("[agent] round produced no records")
            if rnd == 1 and not any(pk_dir.glob("*_pk.yaml")):
                break
            continue

        improved = 0
        for stem, recs in sorted(_group_by_source(records).items()):
            tag = recs[0].get("_model")
            if tag:
                _write_records(pk_dir / f"{stem}_pk__{tag}.yaml", recs)

            canon_path = pk_dir / f"{stem}_pk.yaml"
            old_recs = _load_records(canon_path)
            old_q = record_quality(old_recs) if old_recs else 0.0

            winner_recs, winner_q = reconcile_consensus(pk_dir, stem, new_recs=recs)
            chosen = (winner_recs[0]["_consensus"]["chosen_model"]
                     if winner_recs else "?")

            if not old_recs:
                _write_records(canon_path, winner_recs)
                decisions[stem] = f"new {winner_q:.1f} (model={chosen})"
                improved += 1
            elif winner_q >= old_q + min_gain:
                _write_records(canon_path, winner_recs)
                decisions[stem] = f"improved {old_q:.1f}->{winner_q:.1f} (model={chosen})"
                improved += 1
            else:
                decisions[stem] = f"kept {old_q:.1f} (best candidate {winner_q:.1f}, model={chosen})"

        for stem, d in sorted(decisions.items()):
            print(f"  {stem:<28} {d}")
        if improved == 0:
            print("[agent] no improvement this round — stopping")
            break

    if last_report:
        _write_records(pk_dir / "_pk_report.yaml", last_report)
    return decisions


# ── CLI ───────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug", help="drug generic name (resolved to knowledgebase/drugs/drug_<slug>)")
    ap.add_argument("--rounds", type=int, default=1,
                    help="max extraction rounds; keep the best per source (default 1 — extra "
                         "rounds only help if the per-round LLM call is varied; see agent_extract docstring)")
    ap.add_argument("--min-gain", type=float, default=0.5,
                    help="min quality gain (0-10 scale) to overwrite an existing file (default 0.5)")
    # forwarded to extract_full():
    ap.add_argument("--backend", choices=["ollama", "local", "openai", "einfracz", "anthropic", "claudecli"], default=DEFAULT_BACKEND)
    ap.add_argument("--model", help="model id (backend-specific default if omitted)")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--pdf-backend", choices=["auto", "grobid", "pdfplumber"], default="auto")
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL)
    ap.add_argument("--vision-backend", choices=["ollama", "local", "claude", "openai", "einfracz"], default=None,
                    help="enable figure/chart digitisation with this vision backend")
    ap.add_argument("--vision-model", default=None,
                    help="vision model (default: --model — most models are multimodal)")
    ap.add_argument("--vision-url", default=None,
                    help="vision host (default: --ollama-url)")
    ap.add_argument("--no-judge", action="store_true", help="skip the LLM-as-judge scoring step")
    ap.add_argument("--max-papers", type=int, default=None)
    ap.add_argument("--out-dir", help="output dir for pk/{author}_{year}_pk.yaml (default: drug pk/)")
    args = ap.parse_args()

    try:
        decisions = agent_extract(
            args.drug, rounds=args.rounds, min_gain=args.min_gain, out_dir=args.out_dir,
            backend=args.backend, model=args.model, ollama_url=args.ollama_url,
            pdf_backend=args.pdf_backend, grobid_url=args.grobid_url,
            vision_backend=args.vision_backend, vision_model=args.vision_model,
            vision_url=args.vision_url, judge=not args.no_judge, max_papers=args.max_papers,
        )
    except FileNotFoundError as e:
        ap.error(str(e))

    if not decisions:
        print("No PK parameters were produced.")
        sys.exit(1)
    print(f"\nDone: {len(decisions)} source file(s) considered.")


if __name__ == "__main__":
    main()
