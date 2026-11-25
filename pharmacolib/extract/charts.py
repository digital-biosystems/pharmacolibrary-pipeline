#!/usr/bin/env python3
"""
Chart digitization script — extracts X/Y data points from chart images using a
vision-capable LLM, then saves results as {image}_chart_data.json.

Supported backends (set via --backend or CHART_BACKEND env var):
  claude  — Anthropic Claude API  (requires ANTHROPIC_API_KEY)
  openai  — OpenAI API            (requires OPENAI_API_KEY)
  ollama  — local Ollama server   (requires llava or similar vision model)

Usage:
  # All extracted figures for a drug
  python extract_chart_data.py --drug tolvaptan --backend claude

  # Single image
  python extract_chart_data.py --image path/to/figure.png --backend openai

  # Specific Ollama host / model
  python extract_chart_data.py --drug tolvaptan --backend ollama \\
      --ollama-url http://example.invalid --ollama-model llava:34b

Output JSON schema per image:
  {
    "source_image": "Van_2013_figure_1.png",
    "is_chart": true,
    "chart_type": "line | scatter | bar | ...",
    "title": "...",
    "x_axis": { "title": "...", "unit": "..." },
    "y_axis": { "title": "...", "unit": "..." },
    "series": [
      {
        "name": "...",
        "points": [ {"x": 0.0, "y": 0.0}, ... ]
      }
    ],
    "notes": "..."
  }
  If the image is not a chart: { "source_image": "...", "is_chart": false }
"""

from pharmacolib.llm_defaults import deployment_setting, local_ollama_host, ollama_host

import argparse
import base64
import glob
import io
import json
import os
import re
import sys
import requests

from pharmacolib.pk.agent import ollama_auth_headers as _ollama_auth_headers
import yaml
from PIL import Image


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

ANTHROPIC_API_URL = "https://api.anthropic.com/v1/messages"
ANTHROPIC_MODEL   = "claude-opus-4-8"

OPENAI_API_URL = "https://api.openai.com/v1/chat/completions"


def _ssl_verify() -> bool:
    """TLS verify flag for external API calls. Set PK_AGENT_INSECURE_SSL=1 to disable
    verification behind a TLS-intercepting (MITM) proxy whose CA is not in the bundle —
    same switch pk.agent / extract.tables honor. Returns True (verify) unless the env var is set."""
    insecure = os.environ.get("PK_AGENT_INSECURE_SSL", "").strip().lower() in (
        "1", "true", "yes", "on")
    if insecure:
        try:
            import urllib3
            urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)
        except Exception:
            pass
    return not insecure
OPENAI_MODEL   = "gpt-4o"

OLLAMA_VISION_URL    = ollama_host()
OLLAMA_TEXT_URL      = ollama_host()
# Chart digitization sends figure images to the model, so it must be vision-capable.
# qwen3.6:27b is vision-capable and produces the best chart-extraction results here,
# so it is the default (and is matched by _VISION_MODEL_PATTERNS for host routing).
OLLAMA_DEFAULT_MODEL = "qwen3.6:27b-q8_0"

# Substrings that identify vision-capable models; anything else is treated as text-only.
# qwen3.6 is multimodal (vision-capable) and is our default chart-extraction model.
_VISION_MODEL_PATTERNS = ("vision", "-vl", "llava", "moondream", "minicpm-v", "bakllava", "qwen3.6")

# Thinking models emit an internal chain-of-thought (stored in the "thinking" field) before
# producing any visible output.  With a low num_predict the model exhausts its budget mid-thought
# and the "response" field stays empty.  These models need a much higher token budget.
# Observed: qwen3-vl:32b uses ~1600 thinking tokens + ~400 response tokens per chart image.
_THINKING_MODEL_PATTERNS = ("qwen3", "qwq", "deepseek-r1", "r1-")
NUM_PREDICT_DEFAULT  = 1024   # sufficient for non-thinking vision models (granite, llava, …)
# Budget for thinking models (qwen3, qwq, …).
# Observed with qwen3.6:27b + short prompt: ~4 000 thinking tokens + ~500 YAML tokens.
# 6 144 covers all observed cases; at ~32 t/s worst-case is 192 s per image.
NUM_PREDICT_THINKING = 6144
# Per-chunk stream read timeout (seconds).  Non-thinking models emit tokens continuously
# (300 s is never reached).  Thinking models may batch the entire reasoning block before
# the first response token — worst case 12 288 tokens / 32 t/s ≈ 384 s.
_STREAM_TIMEOUT_DEFAULT  = 300
_STREAM_TIMEOUT_THINKING = 600

# Downscale images larger than this on their longest side before encoding.
# Reduces base64 payload and vision-token count; 1024 retains all chart detail.
IMAGE_MAX_PX = 1024


def _is_thinking_model(model: str) -> bool:
    m = model.lower()
    return any(p in m for p in _THINKING_MODEL_PATTERNS)


def _resolve_ollama_url(explicit_url: str | None, model: str) -> str:
    """Return the explicit URL if given, otherwise route by model type."""
    if explicit_url is not None:
        return explicit_url
    if any(p in model.lower() for p in _VISION_MODEL_PATTERNS):
        return OLLAMA_VISION_URL
    return OLLAMA_TEXT_URL

from pharmacolib import issues, paths
KB_ROOT = str(paths.DRUGS_ATC)

CHART_PROMPT = """You are a chart digitizer. Output ONLY a YAML block — no prose.

If the image contains no chart with numeric axes:
  is_chart: false

Otherwise output:
  is_chart: true
  chart_type: <line|scatter|bar|PK concentration-time|dose-response|…>
  title: <string or null>
  x_axis: {title: <string>, unit: <string or null>}
  y_axis: {title: <string>, unit: <string or null>}
  number_data_points: <integer>
  notes: <string or null>
  series:            # include only when number_data_points < 100
    - name: <string>
      points:
        - {x: <number>, y: <number>}          # explicitly marked symbols only
        - {x: <number>, y: <number>, y_err: <number>}   # add y_err when error bars present
"""


# ---------------------------------------------------------------------------
# Image helpers
# ---------------------------------------------------------------------------

def image_to_base64(path: str) -> tuple[str, str]:
    """Return (base64_data, media_type).

    Images larger than IMAGE_MAX_PX on their longest side are downscaled with
    LANCZOS before encoding.  This reduces the base64 payload and the number of
    vision tokens the model has to process, which is the main latency driver for
    large figures.
    """
    ext = os.path.splitext(path)[1].lower()
    media_type = {
        ".png": "image/png",
        ".jpg": "image/jpeg",
        ".jpeg": "image/jpeg",
        ".gif": "image/gif",
        ".webp": "image/webp",
    }.get(ext, "image/png")

    img = Image.open(path)
    w, h = img.size
    if max(w, h) > IMAGE_MAX_PX:
        scale = IMAGE_MAX_PX / max(w, h)
        img = img.resize((int(w * scale), int(h * scale)), Image.LANCZOS)
        buf = io.BytesIO()
        fmt = "PNG" if media_type == "image/png" else "JPEG"
        img.save(buf, format=fmt)
        return base64.standard_b64encode(buf.getvalue()).decode(), media_type

    with open(path, "rb") as f:
        return base64.standard_b64encode(f.read()).decode(), media_type


# ---------------------------------------------------------------------------
# Backend: Claude (Anthropic)
# ---------------------------------------------------------------------------

def _record_vision_tokens(model: str, prompt: int | None, completion: int | None) -> None:
    """Fold a vision call's token spend into pk.agent's accountant under stage='vision'.

    These chart extractors POST to the provider directly (bypassing pk.agent's backends), so
    without this their tokens go uncounted — significant for the OpenAI/Claude paths, where a
    detail:high page image is ~1-2k+ input tokens per page."""
    try:
        from pharmacolib.pk.agent import record_tokens, token_context
        with token_context(stage="vision"):
            record_tokens(model, prompt, completion)
    except Exception:
        pass


def _api_model(model: str | None, default: str) -> str:
    """Pick the model for a cloud vision call: the caller-supplied *model* unless it is empty or
    an Ollama-style tag (contains ':', e.g. 'qwen3.6:27b-q8_0'), in which case fall back to
    *default*. Lets --vision-model gpt-5.6-luna reach OpenAI/Claude while a leftover ollama
    default doesn't get sent to a cloud API."""
    return model if (model and ":" not in model) else default


def call_claude(image_path: str, model: str | None = None) -> str:
    api_key = deployment_setting("ANTHROPIC_API_KEY", "anthropic_api_key")
    if not api_key:
        raise RuntimeError("ANTHROPIC_API_KEY environment variable is not set")
    mdl = _api_model(model, ANTHROPIC_MODEL)

    b64, media_type = image_to_base64(image_path)
    payload = {
        "model": mdl,
        "max_tokens": 4096,
        "messages": [
            {
                "role": "user",
                "content": [
                    {
                        "type": "image",
                        "source": {
                            "type": "base64",
                            "media_type": media_type,
                            "data": b64,
                        },
                    },
                    {"type": "text", "text": CHART_PROMPT},
                ],
            }
        ],
    }
    resp = requests.post(
        ANTHROPIC_API_URL,
        headers={
            "x-api-key": api_key,
            "anthropic-version": "2023-06-01",
            "content-type": "application/json",
        },
        json=payload,
        timeout=120,
        verify=_ssl_verify(),
    )
    resp.raise_for_status()
    j = resp.json()
    u = j.get("usage") or {}
    _record_vision_tokens(mdl, u.get("input_tokens"), u.get("output_tokens"))
    return j["content"][0]["text"]


# ---------------------------------------------------------------------------
# Backend: OpenAI
# ---------------------------------------------------------------------------

def call_openai(image_path: str, model: str | None = None) -> str:
    api_key = deployment_setting("OPENAI_API_KEY", "openai_api_key")
    if not api_key:
        raise RuntimeError("OPENAI_API_KEY environment variable is not set")
    mdl = _api_model(model, OPENAI_MODEL)

    b64, media_type = image_to_base64(image_path)
    data_url = f"data:{media_type};base64,{b64}"
    payload = {
        "model": mdl,
        "max_tokens": 4096,
        "messages": [
            {
                "role": "user",
                "content": [
                    {"type": "text", "text": CHART_PROMPT},
                    {"type": "image_url", "image_url": {"url": data_url, "detail": "high"}},
                ],
            }
        ],
    }
    resp = requests.post(
        OPENAI_API_URL,
        headers={
            "Authorization": f"Bearer {api_key}",
            "Content-Type": "application/json",
        },
        json=payload,
        timeout=120,
        verify=_ssl_verify(),
    )
    resp.raise_for_status()
    j = resp.json()
    u = j.get("usage") or {}
    _record_vision_tokens(mdl, u.get("prompt_tokens"), u.get("completion_tokens"))
    return j["choices"][0]["message"]["content"]


# ---------------------------------------------------------------------------
# Backend: Ollama (llava / llama3.2-vision / etc.)
# ---------------------------------------------------------------------------

def _ollama_warmup(url: str, model: str) -> None:
    """Load the model into VRAM before the batch so the first image doesn't pay cold-start cost."""
    try:
        resp = requests.post(
            f"{url.rstrip('/')}/api/generate", headers=_ollama_auth_headers(url),
            json={"model": model, "prompt": "", "keep_alive": "1h"},
            timeout=(30, 60),
        )
        if resp.ok:
            print(f"[ollama] Model '{model}' loaded and kept alive for 1 h.")
        else:
            print(f"[ollama] Warm-up returned {resp.status_code} — continuing anyway.")
    except Exception as e:
        print(f"[ollama] Warm-up failed ({e}) — continuing anyway.")


def _call_ollama_text(prompt: str, url: str, model: str) -> str:
    """Text-only Ollama call (no image). Used for format-correction retries."""
    thinking = _is_thinking_model(model)
    num_predict = NUM_PREDICT_THINKING if thinking else NUM_PREDICT_DEFAULT
    payload = {
        "model": model,
        "prompt": prompt,
        "stream": True,
        "keep_alive": "1h",
        "think": False,
        "options": {"num_predict": num_predict},
    }
    endpoint = f"{url.rstrip('/')}/api/generate"
    resp = requests.post(endpoint, headers=_ollama_auth_headers(url), json=payload, stream=True, timeout=(30, 240))
    if not resp.ok:
        raise RuntimeError(f"Ollama HTTP {resp.status_code}: {resp.text[:400]}")
    parts = []
    for line in resp.iter_lines():
        if not line:
            continue
        chunk = json.loads(line)
        if "error" in chunk:
            raise RuntimeError(f"Ollama model error: {chunk['error']}")
        parts.append(chunk.get("response", ""))
        if chunk.get("done"):
            _record_vision_tokens(model, chunk.get("prompt_eval_count"),
                                  chunk.get("eval_count"))
            break
    return "".join(parts)


_CORRECTION_PROMPT = """\
Your previous response was not valid YAML or JSON. It contained prose and/or a markdown table
instead of the structured output that was requested.

Here is what you returned:
---
{raw}
---

Please reformat the data you already identified into the following YAML schema and output
ONLY the YAML block — no prose, no explanation, no markdown commentary:

is_chart: true
chart_type: <string>
title: <string or null>
x_axis: {{title: <string>, unit: <string or null>}}
y_axis: {{title: <string>, unit: <string or null>}}
number_data_points: <integer>
notes: <string or null>
series:
  - name: <string>
    points:
      - {{x: <number>, y: <number>}}
      - {{x: <number>, y: <number>, y_err: <number>}}
"""


def call_ollama(image_path: str, url: str, model: str, retries: int = 2,
                allow_fallback: bool = True) -> str:
    b64, _ = image_to_base64(image_path)
    thinking = _is_thinking_model(model)
    num_predict = NUM_PREDICT_THINKING if thinking else NUM_PREDICT_DEFAULT
    if thinking:
        print(f"  [ollama] thinking model — think=true, num_predict={num_predict}")
    payload = {
        "model": model,
        "prompt": CHART_PROMPT,
        "images": [b64],
        "stream": True,  # per-chunk read timeout; resets each token so slow generation won't time out
        "keep_alive": "1h",  # prevent eviction between images in a batch run
        # Pass think=True for reasoning models so Ollama enables the chain-of-thought phase.
        # num_predict must cover both thinking tokens AND the YAML response tokens.
        "think": thinking,
        "options": {"num_predict": num_predict},
    }
    endpoint = f"{url.rstrip('/')}/api/generate"
    stream_timeout = _STREAM_TIMEOUT_THINKING if thinking else _STREAM_TIMEOUT_DEFAULT
    last_err = None
    for attempt in range(1, retries + 2):
        try:
            resp = requests.post(
                endpoint, json=payload, stream=True,
                timeout=(30, stream_timeout),
            )
            if not resp.ok:
                raise RuntimeError(f"Ollama HTTP {resp.status_code}: {resp.text[:400]}")
            parts = []
            thinking_chars = 0
            done_reason = None
            for line in resp.iter_lines():
                if not line:
                    continue
                chunk = json.loads(line)
                if "error" in chunk:
                    raise RuntimeError(f"Ollama model error: {chunk['error']}")
                parts.append(chunk.get("response", ""))
                thinking_chars += len(chunk.get("thinking", ""))
                if chunk.get("done"):
                    done_reason = chunk.get("done_reason")
                    _record_vision_tokens(model, chunk.get("prompt_eval_count"),
                                          chunk.get("eval_count"))
                    break
            text = "".join(parts)
            if not text.strip():
                # Qwen3 / qwq sometimes over-think a complex image and produce NO response
                # tokens — either emitting EOS after reasoning (done_reason='stop') or
                # exhausting the whole num_predict budget mid-thought (done_reason='length').
                # In both cases retry with think=False so all tokens go to the answer, and
                # give it the full thinking-sized budget so the response has ample room.
                if thinking and done_reason in ("stop", "length") and attempt <= retries:
                    approx = thinking_chars // 3
                    why = ("budget exhausted mid-thinking" if done_reason == "length"
                           else "stopped after reasoning without output")
                    print(f"  [ollama] no response (~{approx} think tokens, {why}) "
                          f"— retrying with think=False, num_predict={NUM_PREDICT_THINKING}")
                    payload = {**payload, "think": False,
                               "options": {"num_predict": NUM_PREDICT_THINKING}}
                    stream_timeout = _STREAM_TIMEOUT_THINKING
                    continue

                hint = ""
                if thinking_chars:
                    approx_think_tokens = thinking_chars // 3
                    cause = ("budget exhausted" if done_reason == "length"
                             else "model stopped after reasoning without writing output")
                    hint = (
                        f" Model produced ~{approx_think_tokens} thinking tokens "
                        f"({thinking_chars} chars) but no response tokens "
                        f"({cause}, done_reason={done_reason!r})."
                    )
                raise RuntimeError(
                    f"Ollama returned empty response for model '{model}'.{hint}"
                )
            return text
        except (requests.exceptions.ConnectionError,
                requests.exceptions.ReadTimeout,
                requests.exceptions.ChunkedEncodingError) as e:   # incl. mid-stream reset
            last_err = e
            if attempt <= retries:
                print(f"  [ollama] attempt {attempt} failed ({type(e).__name__}), retrying ...")

    # Host unreachable after all retries.
    from pharmacolib.pk.agent import (FALLBACK_OLLAMA_MODEL,
                                               no_fallback, wait_for_ollama_host)
    fallback_url = local_ollama_host()
    is_remote = url.rstrip("/") != fallback_url.rstrip("/")
    if no_fallback() and is_remote and allow_fallback:
        # Never swap the vision model: wait for the primary host and retry the SAME image.
        # The retry passes allow_fallback=False so it cannot re-enter this branch — a host
        # that flaps repeatedly loops here instead of recursing one frame deeper each time.
        while wait_for_ollama_host(url, last_err, what="image"):
            try:
                return call_ollama(image_path, url, model, retries=retries,
                                   allow_fallback=False)
            except RuntimeError as e:
                last_err = e
        raise RuntimeError(f"Ollama host {url} down and --no-fallback set: {last_err}")
    # Default: fall back to the local Ollama (worse model but up) for THIS image; the primary
    # host is retried on the next image (no state change).
    if allow_fallback and is_remote:
        print(f"  [ollama] host {url} failed ({last_err}) — falling back to local "
              f"{fallback_url} / {FALLBACK_OLLAMA_MODEL} for this image "
              f"(primary retried next image). Use --no-fallback to wait for the primary "
              f"instead of switching model.", flush=True)
        return call_ollama(image_path, fallback_url, FALLBACK_OLLAMA_MODEL,
                           retries=retries, allow_fallback=False)
    raise RuntimeError(f"Ollama failed after {retries + 1} attempts: {last_err}")


# ---------------------------------------------------------------------------
# JSON extraction
# ---------------------------------------------------------------------------

def _to_num(v):
    """Coerce a coordinate to float, or None if it isn't numeric. The LLM sometimes
    returns coordinates as strings ('0.5', '12'), blanks, or labels ('N/A', 'ND')."""
    if isinstance(v, bool):
        return None
    if isinstance(v, (int, float)):
        return float(v)
    if isinstance(v, str):
        try:
            return float(v.strip())
        except (ValueError, AttributeError):
            return None
    return None


def _normalize_points(pts: list) -> list[dict]:
    """Convert any point format to list of {"x": float, "y": float} dicts with numeric
    coordinates. Non-numeric coordinates (strings that aren't numbers, labels, blanks)
    cause the point to be dropped, so downstream arithmetic never sees a str.

    Handles:
      - {"x": 1, "y": 2}             — already correct
      - [1, 2]                        — array format from LLM
      - {"x": "1", "y": "2"}          — stringified numbers (coerced)
      - {"x": 1, "y": 2, "y_err": e} — passthrough with extra keys
    """
    out = []
    for p in pts:
        if isinstance(p, (list, tuple)) and len(p) >= 2:
            x, y = _to_num(p[0]), _to_num(p[1])
            yerr = _to_num(p[2]) if len(p) >= 3 else None
        elif isinstance(p, dict) and "x" in p and "y" in p:
            x, y = _to_num(p.get("x")), _to_num(p.get("y"))
            yerr = _to_num(p.get("y_err"))
        else:
            continue  # malformed point
        if x is None or y is None:
            continue  # non-numeric coordinate — drop
        d: dict = {"x": x, "y": y}
        if yerr is not None:
            d["y_err"] = yerr
        out.append(d)
    return out


def _deduplicate_series(series: list[dict], max_points: int = 30) -> list[dict]:
    """
    Post-process LLM-extracted series to remove crowded / overlapping points.

    For each series:
    - Normalize point format to {"x": ..., "y": ...} dicts.
    - Drop points that are within 2% of the axis range of the previous kept point
      (guards against the LLM interpolating along smooth connecting lines).
    - Enforce a hard cap of max_points by evenly subsampling if needed.
    """
    if not isinstance(series, list):
        return []
    cleaned = []
    for s in series:
        if not isinstance(s, dict):
            continue
        pts = _normalize_points(s.get("points") or [])
        if not pts:
            cleaned.append({**s, "points": pts})
            continue

        # Compute axis ranges for proximity check
        xs = [p["x"] for p in pts if isinstance(p.get("x"), (int, float))]
        ys = [p["y"] for p in pts if isinstance(p.get("y"), (int, float))]
        x_range = (max(xs) - min(xs)) or 1.0
        y_range = (max(ys) - min(ys)) or 1.0
        threshold = 0.02  # 2% of axis range

        # Remove points that are too close to the previously kept point
        kept = [pts[0]]
        for p in pts[1:]:
            prev = kept[-1]
            dx = abs(p.get("x", 0) - prev.get("x", 0)) / x_range
            dy = abs(p.get("y", 0) - prev.get("y", 0)) / y_range
            if dx >= threshold or dy >= threshold:
                kept.append(p)

        # Subsample if still over cap
        if len(kept) > max_points:
            step = len(kept) / max_points
            kept = [kept[round(i * step)] for i in range(max_points)]

        cleaned.append({**s, "points": kept})
    return cleaned


def _loads_repaired(s: str):
    """json.loads after fixing the LLM's most common near-JSON quirks: trailing commas,
    // comments, Python literals (None/True/False), and single-quoted keys/strings (only
    when the block has no double quotes, so we don't mangle apostrophes)."""
    s = re.sub(r"//[^\n]*", "", s)                       # line comments
    s = re.sub(r",\s*([}\]])", r"\1", s)                 # trailing commas
    s = re.sub(r"\bNone\b", "null", s)
    s = re.sub(r"\bTrue\b", "true", s)
    s = re.sub(r"\bFalse\b", "false", s)
    if '"' not in s:                                     # pure single-quoted → double
        s = s.replace("'", '"')
    return json.loads(s)


def parse_llm_response(text: str) -> dict:
    """
    Parse a dict out of an LLM response — tolerant of near-JSON output.

    Tries in order (returns the first that yields a dict):
      1. Content inside ```yaml / ```json / ``` fences, then the raw text
      2. YAML (JSON ⊂ YAML), plain JSON, then repaired JSON (_loads_repaired)
      3. The largest {...} block from the text, with the same three loaders
    """
    text = (text or "").strip()

    fenced = re.search(r"```(?:ya?ml|json)?\s*(.*?)\s*```", text, re.DOTALL | re.IGNORECASE)
    loaders = (yaml.safe_load, json.loads, _loads_repaired)

    # 1+2. fenced block (if any) then the whole text, each through all loaders
    for candidate in ([fenced.group(1).strip()] if fenced else []) + [text]:
        for load in loaders:
            try:
                result = load(candidate)
            except Exception:
                continue
            if isinstance(result, dict):
                return result

    # 3. largest {...} block (handles prose wrapped around the object)
    brace = re.search(r"\{.*\}", text, re.DOTALL)
    if brace:
        for load in loaders:
            try:
                result = load(brace.group(0))
            except Exception:
                continue
            if isinstance(result, dict):
                return result

    raise ValueError(f"No parseable YAML/JSON found in response ({len(text)}b)")


# ---------------------------------------------------------------------------
# Core processing
# ---------------------------------------------------------------------------

def process_image(
    image_path: str,
    out_dir: str,
    backend: str,
    ollama_url: str,
    model: str,
    overwrite: bool,
) -> dict | None:
    """*model* is the vision model for the active backend (ollama tag, or an OpenAI/Claude model
    name from --vision-model). Cloud backends fall back to their default if it looks like an
    Ollama tag (see _api_model)."""
    ollama_model = model      # local alias for the ollama-only call sites below
    stem = os.path.splitext(os.path.basename(image_path))[0]
    out_path = os.path.join(out_dir, f"{stem}_chart_data.json")

    if not overwrite and os.path.exists(out_path):
        print(f"[skip] {out_path} already exists (use --overwrite to redo)")
        return None

    print(f"[{backend}] Analyzing {os.path.basename(image_path)} ...")
    if backend == "claude":
        raw = call_claude(image_path, model)
    elif backend == "openai":
        raw = call_openai(image_path, model)
    elif backend == "ollama":
        raw = call_ollama(image_path, ollama_url, ollama_model)
    else:
        raise ValueError(f"Unknown backend: {backend}")

    try:
        result = parse_llm_response(raw)
    except (ValueError, json.JSONDecodeError, yaml.YAMLError) as e:
        raw_path = out_path + ".raw.txt"
        print(f"  WARNING: could not parse response: {e}")
        with open(raw_path, "w") as f:
            f.write(raw)
        # Attempt format-correction: ask the model to reformat its own prose/table output.
        if backend == "ollama":
            print(f"  [ollama] Retrying with format-correction prompt ...")
            try:
                correction = _call_ollama_text(
                    _CORRECTION_PROMPT.format(raw=raw[:4000]),
                    ollama_url, ollama_model,
                )
                result = parse_llm_response(correction)
                print(f"  Format-correction succeeded.")
            except Exception as ce:
                print(f"  Format-correction also failed: {ce}")
                print(f"  Raw response saved to {raw_path}")
                issues.note("vision_parse_failed")
                return None
        else:
            print(f"  Raw response saved to {raw_path}")
            issues.note("vision_parse_failed")
            return None

    # Post-processing is isolated: a malformed model response for ONE figure must not
    # abort the whole drug's chart pass (it just yields no chart_data for that figure).
    try:
        if not isinstance(result, dict):
            print(f"  WARNING: non-dict chart result for {stem}; skipping")
            return None
        # Infer is_chart if the model forgot the field but returned series data.
        if result.get("series") and not result.get("is_chart"):
            result["is_chart"] = True
        if result.get("is_chart") and result.get("series"):
            result["series"] = _deduplicate_series(result["series"])
    except Exception as e:
        print(f"  WARNING: chart post-processing failed for {stem} ({type(e).__name__}: "
              f"{e}); skipping figure")
        return None

    result["source_image"] = os.path.basename(image_path)
    result["llm_model"] = (ollama_model if backend == "ollama"
                           else _api_model(model, ANTHROPIC_MODEL if backend == "claude"
                                           else OPENAI_MODEL))
    os.makedirs(out_dir, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2)

    if result.get("is_chart"):
        # `series`/`points` may be explicitly null in the model's JSON (key present with
        # value None) — `.get(k, [])` returns None then, so guard with `or []`.
        series = result.get("series") or []
        n_series = len(series)
        n_pts = sum(len(s.get("points") or []) for s in series if isinstance(s, dict))
        print(f"  Chart detected: {result.get('chart_type','?')} | "
              f"{n_series} series | {n_pts} points → {out_path}")
    else:
        print(f"  Not a chart → {out_path}")
    return result


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Extract X/Y data from chart images using a vision LLM.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument(
        "--drug", metavar="DRUG_NAME",
        help="Process all PNG figures in knowledgebase/drugs/drug_DRUG/extracted/",
    )
    src.add_argument(
        "--image", metavar="PATH",
        help="Process a single image file.",
    )
    parser.add_argument(
        "--out-dir", metavar="DIR",
        help="Output directory (default: same dir as input image, or drug extracted/ dir).",
    )
    parser.add_argument(
        "--backend", default=os.environ.get("CHART_BACKEND", "claude"),
        choices=["claude", "openai", "ollama"],
        help="Vision LLM backend (default: claude, or CHART_BACKEND env var).",
    )
    parser.add_argument(
        "--ollama-url", default=None,
        help=(
            "Ollama base URL. If omitted, auto-routed by model type: "
            f"vision models → {OLLAMA_VISION_URL}, "
            f"text models → {OLLAMA_TEXT_URL}."
        ),
    )
    parser.add_argument(
        "--ollama-model", default=OLLAMA_DEFAULT_MODEL,
        help=f"Ollama vision model (default: {OLLAMA_DEFAULT_MODEL}).",
    )
    parser.add_argument(
        "--overwrite", action="store_true",
        help="Re-process images that already have a _chart_data.json.",
    )
    args = parser.parse_args()

    if args.drug:
        from pharmacolib import paths as kb_paths
        extracted_dir = str(kb_paths.find_drug_dir(args.drug) / "extracted")   # spans both roots
        if not os.path.isdir(extracted_dir):
            sys.exit(f"ERROR: Directory not found: {extracted_dir}")
        images = sorted(glob.glob(os.path.join(extracted_dir, "*.png")))
        if not images:
            sys.exit(f"ERROR: No PNG files in {extracted_dir}")
        out_dir = args.out_dir or extracted_dir
        print(f"Found {len(images)} image(s) in {extracted_dir}\n")
    else:
        if not os.path.isfile(args.image):
            sys.exit(f"ERROR: File not found: {args.image}")
        images = [args.image]
        out_dir = args.out_dir or os.path.dirname(os.path.abspath(args.image))

    ollama_url = _resolve_ollama_url(args.ollama_url, args.ollama_model)
    if args.backend == "ollama":
        print(f"[ollama] model={args.ollama_model}  url={ollama_url}")
        if len(images) > 1:
            _ollama_warmup(ollama_url, args.ollama_model)

    ok, failed = 0, []
    for img in images:
        try:
            result = process_image(
                img, out_dir, args.backend,
                ollama_url, args.ollama_model, args.overwrite,
            )
            if result is not None:
                ok += 1
        except Exception as e:
            print(f"  ERROR: {e}", file=sys.stderr)
            failed.append(img)

    print(f"\nDone. {ok} processed, {len(failed)} failed.")
    if failed:
        print("Failed:", *[os.path.basename(f) for f in failed], sep="\n  ")


if __name__ == "__main__":
    main()
