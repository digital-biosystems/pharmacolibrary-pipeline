"""Score the Query page's "ask in words" on the golden questions (chat design, phase 2).

    python -m pharmacolib.docs.query_eval                       # keywords only
    python -m pharmacolib.docs.query_eval --engine ollama --model qwen3:1.7b \
        --url http://example.invalid                                   # a stand-in model
    python -m pharmacolib.docs.query_eval --engine webllm --model qwen3.5-0.8b
                                                                         # the page itself, in Chromium

Scored by result, not by text: every question in test/query_golden.yaml carries hand-written
gold SQL; the answer's SQL is re-run without its LIMIT and compared on the question's key
columns (see the YAML's header for the modes). A report goes to data/eval/query_chat/.

Engines
  none    pk-ask.js's keyword reading alone (Node).
  ollama  the same answer() with an Ollama model filling the plan — the same messages and JSON
          schema the page sends to WebLLM. A stand-in where there is no GPU; model families
          match (Qwen3 / Qwen3.5), quantisation does not.
  webllm  the published page in headless Chromium, its own WebLLM engine and database. Needs
          WebGPU: on a machine without a GPU Chromium falls back to SwiftShader, which works but
          takes minutes per question — use it on a workstation (--headed shows the browser).
"""
from __future__ import annotations

import argparse
import json
import os
import re
from pharmacolib.llm_defaults import deployment_setting, ollama_host
import shutil
import signal
import sqlite3
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

import yaml

from pharmacolib import paths

ROOT = paths.REPO_ROOT
GOLDEN = ROOT / "test" / "query_golden.yaml"
RUNNER = ROOT / "test" / "query_eval.js"
OUT_DIR = ROOT / "data" / "eval" / "query_chat"
PASS = 0.9


def load_golden(path: Path = GOLDEN) -> list[dict]:
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def default_db() -> Path:
    """The database the site publishes (data/latest.json names it)."""
    d = paths.docs_dir() / "data"
    latest = json.loads((d / "latest.json").read_text())
    return d / latest["file"]


# ── scoring ──────────────────────────────────────────────────────────────────────────────

def _norm(v):
    if v is None:
        return ""
    if isinstance(v, float) and v.is_integer():
        v = int(v)
    return str(v).strip().lower()


def _rows(conn, sql: str) -> tuple[list[str], list[tuple]]:
    cur = conn.execute(sql)
    return [c[0] for c in cur.description or []], cur.fetchall()


def _strip_limit(sql: str) -> str:
    sql = re.sub(r"^\s*--.*$", "", sql, flags=re.M).strip().rstrip(";")
    return re.sub(r"\s+LIMIT\s+\d+\s*$", "", sql, flags=re.I)


_ALIASES = {"drug": {"generic_name", "drug_name", "name", "drug_slug", "slug"},
            "paper": {"stem", "paper_stem"}, "gene": {"gene_symbol", "gene_name"}}


def score(conn, g: dict, a: dict) -> dict:
    """{score, pass, note} for one answer against one golden question."""
    mode = g.get("mode", "set")
    if a.get("error"):
        return {"score": 0.0, "pass": False, "note": "error: " + a["error"].splitlines()[0][:120]}
    if mode == "intent":
        ok = a.get("intent") == g["intent"]
        return {"score": float(ok), "pass": ok, "note": f"intent {a.get('intent')}"}
    if not a.get("sql") or a.get("intent") in ("out_of_scope", "missing", "choose"):
        return {"score": 0.0, "pass": False, "note": f"no data query (intent {a.get('intent')})"}
    try:
        acols, arows = _rows(conn, _strip_limit(a["sql"]))
    except sqlite3.Error as e:
        return {"score": 0.0, "pass": False, "note": f"answer SQL failed: {e}"}
    gcols, grows = _rows(conn, g["gold"])
    if mode == "scalar":
        want = grows[0][0] if grows else None
        got = next((v for v in (arows[0] if arows else ()) if isinstance(v, (int, float))), None)
        ok = got is not None and want is not None and float(got) == float(want)
        return {"score": float(ok), "pass": ok, "note": f"got {got}, want {want}"}
    key = g["key"]
    # model-written SQL names columns its own way; the reader sees the same data either way
    for k, alts in _ALIASES.items():
        if k in key and k not in acols:
            hit = next((c for c in acols if c.split(".")[-1].lower() in alts), None)
            if hit:
                acols = [k if c == hit else c for c in acols]
    missing = [k for k in key if k not in acols]
    if missing:
        return {"score": 0.0, "pass": False, "note": f"answer lacks column(s) {missing}"}
    ai = [acols.index(k) for k in key]
    gi = [gcols.index(k) for k in key]
    tup = lambda row, ix: tuple(_norm(row[i]) for i in ix)
    if mode == "first":
        ok = bool(arows) and bool(grows) and tup(arows[0], ai) == tup(grows[0], gi)
        return {"score": float(ok), "pass": ok,
                "note": f"first {tup(arows[0], ai) if arows else None} vs {tup(grows[0], gi) if grows else None}"}
    A = {tup(r, ai) for r in arows}
    G = {tup(r, gi) for r in grows}
    if not A and not G:
        return {"score": 1.0, "pass": True, "note": "both empty"}
    j = len(A & G) / len(A | G)
    return {"score": round(j, 3), "pass": j >= PASS,
            "note": f"{len(A & G)} shared, {len(A - G)} extra, {len(G - A)} missed (gold {len(G)})"}


# ── engines ──────────────────────────────────────────────────────────────────────────────

def run_node(db: Path, questions: list[str], opts: dict) -> list[dict]:
    if not shutil.which("node"):
        raise SystemExit("node is required (the page's JavaScript runs under it)")
    out = subprocess.run(["node", str(RUNNER), str(db), json.dumps(opts)],
                         input=json.dumps(questions), capture_output=True, text=True, cwd=ROOT)
    if out.returncode:
        raise SystemExit(out.stderr[-2000:])
    return json.loads(out.stdout)


def run_webllm(docs: Path, questions: list[str], model: str, *, explain: bool, always: bool,
               headed: bool = False, port: int = 8791, timeout: int = 7200) -> list[dict]:
    """The published Query page in Chromium: its own sql.js database, pk-ask.js and the WebLLM
    engine pk-ask-llm.js builds — the reader's path, not a re-implementation of it."""
    import urllib.request

    import websocket

    chrome = (shutil.which("chromium-browser") or shutil.which("chromium")
              or shutil.which("google-chrome"))
    if not chrome:
        raise SystemExit("no Chromium found")
    prof = OUT_DIR / ".chromium-profile"          # keeps the downloaded weights between runs
    prof.mkdir(parents=True, exist_ok=True)
    srv = subprocess.Popen([sys.executable, "-m", "http.server", str(port), "-d", str(docs)],
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                           start_new_session=True)
    flags = ["--enable-unsafe-webgpu", f"--remote-debugging-port={port + 1}",
             f"--user-data-dir={prof}", "--no-sandbox", "about:blank"]
    # behind a TLS-intercepting proxy Chromium does not trust the system CA bundle that
    # REQUESTS_CA_BUNDLE points Python at; the model download (huggingface, jsdelivr) needs it
    if os.environ.get("REQUESTS_CA_BUNDLE") or os.environ.get("PK_EVAL_INSECURE_TLS"):
        flags.insert(0, "--ignore-certificate-errors")
    if not headed:
        flags.insert(0, "--headless=new")
    br = subprocess.Popen([chrome, *flags], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                          start_new_session=True)
    try:
        for _ in range(120):
            try:
                tabs = json.load(urllib.request.urlopen(f"http://127.0.0.1:{port + 1}/json"))
                break
            except OSError:
                time.sleep(0.5)
        page = next(t for t in tabs if t["type"] == "page")
        ws = websocket.create_connection(page["webSocketDebuggerUrl"], suppress_origin=True,
                                         timeout=timeout)
        n = [0]

        def cmd(method, **params):
            n[0] += 1
            ws.send(json.dumps({"id": n[0], "method": method, "params": params}))
            while True:
                m = json.loads(ws.recv())
                if m.get("id") == n[0]:
                    return m.get("result", m)

        def ev(js):
            r = cmd("Runtime.evaluate", expression=js, awaitPromise=True, returnByValue=True)
            if "exceptionDetails" in r:
                raise RuntimeError(json.dumps(r["exceptionDetails"])[:500])
            return r.get("result", {}).get("value")

        cmd("Network.enable")
        cmd("Network.setCacheDisabled", cacheDisabled=True)
        cmd("Page.navigate", url=f"http://127.0.0.1:{port}/#/query")
        for _ in range(240):
            if ev("!!(window.pkdb && window.pkdb.get && window.pkdb.get() && window.pkAskEval)"):
                break
            time.sleep(0.5)
        else:
            raise SystemExit("the Query page did not load its database")
        ev(f"window.pkAskEval.start({json.dumps(questions)}, {json.dumps(model)}, "
           f"{json.dumps({'explain': explain, 'always': always})})")
        seen = 0
        while True:
            st = ev("JSON.stringify(window.pkAskEval.state())")
            st = json.loads(st)
            for line in st["log"][seen:]:
                print(f"  [browser] {line}", flush=True)
            seen = len(st["log"])
            if st["done"]:
                return st["results"]
            time.sleep(3)
    finally:
        for p in (br, srv):
            try:
                os.killpg(p.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass


# ── report ───────────────────────────────────────────────────────────────────────────────

def evaluate(golden: list[dict], answers: list[dict], db: Path) -> dict:
    conn = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    rows = []
    for g, a in zip(golden, answers):
        s = score(conn, g, a)
        rows.append({"q": g["q"], "tags": g.get("tags", []), **s,
                     "intent": a.get("intent"), "by": a.get("by"), "ms": a.get("ms"),
                     "sql": a.get("sql"), "model_plan": a.get("model_plan"),
                     "model_error": a.get("model_error"), "summary": a.get("summary"),
                     "explanation": a.get("explanation"), "dropped": a.get("dropped"),
                     "passages": a.get("passages"),
                     "calls": a.get("calls")})
    by_tag: dict[str, list] = {}
    for r in rows:
        for t in r["tags"] or ["untagged"]:
            by_tag.setdefault(t, []).append(r)
    summary = {t: {"n": len(v), "pass": sum(r["pass"] for r in v),
                   "score": round(sum(r["score"] for r in v) / len(v), 3)}
               for t, v in sorted(by_tag.items())}
    summary["all"] = {"n": len(rows), "pass": sum(r["pass"] for r in rows),
                      "score": round(sum(r["score"] for r in rows) / max(1, len(rows)), 3)}
    return {"rows": rows, "summary": summary}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--engine", choices=["none", "ollama", "webllm"], default="none")
    ap.add_argument("--model", default="", help="ollama model, or a pk-ask-llm.js MODELS key")
    ap.add_argument("--url", default=deployment_setting("PK_ASK_OLLAMA_URL", "ask_ollama_url")
                    or ollama_host())
    ap.add_argument("--db", type=Path, help="query database (default: the published one)")
    ap.add_argument("--docs", type=Path, help="site directory for --engine webllm (default: docs_dir())")
    ap.add_argument("--golden", type=Path, default=GOLDEN)
    ap.add_argument("--tag", action="append", help="only questions with this tag (repeatable)")
    ap.add_argument("--explain", action="store_true", help="also ask for the checked explanation")
    ap.add_argument("--always", action="store_true",
                    help="ask the model on every question, not only where keywords leave words unread")
    ap.add_argument("--knowledge", type=Path,
                    help="passage database (export.knowledge_sqlite) the model reads; default: the "
                         "published one next to --db when --explain, if present")
    ap.add_argument("--headed", action="store_true")
    ap.add_argument("--out", type=Path, help="report path (default data/eval/query_chat/<engine>-<model>.json)")
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args(argv)

    golden = load_golden(a.golden)
    if a.tag:
        golden = [g for g in golden if set(g.get("tags", [])) & set(a.tag)]
    qs = [g["q"] for g in golden]
    db = a.db or default_db()
    t0 = time.time()
    if a.engine == "webllm":
        answers = run_webllm(a.docs or paths.docs_dir(), qs, a.model or "qwen3.5-0.8b",
                             explain=a.explain, always=a.always, headed=a.headed)
    else:
        opts = {"engine": a.engine, "url": a.url, "model": a.model,
                "explain": a.explain, "always": a.always}
        know = a.knowledge
        if know is None and a.explain:
            ptr = Path(db).parent / "knowledge-latest.json"
            if ptr.is_file():
                know = ptr.parent / json.loads(ptr.read_text(encoding="utf-8"))["file"]
        if know:
            opts["knowledge"] = str(know)
        answers = run_node(db, qs, opts)
    rep = evaluate(golden, answers, db)
    rep["meta"] = {"engine": a.engine, "model": a.model or None, "db": db.name,
                   "explain": a.explain, "always": a.always, "knowledge": opts.get("knowledge") if a.engine != "webllm" else None,
                   "seconds": round(time.time() - t0, 1),
                   "at": datetime.now().isoformat(timespec="seconds")}

    for r in rep["rows"]:
        if a.verbose or not r["pass"]:
            mark = "PASS" if r["pass"] else "FAIL"
            print(f"{mark} {r['score']:.2f}  [{','.join(r['tags'])}] {r['q']}\n"
                  f"          intent={r['intent']} by={r['by']}  {r['note']}"
                  + (f"\n          model error: {r['model_error']}" if r["model_error"] else ""))
            if a.verbose and r.get("explanation"):
                print(f"          explanation: {r['explanation']}")
    print()
    for t, s in rep["summary"].items():
        print(f"{t:12} {s['pass']:3}/{s['n']:<3} pass   mean score {s['score']:.3f}")
    out = a.out or OUT_DIR / (f"{a.engine}" + (f"-{re.sub(r'[^A-Za-z0-9.]+', '_', a.model)}" if a.model else "")
                              + (f"-{'+'.join(a.tag)}" if a.tag else "") + ".json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rep, indent=1, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(f"\nreport: {out.relative_to(ROOT) if out.is_relative_to(ROOT) else out}  ({rep['meta']['seconds']} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
