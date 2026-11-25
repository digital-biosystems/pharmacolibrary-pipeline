#!/usr/bin/env python3
"""
rag/embed.py — embed the chunks into a flat vector file.

WHY A .npy AND NOT A VECTOR DATABASE

Measured on this corpus: 235,808 chunks at 1024 dimensions is 0.90 GB in float32, and a
brute-force cosine scan over all of it takes 12 ms — against an LLM call measured in seconds.
An ANN index would buy latency nobody can perceive, and would cost a second metadata store
that has to be kept in sync with the chunk table. The repo already has a chromadb prototype
(rag/build.py, 1,576 documents) which does exactly that; this path keeps one source of truth
instead, so a retrieval hit joins straight to the KB export by (drug_slug, stem).

Row i of the matrix IS chunk id i. That identity is the whole contract: chunk.py is
deterministic so the ids are a function of the KB, and this file refuses to resume against a
chunk database that has changed underneath it — otherwise every vector would quietly describe
a different sentence than the one it is filed under.

Vectors are L2-normalised on write, so search is a plain dot product.

HOST DISCIPLINE. A benchmark running on a host will be evicted if this loads an embedding
model there: ollama unloads the resident model to make room, and the benchmark's timings and
model identity are both invalidated. Point --host at a host that is not running one. On a
connection error the run does NOT silently reroute; it polls the host and retries the same
batch, because a silently swapped embedding model is worse than a swapped generator — every
vector it writes is wrong in a way no output ever shows.

    python -m pharmacolib.rag.embed --limit 200            # timing run first
    python -m pharmacolib.rag.embed --host http://example.invalid
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

import argparse
import hashlib
import json
import sqlite3
import time
from pathlib import Path

import numpy as np

from pharmacolib import paths
from pharmacolib.rag import common

DEFAULT_DB = paths.REPO_ROOT / "data" / "rag" / "chunks.sqlite"
DEFAULT_VECTORS = paths.REPO_ROOT / "data" / "rag" / "vectors.f32.npy"
DEFAULT_MANIFEST = paths.REPO_ROOT / "data" / "rag" / "manifest.json"


def db_fingerprint(db_path: Path) -> str:
    """Identity of the chunk CONTENT — every (id, text) pair, hashed in id order.

    Deliberately not the file's size or mtime. What must not change is the mapping from row
    number to text; the database around it may gain an index or a full-text table without a
    single vector going stale. Keying on file size would throw away a finished index every
    time the schema grew, which is both wasteful and the kind of false alarm that teaches
    people to pass --no-resume reflexively.

    Hashing 26 MB takes about 50 ms, so the honest check is also the cheap one.
    """
    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    h = hashlib.sha256()
    for cid, text in conn.execute("SELECT id, text FROM chunk ORDER BY id"):
        h.update(f"{cid}:".encode())
        h.update(text.encode("utf-8", "replace"))
        h.update(b"\x00")
    conn.close()
    return h.hexdigest()[:16]


def _embed_with_wait(texts: list[str], *, model: str, url: str,
                     wait_seconds: int, wait_max: int) -> list[list[float]]:
    """One batch, retried against the same host. Never falls back to another model."""
    waited = 0
    while True:
        try:
            return common.embed_texts(texts, model=model, ollama_url=url)
        except Exception as e:                        # connection refused, timeout, 500
            if wait_max and waited >= wait_max:
                raise
            print(f"[embed] {url} did not answer ({type(e).__name__}: {e}); "
                  f"retrying in {wait_seconds}s — NOT rerouting, that would swap the model",
                  flush=True)
            time.sleep(wait_seconds)
            waited += wait_seconds


def build(*, db_path: Path, vec_path: Path, manifest_path: Path, model: str, url: str,
          batch: int = 32, limit: int | None = None, resume: bool = True,
          wait_seconds: int = 20, wait_max: int = 0) -> dict:
    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    total = conn.execute("SELECT count(*) FROM chunk").fetchone()[0]
    if not total:
        raise SystemExit(f"[embed] {db_path} holds no chunks — run rag.chunk first")
    target = min(limit, total) if limit else total
    fingerprint = db_fingerprint(db_path)

    # Dimension comes from the model, not from a constant: a host serving a different
    # embedding model under the same name would otherwise corrupt the file silently.
    probe = _embed_with_wait(["dimension probe"], model=model, url=url,
                             wait_seconds=wait_seconds, wait_max=wait_max)
    dim = len(probe[0])

    done = 0
    manifest = {}
    if resume and manifest_path.is_file() and vec_path.is_file():
        manifest = json.loads(manifest_path.read_text())
        if (manifest.get("fingerprint") == fingerprint and manifest.get("model") == model
                and manifest.get("dim") == dim and manifest.get("total") == total):
            done = int(manifest.get("done", 0))
            print(f"[embed] resuming at chunk {done:,} of {target:,}")
        else:
            print("[embed] chunk store or model changed since the last run — starting over")

    vec_path.parent.mkdir(parents=True, exist_ok=True)
    mode = "r+" if (done and vec_path.is_file()) else "w+"
    X = np.lib.format.open_memmap(vec_path, mode=mode, dtype=np.float32, shape=(total, dim))

    t0 = time.perf_counter()
    embedded = 0
    while done < target:
        rows = conn.execute(
            "SELECT id, text FROM chunk WHERE id >= ? ORDER BY id LIMIT ?",
            (done, min(batch, target - done))).fetchall()
        if not rows:
            break
        vecs = _embed_with_wait([r[1] for r in rows], model=model, url=url,
                                wait_seconds=wait_seconds, wait_max=wait_max)
        if len(vecs) != len(rows):
            raise SystemExit(f"[embed] host returned {len(vecs)} vectors for {len(rows)} texts")
        arr = np.asarray(vecs, dtype=np.float32)
        # Normalise on write so search is a dot product and never re-normalises 0.9 GB.
        norms = np.linalg.norm(arr, axis=1, keepdims=True)
        norms[norms == 0] = 1.0
        X[rows[0][0]:rows[0][0] + len(rows)] = arr / norms

        done = rows[-1][0] + 1
        embedded += len(rows)
        el = time.perf_counter() - t0
        rate = embedded / el if el else 0
        if embedded % (batch * 10) < batch or done >= target:
            eta = (target - done) / rate if rate else 0
            print(f"[embed] {done:,}/{target:,}  {rate:.1f} chunk/s  eta {eta / 60:.1f} min",
                  flush=True)
        manifest = {"model": model, "dim": dim, "total": total, "done": done,
                    "fingerprint": fingerprint, "host": url,
                    "chunks_db": str(db_path), "updated": time.strftime("%FT%T%z")}
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    X.flush()
    conn.close()
    el = time.perf_counter() - t0
    return {"total": total, "done": done, "embedded": embedded, "dim": dim,
            "seconds": el, "rate": embedded / el if el else 0,
            "bytes": vec_path.stat().st_size}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=str(DEFAULT_DB))
    ap.add_argument("--out", default=str(DEFAULT_VECTORS))
    ap.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    ap.add_argument("--model", default=common.DEFAULT_EMBED_MODEL)
    ap.add_argument("--host", default=ollama_host(),
                    help="ollama host; do NOT point at one running a benchmark")
    ap.add_argument("--batch", type=int, default=32)
    ap.add_argument("--limit", type=int, help="embed only the first N chunks (timing run)")
    ap.add_argument("--no-resume", action="store_true")
    ap.add_argument("--wait-seconds", type=int, default=20)
    ap.add_argument("--wait-max-seconds", type=int, default=0, help="0 = wait indefinitely")
    args = ap.parse_args()

    st = build(db_path=Path(args.db), vec_path=Path(args.out),
               manifest_path=Path(args.manifest), model=args.model, url=args.host,
               batch=args.batch, limit=args.limit, resume=not args.no_resume,
               wait_seconds=args.wait_seconds, wait_max=args.wait_max_seconds)
    print(f"[embed] {st['embedded']:,} embedded this run, {st['done']:,}/{st['total']:,} done, "
          f"dim={st['dim']}, {st['rate']:.1f} chunk/s")
    print(f"[embed] {st['bytes'] / 2**20:.0f} MiB -> {args.out}")
    if st["done"] < st["total"]:
        remaining = (st["total"] - st["done"]) / st["rate"] / 60 if st["rate"] else 0
        print(f"[embed] {st['total'] - st['done']:,} chunks left (~{remaining:.0f} min)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
