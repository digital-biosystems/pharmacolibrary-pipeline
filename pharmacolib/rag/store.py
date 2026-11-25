#!/usr/bin/env python3
"""
rag/store.py — retrieval over the chunk store.

THE PREFILTER IS FOR CORRECTNESS, NOT SPEED

Measured on this corpus: scanning all 13,267 ddd vectors takes 0.7 ms, and the full
235,808-chunk corpus takes 12 ms. Gathering a filtered subset first is SLOWER — `X[ids]`
copies the rows, and on a 22k-row subset of a 236k-row matrix that cost 17.8 ms against
12.2 ms for scanning everything. So the scan is always over the whole matrix and the filter
is applied to the SCORES:

    s = X @ q ; s[~allowed] = -inf

which also means a filter can never silently reorder anything — a filtered search returns
exactly the rows an unfiltered one would, minus the ones excluded.

HYBRID BY DEFAULT

Vectors generalise, which is precisely wrong for the tokens this domain runs on: the nearest
neighbours of CYP2C19*2 are other alleles, and a query for NONMEM should not return Monolix.
FTS5 covers that, the embedding covers paraphrase, and reciprocal-rank fusion merges them
without either needing a calibrated score. The fusion is over ranks, so a lexical hit at
rank 1 and a vector hit at rank 1 for the same chunk reinforce each other.

    python -m pharmacolib.rag.store "transit absorption model" --drug tolvaptan
    python -m pharmacolib.rag.store "final parameter estimates" --kind table -k 5
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
import os
import re
import sqlite3
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from pharmacolib import paths
from pharmacolib.rag import common



def _default(name: str) -> Path:
    """Where the index lives. A function, not a constant: the exported demo resolves the
    data directory lazily (it may fetch the dataset on first use), and a module-level
    `DATA_DIR / name` would trigger that on import."""
    return paths.REPO_ROOT / "data" / "rag" / name

RRF_K = 60          # the usual reciprocal-rank-fusion constant; damps the long tail


@dataclass
class Hit:
    id: int
    score: float
    kind: str
    drug_slug: str
    stem: str
    section: str | None
    text: str
    asset_path: str | None
    record_id: str | None
    locked: bool = False       # text withheld: not openly licensed and no PHARMA_DEMO_KEY

    @property
    def drug(self) -> str:
        return self.drug_slug.removeprefix("drug_").removeprefix("toxin_")

    @property
    def cite(self) -> str:
        where = f", {self.section}" if self.section else ""
        lock = ", locked" if self.locked else ""
        return f"{self.drug}/{self.stem}{where} [{self.kind}{lock}]"


# ── licensed text ──────────────────────────────────────────────────────────────────────
# A public copy of the corpus ships the verbatim text of papers without a redistributable
# licence as AES-256-GCM ciphertext (scripts/rag/export-demo.py); the vector and the
# citation stay, so the chunk still ranks and can still be named. With PHARMA_DEMO_KEY the
# text is decrypted on read; without it the hit is returned locked, with empty text.

ENC_PREFIX = "enc1:"
LOCKED_TEXT = "[text withheld: this paper is not openly licensed — set PHARMA_DEMO_KEY to read it]"


def _key() -> bytes | None:
    pw = os.environ.get("PHARMA_DEMO_KEY", "")
    return hashlib.sha256(pw.encode("utf-8")).digest() if pw else None


def unlock(text: str, key: bytes | None) -> tuple[str, bool]:
    """(clear text, locked). Clear text passes through; ciphertext is decrypted with the
    key, or returned as empty + locked when there is none (or it is wrong)."""
    if not text.startswith(ENC_PREFIX):
        return text, False
    if key is None:
        return "", True
    try:
        from cryptography.hazmat.primitives.ciphers.aead import AESGCM
        raw = base64.b64decode(text[len(ENC_PREFIX):])
        return AESGCM(key).decrypt(raw[:12], raw[12:], None).decode("utf-8"), False
    except Exception:
        return "", True


def _fts_query(text: str) -> str:
    """Turn free text into something FTS5 will accept.

    MATCH has its own syntax, so a user query like "CL/F in cirrhosis?" is a syntax error,
    not a search. Tokens are extracted and quoted individually; a lexical pass that cannot
    parse the query simply contributes nothing rather than taking the search down.
    """
    tokens = re.findall(r"[A-Za-z0-9][A-Za-z0-9*_.+-]*", text)
    tokens = [t for t in tokens if len(t) > 1][:24]
    return " OR ".join(f'"{t}"' for t in tokens)


class Store:
    def __init__(self, *, db: Path | None = None, vectors: Path | None = None,
                 manifest: Path | None = None, host: str | None = None,
                 check: bool = True):
        db = db or _default("chunks.sqlite")
        vectors = vectors or _default("vectors.f32.npy")
        manifest = manifest or _default("manifest.json")
        self.db_path = Path(db)
        self.conn = sqlite3.connect(f"file:{self.db_path}?mode=ro", uri=True)
        self.conn.row_factory = sqlite3.Row
        self.manifest = json.loads(Path(manifest).read_text())
        self.X = np.load(vectors, mmap_mode="r")
        self.model = self.manifest["model"]
        self.host = host or self.manifest.get("host") or common.DEFAULT_OLLAMA_URL
        self.n = self.conn.execute("SELECT count(*) FROM chunk").fetchone()[0]
        self.key = _key()
        self.n_locked = 0
        if "locked" in {r[1] for r in self.conn.execute("PRAGMA table_info(chunk)")}:
            self.n_locked = self.conn.execute("SELECT count(*) FROM chunk WHERE locked=1").fetchone()[0]
        if self.n_locked and self.key is None:
            print(f"[store] {self.n_locked:,} chunks are locked (not openly licensed); "
                  "set PHARMA_DEMO_KEY to read their text", flush=True)
        if check:
            self._check()

    def _check(self) -> None:
        """Vectors and chunks must describe the same rows, or every hit is mislabelled."""
        if self.X.shape[0] != self.n:
            raise SystemExit(f"[store] {self.X.shape[0]:,} vectors but {self.n:,} chunks — "
                             "rebuild the index (rag.chunk then rag.embed)")
        done = int(self.manifest.get("done", 0))
        if done < self.n:
            print(f"[store] WARNING: only {done:,}/{self.n:,} chunks embedded; "
                  "the rest are zero vectors and will never be retrieved")

    # ── query ──────────────────────────────────────────────────────────────────────────

    def embed_query(self, text: str, *, attempts: int = 3) -> np.ndarray:
        # Retried, because the failure here is not the query: when a chat model, a second
        # chat model and the embedder are all resident on one host, ollama starts refusing
        # requests with "input exceeds maximum context length" even for a six-word query. It
        # frees space within seconds. Losing a whole investigation to that is not acceptable,
        # and the alternative — embedding somewhere else — would silently change the vector
        # space the index was built in.
        text = text[:4000]
        for attempt in range(1, attempts + 1):
            try:
                v = np.asarray(
                    common.embed_texts([text], model=self.model, ollama_url=self.host)[0],
                    dtype=np.float32)
                norm = np.linalg.norm(v)
                return v / norm if norm else v
            except Exception:
                if attempt == attempts:
                    raise
                time.sleep(3 * attempt)
        raise RuntimeError("unreachable")

    def allowed_ids(self, *, drug=None, kind=None, stem=None) -> np.ndarray | None:
        """Row ids passing the metadata filter, or None when nothing is filtered."""
        where, args = [], []
        if drug:
            slug = drug if str(drug).startswith(("drug_", "toxin_")) else f"drug_{drug}"
            where.append("drug_slug = ?")
            args.append(slug)
        if kind:
            kinds = [kind] if isinstance(kind, str) else list(kind)
            where.append(f"kind IN ({','.join('?' * len(kinds))})")
            args += kinds
        if stem:
            where.append("stem = ?")
            args.append(stem)
        if not where:
            return None
        rows = self.conn.execute(
            f"SELECT id FROM chunk WHERE {' AND '.join(where)}", args).fetchall()
        return np.fromiter((r[0] for r in rows), dtype=np.int64, count=len(rows))

    def vector_ranks(self, qvec, allowed, k) -> list[int]:
        if allowed is None:
            s = np.asarray(self.X) @ qvec
            ids = None
        else:
            # A filtered search (the usual case: one drug) touches only that drug's rows.
            # Fancy-indexing the memmap reads a few hundred rows from disk instead of
            # faulting the whole matrix in and masking it afterwards — at 377k chunks that
            # is a few MB against 1.5 GB, and no cold-start pause on the first question.
            ids = np.sort(allowed)
            s = self.X[ids] @ qvec
        k = min(k, len(s))
        top = np.argpartition(-s, k - 1)[:k]
        top = top[np.argsort(-s[top])]
        return [int(i) for i in (top if ids is None else ids[top])]

    def lexical_ranks(self, query: str, allowed, k) -> list[int]:
        match = _fts_query(query)
        if not match:
            return []
        try:
            rows = self.conn.execute(
                "SELECT rowid FROM chunk_fts WHERE chunk_fts MATCH ? "
                "ORDER BY bm25(chunk_fts) LIMIT ?", (match, k * 4)).fetchall()
        except sqlite3.OperationalError:
            return []                      # unparseable query: the vector pass still stands
        ids = [r[0] for r in rows]
        if allowed is not None:
            keep = set(int(x) for x in allowed)
            ids = [i for i in ids if i in keep]
        return ids[:k]

    def fetch(self, ids: list[int]) -> dict[int, sqlite3.Row]:
        if not ids:
            return {}
        q = f"SELECT * FROM chunk WHERE id IN ({','.join('?' * len(ids))})"
        return {r["id"]: r for r in self.conn.execute(q, ids)}

    def _hit(self, r: sqlite3.Row, score: float) -> Hit:
        text, locked = unlock(r["text"], self.key)
        return Hit(id=r["id"], score=score, kind=r["kind"], drug_slug=r["drug_slug"],
                   stem=r["stem"], section=r["section"], text=text,
                   asset_path=r["asset_path"], record_id=r["record_id"], locked=locked)

    def search(self, query: str, *, drug=None, kind=None, stem=None, k: int = 8,
               mode: str = "hybrid") -> list[Hit]:
        allowed = self.allowed_ids(drug=drug, kind=kind, stem=stem)
        if allowed is not None and len(allowed) == 0:
            return []

        # An empty query with filters means "list what is there" — asked for every time a
        # caller wants all of a drug's screening verdicts rather than the ones resembling a
        # phrase. Embedding "" makes ollama answer 400 "input exceeds maximum context length",
        # which sends anyone debugging it hunting for an oversized prompt that does not exist.
        if not query.strip():
            if allowed is None:
                return []                      # no filter and no query is not a question
            rows = self.fetch([int(i) for i in sorted(allowed)[:k]])
            return [self._hit(rows[i], 0.0) for i in sorted(rows)]

        pool = max(k * 3, 24)
        vec = self.vector_ranks(self.embed_query(query), allowed, pool) \
            if mode in ("hybrid", "vector") else []
        lex = self.lexical_ranks(query, allowed, pool) \
            if mode in ("hybrid", "lexical") else []

        # Reciprocal rank fusion: no score calibration between two incomparable scales.
        fused: dict[int, float] = {}
        for ranking in (vec, lex):
            for rank, cid in enumerate(ranking):
                fused[cid] = fused.get(cid, 0.0) + 1.0 / (RRF_K + rank + 1)
        order = sorted(fused, key=lambda c: -fused[c])[:k]
        rows = self.fetch(order)
        return [self._hit(rows[c], fused[c]) for c in order if c in rows]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("query")
    ap.add_argument("--drug")
    ap.add_argument("--kind", help="fulltext|caption|table|chart|record|verdict|abstract")
    ap.add_argument("--stem")
    ap.add_argument("-k", type=int, default=8)
    ap.add_argument("--mode", default="hybrid", choices=("hybrid", "vector", "lexical"))
    ap.add_argument("--full", action="store_true", help="print the whole chunk, not a preview")
    args = ap.parse_args()

    store = Store()
    hits = store.search(args.query, drug=args.drug, kind=args.kind, stem=args.stem,
                        k=args.k, mode=args.mode)
    if not hits:
        print("[store] no hits")
        return 0
    for h in hits:
        print(f"\n{h.score:.4f}  {h.cite}")
        if h.asset_path:
            print(f"        asset: {h.asset_path}")
        text = LOCKED_TEXT if h.locked else (h.text if args.full else h.text[:300].replace("\n", " "))
        print(f"        {text}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
