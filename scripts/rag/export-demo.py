#!/usr/bin/env python3
"""
scripts/rag/export-demo.py — copy the RAG demo into a standalone, distributable repository.

    python scripts/rag/export-demo.py ~/pharma-demo

WHAT GOES OUT, AND WHAT DOES NOT

The demo is the four modules that answer a question (store, tools, agent, chat) plus the
generated data they read: the chunk table, its vectors, the KB export and the recorded demo
transcript. That is everything `pharma_demo.chat` needs, and none of it is a paper.

Not exported, on purpose:
  - the papers themselves (PDF, TEI, abstracts) — the chunk table already holds the text
    that retrieval works on, and the demo never opens a paper
  - figure PNGs cropped from papers. `asset_path` on those chunks becomes NULL; the chunk's
    text (the digitized chart description) stays, so the hit still retrieves and cites
  - the build half of the package (chunk, embed, build, query, prune): it reads the
    knowledgebase, which the demo repo does not have
  - rag/ask.py as-is: it retrieves through Chroma and infers the drug through pk.agent's
    backends. The demo ships its own `ask.py` (scripts/rag/demo/ask.py) that does the same
    three steps — infer the drug, retrieve, answer — over the demo store, with per-call
    token counts printed

Table markdown (`*_table_N.md`, derived by the extractor) IS exported, under data/assets/,
and `asset_path` is rewritten to that relative location so a hit can still show the table.

Site-specific defaults (the example.invalid Ollama hosts) are replaced by OLLAMA_HOST with a
localhost fallback, so the exported repo runs anywhere an Ollama is reachable.

LICENSING — WHAT MAY SHIP IN CLEAR

The chunk table holds the papers' text, and a public repository may carry a paper's text
only when its licence allows redistribution. `literature.license` records each paper's
licence in its metadata; this export applies `is_redistributable` per chunk:

  record, verdict, chart   the extractor's own words                 → always clear
  abstract                 what PubMed itself redistributes           → always clear
  fulltext, caption, table verbatim from the paper                    → clear only under a
                           Creative Commons / public-domain licence; otherwise LOCKED

A locked chunk keeps its vector (so it still ranks) and its citation (drug, paper, section,
kind), but its text is AES-256-GCM ciphertext under a key derived from PHARMA_DEMO_KEY, it
leaves the FTS index, and its table markdown is not copied. The demo without the key shows
the citation and says the text is withheld; with the key it behaves as before. `--no-lock`
exports everything in clear for a private copy. Locking needs the key: set PHARMA_DEMO_KEY
or the export refuses, rather than silently shipping clear text.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
import os
import re
import shutil
import sqlite3
import sys
from pathlib import Path

import yaml

DEV = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(DEV))
from pharmacolib import paths                                    # noqa: E402
from pharmacolib.literature.license import is_redistributable    # noqa: E402

SRC_PKG = DEV / "pharmacolib" / "rag"
SRC_DATA = DEV / "data" / "rag"

LOCK_KINDS = ("fulltext", "caption", "table")     # verbatim paper text; the rest is ours
ENC_PREFIX = "enc1:"                              # store.py recognises this and decrypts


def derive_key(passphrase: str) -> bytes:
    return hashlib.sha256(passphrase.encode("utf-8")).digest()


def encrypt(text: str, key: bytes) -> str:
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    nonce = os.urandom(12)
    ct = AESGCM(key).encrypt(nonce, text.encode("utf-8"), None)
    return ENC_PREFIX + base64.b64encode(nonce + ct).decode("ascii")


def paper_licenses(drug_slugs: list[str]) -> dict[tuple[str, str], str | None]:
    """{(drug_slug, stem): license} from every paper's metadata under the exported drugs."""
    out: dict[tuple[str, str], str | None] = {}
    for slug in drug_slugs:
        d = paths.find_drug_dir(slug)
        for mp in (d / "papers").glob("*_metadata.yaml"):
            try:
                meta = yaml.safe_load(mp.read_text()) or {}
            except yaml.YAMLError:
                meta = {}
            out[(slug, mp.name[:-len("_metadata.yaml")])] = meta.get("license")
    return out

DEMO_MODULES = ["store.py", "tools.py", "agent.py", "chat.py"]
# Written for the demo directly (no rewrite needed); copied verbatim.
DEMO_ONLY = Path(__file__).resolve().parent / "demo"
DEMO_ONLY_MODULES = ["ask.py"]
DATA_FILES = ["chunks.sqlite", "vectors.f32.npy", "kb.sqlite", "manifest.json", "demo.json"]

# The only two things the demo takes from rag/common.py — the rest is chroma/build code.
COMMON_PY = '''"""pharma_demo/common.py — the embedding call the retriever needs, and nothing else.

Trimmed from the development package's rag/common.py: the index is built elsewhere, so the
chunking, chroma and KB-walking code has no business here.
"""
from __future__ import annotations

import os

DEFAULT_EMBED_MODEL = "Tutorify/jina-embeddings-v5-omni-small-retrieval:F16"
DEFAULT_OLLAMA_URL = os.environ.get("OLLAMA_HOST", "http://localhost:11434")


def embed_texts(texts: list[str], *, model: str = DEFAULT_EMBED_MODEL,
                ollama_url: str = DEFAULT_OLLAMA_URL) -> list[list[float]]:
    """Embed a batch of texts with an Ollama embedding model.

    Tries the batch `client.embed(input=[...])` API, falling back to per-text
    `embeddings(prompt=...)` for older ollama clients.
    """
    try:
        import ollama
    except ImportError as e:
        raise RuntimeError("ollama not installed — `pip install ollama`") from e

    client = ollama.Client(host=ollama_url)
    try:
        resp = client.embed(model=model, input=texts)
        return list(resp["embeddings"])
    except (AttributeError, KeyError, TypeError):
        out = []
        for t in texts:
            r = client.embeddings(model=model, prompt=t)
            out.append(list(r["embedding"]))
        return out
'''

INIT_PY = '''"""pharma_demo — ask an extracted pharmacokinetic knowledge base a question, with receipts.

    python -m pharma_demo.chat --demo
    python -m pharma_demo.chat --ask "What is the clearance of tolvaptan?"

WHERE THE DATA COMES FROM

The index is ~2.6 GB (the chunk table, its vectors, the KB export) — too big for this
repository, so it lives in a Hugging Face dataset and is fetched on first use into the
Hugging Face cache (~/.cache/huggingface). `data_dir()` resolves, in order:

  1. PHARMA_DEMO_DATA          an explicit directory (a local export, a shared mount)
  2. ./data/rag                a copy next to this package, if it holds the index
  3. the dataset               huggingface_hub.snapshot_download(PHARMA_DEMO_DATASET)

PHARMA_DEMO_DATASET names the dataset repo, PHARMA_DEMO_REVISION pins a version (a tag or
commit; default main). The download happens when the first Store/Tools is built, not on
import, so --help and the like stay instant.
"""
from __future__ import annotations

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
DATASET = os.environ.get("PHARMA_DEMO_DATASET", "tkulhanek/pharma-rag-demo")
REVISION = os.environ.get("PHARMA_DEMO_REVISION", "main")
INDEX_FILES = ("chunks.sqlite", "vectors.f32.npy", "kb.sqlite", "manifest.json")

_data_dir: Path | None = None


def _has_index(d: Path) -> bool:
    return all((d / f).is_file() for f in INDEX_FILES)


def data_dir() -> Path:
    """The directory holding chunks.sqlite, vectors.f32.npy, kb.sqlite, manifest.json.
    Resolved once; see the module docstring for the order."""
    global _data_dir
    if _data_dir is not None:
        return _data_dir
    env = os.environ.get("PHARMA_DEMO_DATA")
    if env:
        _data_dir = Path(env).expanduser()
        return _data_dir
    local = REPO_ROOT / "data" / "rag"
    if _has_index(local):
        _data_dir = local
        return _data_dir
    try:
        from huggingface_hub import snapshot_download
    except ImportError as e:
        raise SystemExit("the index is not here and huggingface_hub is not installed — "
                         "`pip install huggingface_hub`, or set PHARMA_DEMO_DATA") from e
    print(f"[data] fetching the index from dataset {DATASET}@{REVISION} "
          "(~2.6 GB, once; cached under ~/.cache/huggingface)", flush=True)
    snap = Path(snapshot_download(repo_id=DATASET, repo_type="dataset", revision=REVISION))
    d = snap / "rag"
    if not _has_index(d):
        raise SystemExit(f"[data] {DATASET}@{REVISION} does not hold the index under rag/ "
                         f"(need {', '.join(INDEX_FILES)})")
    _data_dir = d
    return _data_dir


# Kept for callers that imported it; resolves lazily on first attribute access.
class _LazyDir:
    def __truediv__(self, other):
        return data_dir() / other

    def __fspath__(self):
        return os.fspath(data_dir())

    def __str__(self):
        return str(data_dir())


DATA_DIR = _LazyDir()
'''

def rewrite_module(text: str) -> str:
    text = text.replace("from pharmacolib.rag import", "from pharma_demo import")
    text = text.replace("from pharmacolib.rag.", "from pharma_demo.")
    text = text.replace("pharmacolib.rag.", "pharma_demo.")
    text = text.replace("from pharmacolib import paths\n", "from pharma_demo import DATA_DIR\n")
    text = text.replace('paths.REPO_ROOT / "data" / "rag" /', "DATA_DIR /")
    text = text.replace(
        'f"[tools] {self.kb_path} missing — build it with:\\n"\n'
        '                f"    python -m pharmacolib.export.sqlite --out {self.kb_path}")',
        'f"[tools] {self.kb_path} missing — set PHARMA_DEMO_DATA to a directory holding the index, "\n'
        '                f"or unset it to fetch the dataset")')
    text = text.replace("from pharmacolib.llm_defaults import ollama_host\n", "")
    text = text.replace("ollama_host()", '(os.environ.get("OLLAMA_HOST") or "http://127.0.0.1:11434")')
    if "os.environ" in text and not re.search(r"^import os$", text, re.M):
        text = text.replace("from __future__ import annotations\n", "from __future__ import annotations\n\nimport os\n", 1)
    leftovers = [l for l in text.splitlines() if "pharmacolib" in l or "paths." in l]
    if leftovers:
        raise SystemExit("unrewritten references:\n  " + "\n  ".join(leftovers))
    return text


def export(dest: Path, *, lock: bool = True, key: bytes | None = None,
           src_data: Path = SRC_DATA) -> None:
    pkg = dest / "pharma_demo"
    data = dest / "data" / "rag"
    assets = dest / "data" / "assets"
    for d in (pkg, data, assets):
        d.mkdir(parents=True, exist_ok=True)

    (pkg / "__init__.py").write_text(INIT_PY)
    (pkg / "common.py").write_text(COMMON_PY)
    for m in DEMO_MODULES:
        (pkg / m).write_text(rewrite_module((SRC_PKG / m).read_text()))
    for m in DEMO_ONLY_MODULES:
        shutil.copy2(DEMO_ONLY / m, pkg / m)

    for f in DATA_FILES:
        shutil.copy2(src_data / f, data / f)

    conn = sqlite3.connect(data / "chunks.sqlite")

    # Licensing: lock the verbatim paper text of papers without a redistributable licence.
    conn.execute("ALTER TABLE chunk ADD COLUMN license TEXT")
    conn.execute("ALTER TABLE chunk ADD COLUMN locked INTEGER NOT NULL DEFAULT 0")
    slugs = [r[0] for r in conn.execute("SELECT DISTINCT drug_slug FROM chunk")]
    lic = paper_licenses(slugs)
    conn.executemany("UPDATE chunk SET license=? WHERE drug_slug=? AND stem=?",
                     [(v, s, st) for (s, st), v in lic.items()])
    locked_stems: set[tuple[str, str]] = set()
    n_locked = n_clear = 0
    if lock:
        ph = ",".join("?" * len(LOCK_KINDS))
        rows = conn.execute(f"SELECT id, drug_slug, stem, text FROM chunk WHERE kind IN ({ph})",
                            LOCK_KINDS).fetchall()
        for cid, slug, stem, text in rows:
            if is_redistributable(lic.get((slug, stem))):
                n_clear += 1
                continue
            conn.execute("UPDATE chunk SET text=?, locked=1 WHERE id=?", (encrypt(text, key), cid))
            conn.execute("DELETE FROM chunk_fts WHERE rowid=?", (cid,))
            locked_stems.add((slug, stem))
            n_locked += 1

    # Assets: tables travel (when their paper's text may), figures do not.
    n_md = n_png = 0
    for cid, slug, stem, path in conn.execute(
            "SELECT id, drug_slug, stem, asset_path FROM chunk WHERE asset_path IS NOT NULL").fetchall():
        p = Path(path)
        if p.suffix == ".md" and p.exists() and (slug, stem) not in locked_stems:
            drug = p.parent.parent.name          # …/drug_x/extracted/file.md
            rel = Path("assets") / drug / p.name
            (assets / drug).mkdir(exist_ok=True)
            shutil.copy2(p, assets / drug / p.name)
            conn.execute("UPDATE chunk SET asset_path=? WHERE id=?", (str(rel), cid))
            n_md += 1
        else:
            conn.execute("UPDATE chunk SET asset_path=NULL WHERE id=?", (cid,))
            n_png += 1
    conn.commit()
    conn.execute("VACUUM")
    conn.close()

    # The recorded transcript names the figures it showed by absolute path; keep the file
    # names (what the demo prints) and drop the path, which points into the dev checkout.
    demo = json.loads((data / "demo.json").read_text())
    for turn in demo:
        turn["assets"] = [Path(a).name for a in turn.get("assets", [])]
    (data / "demo.json").write_text(json.dumps(demo, indent=1, ensure_ascii=False) + "\n")

    man = json.loads((data / "manifest.json").read_text())
    man["chunks_db"] = "chunks.sqlite"
    man.pop("host", None)                  # site-specific; the store falls back to OLLAMA_HOST
    man["locked"] = {"kinds": list(LOCK_KINDS), "chunks": n_locked, "clear": n_clear,
                     "cipher": "aes-256-gcm", "key": "sha256(PHARMA_DEMO_KEY)"} if lock else None
    (data / "manifest.json").write_text(json.dumps(man, indent=2) + "\n")

    print(f"[export] modules: {', '.join(DEMO_MODULES)} + common.py (trimmed) "
          f"+ {', '.join(DEMO_ONLY_MODULES)} (demo-only)")
    print(f"[export] data: {', '.join(DATA_FILES)}")
    n_papers = len(lic)
    n_ok = sum(1 for v in lic.values() if is_redistributable(v))
    n_unk = sum(1 for v in lic.values() if v is None)
    print(f"[export] licences: {n_papers} papers, {n_ok} redistributable, {n_unk} never looked up"
          + (" — run literature.license first" if n_unk else ""))
    if lock:
        print(f"[export] locked: {n_locked:,} {'/'.join(LOCK_KINDS)} chunks encrypted "
              f"({len(locked_stems)} papers); {n_clear:,} left in clear")
    else:
        print("[export] --no-lock: every chunk in clear — do not publish this copy")
    print(f"[export] assets: {n_md} table markdown files copied; {n_png} figure PNG references dropped")
    print(f"[export] → {dest}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dest", help="the demo repository to write into")
    ap.add_argument("--no-lock", action="store_true",
                    help="ship every chunk in clear (private copies only)")
    ap.add_argument("--data", default=str(SRC_DATA), help="source data/rag directory")
    args = ap.parse_args()
    key = None
    if not args.no_lock:
        passphrase = os.environ.get("PHARMA_DEMO_KEY", "")
        if not passphrase:
            raise SystemExit("[export] PHARMA_DEMO_KEY is not set — locked chunks need a key. "
                             "Set it, or pass --no-lock for a private, all-clear copy.")
        key = derive_key(passphrase)
    export(Path(args.dest).expanduser(), lock=not args.no_lock, key=key,
           src_data=Path(args.data).expanduser())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
