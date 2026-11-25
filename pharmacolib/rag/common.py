#!/usr/bin/env python3
"""
rag/common.py — shared primitives for the drug-document RAG index.

Holds the things rag.build and rag.query both need:
  * the on-disk vector store location and collection name;
  * the embedding helper (Ollama by default — offline-first, matching the rest of
    the pipeline; embeddings are computed here and passed explicitly to Chroma, so
    we do not depend on Chroma's version-specific EmbeddingFunction interface);
  * the Chroma client/collection factory;
  * per-drug document gathering (abstracts, GROBID full text, extracted tables,
    PK-record notes) and a simple word-based chunker.

External deps (chromadb, ollama) are imported lazily so this package imports even
when they are not installed.

The vector store lives at knowledgebase/.chroma/ — it is a derived artifact
(rebuildable from sources), so it is gitignored, like the downloaded PDFs.
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

import json
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

import yaml

from pharmacolib import paths

VECTORSTORE_DIR = paths.KB / ".chroma"
COLLECTION = "drug_docs"
# Second collection in the SAME store: one record per drug holding its generic name
# + synonyms + brands, for semantic drug resolution (handles synonyms/brands that the
# Latin-INN fuzzy matcher misses, e.g. acetaminophen -> paracetamol).
NAMES_COLLECTION = "drug_names"
# Exact {normalized name/synonym/brand -> drug slug} map, written next to the store by
# build_names(). Primary resolver — exact synonym lookup beats fuzzy embedding ranking
# (e.g. acetaminophen -> paracetamol, not a near-name prodrug like propacetamol).
SYNONYMS_FILENAME = "drug_synonyms.json"
# Max cosine distance for the embedding fallback (strict, since the exact map handles
# known synonyms; embeddings only catch typos / unseen variants).
RESOLVE_MAX_DISTANCE = 0.35

DEFAULT_EMBED_MODEL = "Tutorify/jina-embeddings-v5-omni-small-retrieval:F16"
DEFAULT_OLLAMA_URL = ollama_host()

# Chunking (word-based ≈ token-based for English prose: ~0.75 words/token).
#
# The default embedding model (jina-embeddings-v5 ...) accepts ~32768 tokens, but a
# big input window is NOT a reason to make chunks huge: retrieval precision drops when
# one vector has to summarise a large passage. So fulltext is chunked at a moderate
# ~1000 words (~1.4k tokens) — coherent enough to keep a PK paragraph/section together,
# small enough to stay a precise retrieval unit. The long context is instead used to
# keep ATOMIC docs (abstract / table / pk_record) whole — embedded as a single vector
# rather than split mid-table — unless they approach the context limit.
CHUNK_WORDS = 1000
CHUNK_OVERLAP = 150

MODEL_CONTEXT_TOKENS = 32768
# Safety cap in words (~0.75 words/token, ~90% of context) above which even an
# "atomic" doc is chunked to avoid exceeding the embedding model's input window.
ATOMIC_MAX_WORDS = int(MODEL_CONTEXT_TOKENS * 0.75 * 0.9)
# Doc types chunked into overlapping windows; everything else is embedded atomically.
CHUNKED_TYPES = {"fulltext"}


# ── document model ────────────────────────────────────────────────────────────

@dataclass
class Document:
    """One source document for a drug, before chunking."""
    drug: str
    doc_type: str          # abstract | fulltext | table | pk_record
    source_paper: str      # author_year stem (or "" when not paper-bound)
    text: str
    atc: str = ""          # first ATC code from the manifest, for metadata filtering
    extra: dict = field(default_factory=dict)   # reserved (pmid/doi/page — TODO)


# ── embeddings (Ollama) ───────────────────────────────────────────────────────

def embed_texts(texts: list[str], *, model: str = DEFAULT_EMBED_MODEL,
                ollama_url: str = DEFAULT_OLLAMA_URL) -> list[list[float]]:
    """Embed a batch of texts with an Ollama embedding model.

    Tries the batch `client.embed(input=[...])` API, falling back to per-text
    `embeddings(prompt=...)` for older ollama clients.
    """
    try:
        from pharmacolib.pk.agent import ollama_client
    except ImportError as e:
        raise RuntimeError("ollama not installed — `pip install ollama`") from e

    client = ollama_client(ollama_url)
    try:
        resp = client.embed(model=model, input=texts)
        return list(resp["embeddings"])
    except (AttributeError, KeyError, TypeError):
        out = []
        for t in texts:
            r = client.embeddings(model=model, prompt=t)
            out.append(list(r["embedding"]))
        return out


# ── Chroma client / collection ────────────────────────────────────────────────

def get_client(path: Path = VECTORSTORE_DIR):
    try:
        import chromadb
    except ImportError as e:
        raise RuntimeError(
            "chromadb not installed — `pip install chromadb` to build/query the RAG index") from e
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    return chromadb.PersistentClient(path=str(path))


def get_collection(*, path: Path = VECTORSTORE_DIR, name: str = COLLECTION,
                   create: bool = True):
    """Return the persistent Chroma collection (created if missing when create=True).

    Embeddings are supplied explicitly by build/query, so the collection carries no
    embedding function of its own.
    """
    client = get_client(path)
    if create:
        return client.get_or_create_collection(name=name, metadata={"hnsw:space": "cosine"})
    return client.get_collection(name=name)


def delete_collection(*, path: Path = VECTORSTORE_DIR, name: str = COLLECTION) -> bool:
    """Erase the whole collection. Returns True if one was deleted, False if absent."""
    client = get_client(path)
    try:
        client.delete_collection(name=name)
        return True
    except Exception:
        return False


def prune_where(*, path: Path = VECTORSTORE_DIR, name: str = COLLECTION,
                where: dict) -> int:
    """Delete records matching a metadata filter (e.g. {"drug": "tolvaptan"}).
    Returns the number of records removed. For a full wipe use delete_collection()."""
    try:
        col = get_collection(path=path, name=name, create=False)
    except Exception:
        return 0   # collection doesn't exist → nothing to prune
    before = col.count()
    col.delete(where=where)
    return before - col.count()


# ── per-drug document gathering ───────────────────────────────────────────────

def _manifest_atc(drug_dir: Path) -> str:
    mp = drug_dir / "manifest.yaml"
    if not mp.is_file():
        return ""
    try:
        m = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return ""
    codes = m.get("atc_codes") or []
    return codes[0] if codes else ""


def gather_documents(drug_dir: Path) -> list[Document]:
    """Collect the indexable documents for one drug directory.

    Sources:
      abstract  — papers/{stem}_abstract.txt
      fulltext  — extracted/{stem}_extracted.txt   (GROBID plain text)
      table     — extracted/{stem}_table_*.json     (markdown field)
      pk_record — pk/*_pk*.yaml                       (pk_description + notes per record)
    """
    drug = drug_dir.name[5:] if drug_dir.name.startswith("drug_") else drug_dir.name
    atc = _manifest_atc(drug_dir)
    docs: list[Document] = []

    papers = drug_dir / "papers"
    if papers.is_dir():
        for f in sorted(papers.glob("*_abstract.txt")):
            text = f.read_text(encoding="utf-8", errors="replace").strip()
            if text:
                docs.append(Document(drug, "abstract", f.stem[:-9], text, atc))

    extracted = drug_dir / "extracted"
    if extracted.is_dir():
        for f in sorted(extracted.glob("*_extracted.txt")):
            text = f.read_text(encoding="utf-8", errors="replace").strip()
            if text:
                docs.append(Document(drug, "fulltext", f.stem[:-10], text, atc))
        for f in sorted(extracted.glob("*_table_*.json")):
            try:
                rec = json.loads(f.read_text(encoding="utf-8"))
            except (json.JSONDecodeError, OSError):
                continue
            md = (rec.get("markdown") or "").strip()
            if md:
                title = rec.get("title") or ""
                stem = f.stem.split("_table_", 1)[0]
                docs.append(Document(drug, "table", stem, f"{title}\n{md}".strip(), atc))

    pk_dir = drug_dir / "pk"
    if pk_dir.is_dir():
        for f in sorted(pk_dir.glob("*_pk*.yaml")):
            if f.name.startswith("_pk_report"):
                continue
            try:
                data = yaml.safe_load(f.read_text(encoding="utf-8"))
            except yaml.YAMLError:
                continue
            for rec in (data if isinstance(data, list) else []):
                if not isinstance(rec, dict):
                    continue
                parts = [rec.get("pk_description") or "", rec.get("notes") or ""]
                text = "\n".join(p for p in parts if p).strip()
                if text:
                    stem = rec.get("_source_paper") or f.stem
                    docs.append(Document(drug, "pk_record", stem, text, atc))

    return docs


# ── drug-name records & resolution (NAMES_COLLECTION) ─────────────────────────

def iter_drug_name_records():
    """Yield (slug, generic_name, names_text) for every drug, from its manifest.

    names_text joins generic name + synonyms + brands (deduped) — the document that
    gets embedded into NAMES_COLLECTION for semantic drug resolution.
    """
    for d in paths.iter_drug_dirs():
        mp = d / "manifest.yaml"
        if not mp.is_file():
            continue
        try:
            m = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            continue
        generic = (m.get("generic_name") or "").strip()
        slug = d.name[5:] if d.name.startswith("drug_") else d.name
        names, seen = [], set()
        for nm in [generic, *(m.get("synonyms") or []), *(m.get("brands") or [])]:
            nm = (nm or "").strip()
            key = nm.lower()
            if nm and key not in seen:
                seen.add(key)
                names.append(nm)
        if names:
            yield slug, generic, " | ".join(names)


def _norm_name(s: str) -> str:
    return re.sub(r"\s+", " ", (s or "").strip().lower())


def _is_combination(slug: str, generic: str) -> bool:
    return ("combinations" in slug or "_and_" in slug or "_with_" in slug
            or ";" in (generic or "") or " / " in (generic or ""))


def build_synonym_map(path: Path = VECTORSTORE_DIR) -> dict[str, str]:
    """Build {normalized name/synonym/brand -> drug slug} from all manifests and write
    it to path/SYNONYMS_FILENAME.

    DrugBank synonym/brand lists for fixed-dose combinations are polluted with
    co-ingredient names, so a naive map produces wrong links (acetaminophen -> some
    combination/co-drug). To stay trustworthy:
      * a drug's own GENERIC name always maps to that drug (single-compound preferred
        over a combination, shorter slug breaks ties);
      * a SYNONYM/BRAND maps only when exactly ONE drug claims it (unambiguous) —
        ambiguous synonyms get no entry (resolve_drug then returns None or falls to
        the embedding step) rather than a confidently-wrong answer.
    """
    generic_best: dict[str, tuple] = {}          # key -> (rank, slug) for generic names
    syn_claims: dict[str, set] = {}              # key -> set of slugs (synonyms/brands)
    syn_pick: dict[str, tuple] = {}              # key -> (rank, slug) preferred claimant
    for slug, generic, names_text in iter_drug_name_records():
        is_combo = _is_combination(slug, generic)
        for i, nm in enumerate(names_text.split(" | ")):
            key = _norm_name(nm)
            if not key:
                continue
            if i == 0:   # the generic name
                rank = (not is_combo, -len(slug))
                if key not in generic_best or rank > generic_best[key][0]:
                    generic_best[key] = (rank, slug)
            else:        # synonym / brand
                syn_claims.setdefault(key, set()).add(slug)
                rank = (not is_combo, -len(slug))
                if key not in syn_pick or rank > syn_pick[key][0]:
                    syn_pick[key] = (rank, slug)

    mapping = {k: v[1] for k, v in generic_best.items()}
    for key, slugs in syn_claims.items():
        if key in mapping:
            continue                      # a generic name already owns this key
        if len(slugs) == 1:               # unambiguous synonym/brand
            mapping[key] = syn_pick[key][1]

    Path(path).mkdir(parents=True, exist_ok=True)
    (Path(path) / SYNONYMS_FILENAME).write_text(
        json.dumps(mapping, ensure_ascii=False), encoding="utf-8")
    return mapping


_SYNONYM_CACHE: dict[str, dict[str, str]] = {}


def load_synonym_map(path: Path = VECTORSTORE_DIR) -> dict[str, str]:
    """Load (and cache) the synonym map written by build_synonym_map(); {} if absent."""
    key = str(path)
    if key not in _SYNONYM_CACHE:
        f = Path(path) / SYNONYMS_FILENAME
        try:
            _SYNONYM_CACHE[key] = json.loads(f.read_text(encoding="utf-8")) if f.is_file() else {}
        except (json.JSONDecodeError, OSError):
            _SYNONYM_CACHE[key] = {}
    return _SYNONYM_CACHE[key]


def resolve_drug(
    text: str, *,
    path: Path = VECTORSTORE_DIR,
    names_collection: str = NAMES_COLLECTION,
    embed_model: str = DEFAULT_EMBED_MODEL,
    ollama_url: str = DEFAULT_OLLAMA_URL,
    max_distance: float = RESOLVE_MAX_DISTANCE,
) -> str | None:
    """Resolve free text (a drug name, synonym, brand, or short phrase) to a drug slug.

    1. fast path — paths.find_drug_dir_fuzzy() (exact name + Latin-INN endings);
    2. exact synonym/brand map (build_names writes it) — beats fuzzy embedding ranking;
    3. embedding — nearest NAMES_COLLECTION record within max_distance, but only if the
       query text appears as a token in the matched record's names (guards against
       near-name false matches, e.g. paracetamol vs propacetamol).
    Returns the drug slug (== the {drug} metadata value in drug_docs), or None.
    """
    text = (text or "").strip()
    if not text:
        return None

    d = paths.find_drug_dir_fuzzy(text)
    if d is not None:
        return d.name[5:] if d.name.startswith("drug_") else d.name

    slug = load_synonym_map(path).get(_norm_name(text))
    if slug:
        return slug

    try:
        col = get_collection(path=path, name=names_collection, create=False)
        emb = embed_texts([text], model=embed_model, ollama_url=ollama_url)[0]
        res = col.query(query_embeddings=[emb], n_results=1,
                        include=["documents", "metadatas", "distances"])
    except Exception:
        return None   # names collection not built / embed failed
    docs = (res.get("documents") or [[]])[0]
    metas = (res.get("metadatas") or [[]])[0]
    dists = (res.get("distances") or [[]])[0]
    if not (metas and dists and dists[0] <= max_distance):
        return None
    # token guard: the query must actually appear in the matched record's names
    matched_names = _norm_name(docs[0] if docs else "")
    q = _norm_name(text)
    if q in matched_names or any(w in matched_names.split() for w in q.split()):
        return (metas[0] or {}).get("drug")
    return None


# ── chunking ──────────────────────────────────────────────────────────────────

def chunk_text(text: str, *, size: int = CHUNK_WORDS, overlap: int = CHUNK_OVERLAP) -> list[str]:
    """Split text into overlapping word windows. Short text → a single chunk."""
    words = text.split()
    if len(words) <= size:
        return [text] if text.strip() else []
    step = max(size - overlap, 1)
    chunks = []
    for start in range(0, len(words), step):
        window = words[start:start + size]
        if window:
            chunks.append(" ".join(window))
        if start + size >= len(words):
            break
    return chunks


def chunks_for(doc: "Document") -> list[str]:
    """Chunks to embed for a document, by type.

    fulltext is split into overlapping ~CHUNK_WORDS windows. Atomic types (abstract,
    table, pk_record) are kept whole — embedded as one vector — exploiting the
    embedding model's long context, unless they exceed ATOMIC_MAX_WORDS (then they
    are chunked so as not to overflow the model's input window).
    """
    text = doc.text.strip()
    if not text:
        return []
    if doc.doc_type in CHUNKED_TYPES:
        return chunk_text(text)
    if len(text.split()) <= ATOMIC_MAX_WORDS:
        return [text]
    return chunk_text(text)   # oversized atomic doc → fall back to windowing


def chunk_id(drug: str, source_paper: str, doc_type: str, idx: int) -> str:
    """Stable id so re-indexing upserts in place (idempotent)."""
    return f"{drug}::{source_paper}::{doc_type}::{idx}"
