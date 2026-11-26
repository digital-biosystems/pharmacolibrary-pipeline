#!/usr/bin/env python3
"""Populate the regression test KB (<knowledgebase>/_eval/regression) from the real knowledgebase.

For each curated drug we copy ONLY its truth-relevant papers plus the artifacts the pipeline needs:
  papers/{stem}.pdf, _metadata.yaml, _supplement*         (LIVE inputs)
  extracted/{stem}_extracted.tei.xml/.txt, _table_*.json  (LIVE inputs)
  papers/_screen*|_locate*|_transcribe* .yaml             (PK + PD + PGx, filtered to the kept stems —
                                                           DETERMINISTIC mode reuses these frozen caches)
  (the curated ground truth stays in git, data/truth, and is read from there)

Nothing built here is tracked: it is paper content. The caches are copied from the live KB, so a rebuild
changes what the gate replays: freeze the scores afterwards with
`run_regression.py --deterministic --update-baseline`. Re-runnable: it clears each drug's papers/ + extracted/.

Usage:  python -m pharmacolib.evaluation.build_test_kb            # all curated drugs
        python -m pharmacolib.evaluation.build_test_kb amoxicillin
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from pharmacolib import paths  # noqa: E402

SRC_KB = paths.configured_kb_root()            # the machine's real knowledgebase
TEST_KB = paths.regression_kb_root()           # <knowledgebase>/_eval/regression, never tracked
TRUTH_KB = paths.REGRESSION_TRUTH_ROOT         # the curated truth, tracked in data/truth

# curated drug → the stems (papers) that carry ground truth (hardcoded SEED). The live registry is
# data/truth/curated.yaml (scripts/eval/addcurate.sh maintains it); _load_curated() merges it over this.
CURATED: dict[str, list[str]] = {
    "amoxicillin": ["Baklouti_2026", "Albanell-Fernández_2025", "Keij_2023", "Zhang_2025"],
    "ibuprofen": ["Asif_2025"],          # negative: exposure/outcome paper, no popPK params (C0b reject)
}
CURATED_REGISTRY = REPO / "data" / "truth" / "curated.yaml"


def _load_curated() -> dict:
    """Merge the tracked curated.yaml registry over the hardcoded CURATED seed."""
    merged = {d: list(stems) for d, stems in CURATED.items()}
    if CURATED_REGISTRY.is_file():
        reg = yaml.safe_load(CURATED_REGISTRY.read_text(encoding="utf-8")) or {}
        for d, stems in reg.items():
            merged.setdefault(d, [])
            for s in (stems or []):
                if s not in merged[d]:
                    merged[d].append(s)
    return merged

# Frozen LLM-stage caches the deterministic gate replays, per extraction domain. Everything the
# pipeline generates downstream (interpret/validate) is regenerated on each run, so it is not copied.
STEM_CACHES = ("_screenv2.yaml", "_locatev2.yaml", "_transcribev2.yaml",
               "_screenpd.yaml", "_locatepd.yaml", "_transcribepd.yaml",
               "_screenpgx.yaml", "_locatepgx.yaml", "_transcribepgx.yaml")


def _src_drug_dir(slug: str) -> Path:
    for root in ("drugs", "drugs_non_atc"):
        d = SRC_KB / root / f"drug_{slug}"
        if d.is_dir():
            return d
    raise SystemExit(f"drug_{slug} not found in {SRC_KB}")


def _filter_cache(src: Path, dst: Path, stems: set[str]) -> None:
    if not src.is_file():
        return
    data = yaml.safe_load(src.read_text(encoding="utf-8")) or {}
    kept = {k: v for k, v in data.items() if k in stems}
    dst.write_text(yaml.safe_dump(kept, allow_unicode=True, sort_keys=True,
                                  default_flow_style=False), encoding="utf-8")


def build_drug(slug: str, stems: list[str]) -> None:
    src = _src_drug_dir(slug)
    dst = TEST_KB / "drugs" / f"drug_{slug}"
    for sub in ("papers", "extracted"):
        d = dst / sub
        if d.is_dir():
            shutil.rmtree(d)
        d.mkdir(parents=True, exist_ok=True)

    # manifest
    if (src / "manifest.yaml").is_file():
        shutil.copy2(src / "manifest.yaml", dst / "manifest.yaml")

    kept = set(stems)
    # Skip heavy binaries not needed for PK/PD/PGx scoring (figures, charts, zips) — keep the test
    # KB lean and text-diffable: TEI, table JSON/MD, metadata, extracted text, supplement text, PDF.
    def _skip(name: str) -> bool:
        low = name.lower()
        return ("_figure_" in low or "_chart_data" in low or low.endswith(".raw.txt")
                or low.endswith((".png", ".zip", ".gif", ".jpg", ".jpeg", ".tif", ".tiff",
                                 ".docx", ".doc", ".xlsx")))

    for stem in stems:
        for sub in ("papers", "extracted"):
            sdir = src / sub
            if not sdir.is_dir():
                continue
            for f in sdir.iterdir():
                if not f.name.startswith(stem) or _skip(f.name):
                    continue
                tgt = dst / sub / f.name
                if f.is_dir():                       # supplement dir: copy, minus heavy binaries
                    shutil.copytree(f, tgt, dirs_exist_ok=True,
                                    ignore=lambda _d, names: [n for n in names if _skip(n)])
                else:
                    shutil.copy2(f, tgt)

    # frozen LLM-stage caches, filtered to the kept stems (deterministic mode)
    for c in STEM_CACHES:
        _filter_cache(src / "papers" / c, dst / "papers" / c, kept)

    # The curated truth is not copied: it is tracked in data/truth and found from there.
    from pharmacolib.evaluation import truth as ct
    if not (TRUTH_KB / "drugs" / f"drug_{slug}" / "papers" / ct.TRUTH_FILES["pk"]).is_file():
        print(f"  [warn] no popPK ground truth for {slug} — curate "
              f"{TRUTH_KB / 'drugs' / f'drug_{slug}' / 'papers' / ct.TRUTH_FILES['pk']}")

    print(f"built drug_{slug}: {len(stems)} paper(s) → {dst}")


def main() -> None:
    curated = _load_curated()
    which = sys.argv[1:] or list(curated)
    for slug in which:
        if slug not in curated:
            raise SystemExit(f"{slug} not in the curated set: {list(curated)} "
                             f"(register it in {CURATED_REGISTRY.name})")
        build_drug(slug, curated[slug])


if __name__ == "__main__":
    sys.path.insert(0, str(REPO))
    main()
