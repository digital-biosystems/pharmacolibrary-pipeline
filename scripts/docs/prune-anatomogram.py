#!/usr/bin/env python3
"""
prune-anatomogram.py — the body drawing behind the /sites anatomogram.

Source: EMBL-EBI Expression Atlas anatomogram, homo_sapiens.female.svg and .male.svg
  https://github.com/ebi-gene-expression-group/anatomogram  (images CC BY 4.0, code Apache-2.0)
  pinned commit 9fcc37022cce1e2862692a5f5fbfb78572b87e67 (2019-12-12)

The upstream file is a 430 KB Inkscape drawing with 77 organs, one <g>/<path> per organ whose
id is the UBERON id and whose style is fill:none;stroke:none (invisible until coloured), plus
a LAYER_OUTLINE silhouette. This keeps the outline and only the organs pk-sites.js can map a
KB tissue to, strips the Inkscape/sodipodi metadata, and re-orders the organs so the ones
drawn behind others in the front view (kidney behind the small intestine) come later and stay
visible when both are tinted. pk-sites.js fetches the result once on the /sites page and
drives fill / stroke per organ id.

    python scripts/docs/prune-anatomogram.py                # female: knowledgebase/inputs/… → site assets/img/…
    python scripts/docs/prune-anatomogram.py --sex male     # the male view (/sites toggle)

The two views keep the same shared organs; each adds its own sex-specific ones — female:
mammary gland, placenta, ovary; male: testis, prostate gland — so a drug set's evidence at a
sex-specific tissue is drawn only on the body that has it.
"""
from __future__ import annotations

import argparse
import os
import re
import sys
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

COMMIT = "9fcc37022cce1e2862692a5f5fbfb78572b87e67"
UPSTREAM = ("https://raw.githubusercontent.com/ebi-gene-expression-group/anatomogram/"
            + COMMIT + "/src/svg/homo_sapiens.{sex}.svg")
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from pharmacolib import paths

SRC = str(paths.raw_inputs_root() / "anatomogram" / "homo_sapiens.{sex}.svg")
SITE = Path(os.environ.get("PHARMACOLIB_DOCS_DIR", REPO.parent / "pharmacolibrary-docs")).expanduser()
OUT = str(SITE / "assets/img/anatomogram-hs-{sex}.svg")

# Draw order = list order; the second field keeps an organ to one sex's drawing. Big background shapes first (skin is the whole body surface,
# the vessel tree spans it), organs that sit in front last; kidney after the intestine so a
# tinted kidney is not hidden behind a tinted intestine.
KEEP = [
    ("UBERON_0000014", None),       # skin (zone of skin)
    ("UBERON_0001013", None),       # adipose tissue
    ("UBERON_0001134", None),       # skeletal muscle
    ("CL_0000738", None),           # leukocyte — the vessel tree UBERON_0001981 reuses; moved to <defs> below
    ("UBERON_0001981", None),       # blood vessel  <use href="#CL_0000738">
    ("UBERON_0002048", None),       # lung
    ("UBERON_0000310", "female"),   # breast (mammary gland)
    ("UBERON_0000948", None),       # heart
    ("UBERON_0002107", None),       # liver
    ("UBERON_0002110", None),       # gall bladder (stands in for bile duct)
    ("UBERON_0000945", None),       # stomach
    ("UBERON_0002108", None),       # small intestine
    ("UBERON_0002116", None),       # ileum
    ("UBERON_0002113", None),       # kidney
    ("UBERON_0002369", None),       # adrenal gland
    ("UBERON_0001987", "female"),   # placenta
    ("UBERON_0000992", "female"),   # ovary
    ("UBERON_0002367", "male"),     # prostate gland
    ("UBERON_0000473", "male"),     # testis
    ("UBERON_0000955", None),       # brain
]
SVG = "http://www.w3.org/2000/svg"
XLINK = "http://www.w3.org/1999/xlink"


def prune(src: Path, sex: str = "female") -> str:
    keep = [i for i, only in KEEP if only in (None, sex)]
    ET.register_namespace("", SVG)
    ET.register_namespace("xlink", XLINK)
    root = ET.parse(src).getroot()
    layers = {g.get("id"): g for g in root if g.get("id") in ("LAYER_EFO", "LAYER_OUTLINE")}
    efo, outline = layers["LAYER_EFO"], layers["LAYER_OUTLINE"]
    by_id = {el.get("id"): el for el in efo}
    missing = [i for i in keep if i not in by_id]
    if missing:
        sys.exit(f"upstream lacks organ(s): {missing}")
    for el in list(root):
        if el is not efo and el is not outline:
            root.remove(el)
    for el in list(efo):
        efo.remove(el)
    for i in keep:
        efo.append(by_id[i])
    # outline behind the organs
    root.remove(outline)
    root.insert(0, outline)
    # The vessel tree is drawn by <use href="#CL_0000738"> (UBERON_0001981, blood vessel);
    # the referenced group carries its own style="fill:none", which would beat any fill set
    # on the <use>. Move it into <defs> without that style so it renders only through the
    # <use> and takes the <use>'s fill.
    cl = by_id["CL_0000738"]
    efo.remove(cl)
    cl.attrib.pop("style", None)
    defs = ET.Element(f"{{{SVG}}}defs")
    defs.append(cl)
    root.insert(0, defs)
    for el in [root, *root.iter()]:
        for k in list(el.attrib):
            if k.startswith("{http://www.inkscape.org") or k.startswith("{http://sodipodi"):
                del el.attrib[k]
    root.attrib.pop("width", None)
    root.attrib.pop("height", None)
    root.set("id", "pks-anatomogram")
    text = ET.tostring(root, encoding="unicode")
    text = re.sub(r"\s+", " ", text).replace("> <", "><")
    return (f'<!-- EMBL-EBI Expression Atlas anatomogram, homo_sapiens.{sex}.svg, CC BY 4.0; '
            f'pruned by scripts/docs/prune-anatomogram.py from commit {COMMIT} -->\n' + text + "\n")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sex", choices=("female", "male"), default="female")
    ap.add_argument("--src", type=Path, default=None, help="upstream SVG (downloaded when absent)")
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args()
    a.src = a.src or Path(SRC.format(sex=a.sex))
    a.out = a.out or Path(OUT.format(sex=a.sex))
    if not a.src.is_file():
        a.src.parent.mkdir(parents=True, exist_ok=True)
        print(f"downloading {UPSTREAM.format(sex=a.sex)}")
        urllib.request.urlretrieve(UPSTREAM.format(sex=a.sex), a.src)
    text = prune(a.src, a.sex)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    changed = not (a.out.is_file() and a.out.read_text(encoding="utf-8") == text)
    if changed:
        a.out.write_text(text, encoding="utf-8")
    print(f"{a.out}: {len(text) / 1e3:.0f} kB, "
          f"{sum(1 for _, only in KEEP if only in (None, a.sex))} organ(s)"
          f"{'' if changed else ' (unchanged)'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
