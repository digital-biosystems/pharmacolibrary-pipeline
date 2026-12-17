"""docs/data_page.py — the site's "Data & downloads" page (data.md).

The downloads are the three Zenodo records of release 26.11: the research dataset, the
redistributable source corpus (full texts under licences that allow redistribution, commercial
use included) and the non-commercial source corpus. The page reads as if the records were
published. A link names the record only: the secret preview token Zenodo issues for review of an
unpublished record is never written here.

    python -m pharmacolib.docs.data_page            # write data.md into the site
"""
from __future__ import annotations

import argparse
from pathlib import Path

from pharmacolib import paths

# (title, record id = DOI suffix, size, licence, what it holds). Sizes are approximate: the
# records are still being filled and Zenodo's own totals differ from the descriptions.
ZENODO_VERSION = "26.11"
ZENODO_RECORDS = (
    ("Research dataset", "24119263", "0.59 GB, 2 tar.gz shards (1.7 GB unpacked)", "CC BY 4.0",
     "Per-drug records of population pharmacokinetic, pharmacodynamic and pharmacogenomic "
     "models extracted from published papers, with the provenance of every value, the "
     "automatic reviewer's verdicts and the simulation models. Start here."),
    ("Redistributable source corpus", "24125755", "41.4 GB, 11 tar shards", "CC BY 4.0",
     "Full texts of the relevant papers whose licences allow redistribution, commercial reuse "
     "included (10,977 papers, 2,865 drug folders). Unpacks beside the research dataset."),
    ("Non-commercial source corpus", "24133749", "20.6 GB, 6 tar shards", "CC BY-NC 4.0",
     "Full texts of the relevant papers whose licences allow redistribution for "
     "non-commercial purposes only (6,335 papers, 2,511 drug folders). Unpacks beside the research dataset."),
)


# The site's licences, in short; the docs repository's LICENSE and THIRD_PARTY_NOTICES.md hold
# the full terms. Kept here so that rewriting data.md never drops it.
_SITE_REPO = "https://github.com/pharmacolibrary/pharmacolibrary.github.io/blob/main"
LICENCES = f"""## Licences

This website has two licences. The full terms are in
[`LICENSE`]({_SITE_REPO}/LICENSE).

- **Code** (the site's HTML, JavaScript, CSS and scripts) is under the BSD 3-Clause License.
- **Content** (the pages, extracted records, parameter files, model files, diagrams and the
  data files the site loads) is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
  Attribute it as "Pharmacolibrary (https://pharmacolibrary.github.io/)" and cite the paper
  named on the home page.

Neither licence covers third-party material, which keeps its owners' terms:

- **ATC codes, ATC class names and Defined Daily Doses (DDD)** come from the
  [WHO Collaborating Centre for Drug Statistics Methodology](https://atcddd.fhi.no/), Oslo,
  Norway, ATC/DDD Index. They are used under the Centre's
  [terms](https://atcddd.fhi.no/copyright_disclaimer/): use requires a reference to the Centre,
  copying and distribution for commercial purposes is not allowed, and the material may not be
  changed. Where a model's dose was not captured from its paper, the default dose shown is the
  WHO ATC DDD for the route.
- **Third-party software** on the site is listed with its licence in
  [`THIRD_PARTY_NOTICES.md`]({_SITE_REPO}/THIRD_PARTY_NOTICES.md).
  The simulation templates (FMU and WebAssembly) are GPL-3.0.
- **Third-party data in the site's databases**: the ClinPGx rows and guideline
  recommendations (behind [Sites & interactions](#/sites) and the Query chat) are CC BY-SA
  4.0; the paper abstracts the Query chat reads each keep their own licence (Creative Commons
  or public domain only). `LICENSE`, section 3d, names them.
- **ADME actors**: which drug is a substrate, inhibitor or inducer of which enzyme or
  transporter comes from the [FDA's drug-interaction
  tables](https://www.fda.gov/drugs/drug-interactions-labeling/drug-development-and-drug-interactions-table-substrates-inhibitors-and-inducers)
  (public domain), the FDA's product labels through
  [openFDA](https://open.fda.gov/apis/drug/label/) (CC0 1.0),
  [RxClass](https://mor.nlm.nih.gov/RxClass/) (public domain),
  [ChEMBL](https://www.ebi.ac.uk/chembl/) (CC BY-SA 3.0) and
  [ClinPGx](https://www.clinpgx.org/) (CC BY-SA 4.0); the tissue each actor works in is this
  project's own table. This product uses publicly available data from the U.S. National
  Library of Medicine (NLM), National Institutes of Health, Department of Health and Human
  Services; NLM is not responsible for the product and does not endorse or recommend this or
  any other product.
- **DrugBank**: the site uses only DrugBank's CC0 open data (identifiers, names, synonyms,
  molar masses and formulas of its structures), nothing from its full database.
- **Other third-party data** is used under the terms its source sets, as noted where it
  appears: Wikipedia excerpts (CC BY-SA 4.0), EMA medicine information, T3DB (free
  for non-commercial use with attribution), ClinPGx/PharmGKB, CPIC and DPWG guidelines,
  PubMed and Crossref metadata, and text or figures from papers (each under its paper's
  licence).
"""


def render(docs_dir: Path | None = None) -> str:
    L = ["# Data & downloads", "",
         f"The data are published on Zenodo, release {ZENODO_VERSION}.", "",
         "| Record | Contents | Size | Licence | DOI |",
         "|---|---|---|---|---|"]
    for title, rid, size, lic, what in ZENODO_RECORDS:
        L.append(f"| [{title}](https://zenodo.org/records/{rid}) | {what} | {size} | {lic} | "
                 f"[10.5281/zenodo.{rid}](https://doi.org/10.5281/zenodo.{rid}) |")
    from pharmacolib.docs import numbers_view as nv
    rel = nv.load_release(docs_dir) if docs_dir else None
    if rel:
        L += ["", "## What the research dataset counts", "",
              "The numbers the Zenodo record states, counted by the same code as the website's "
              "(see [About](#/pipeline) for the definitions and the live numbers). The dataset "
              "holds the drugs only; the toxins and the Modelica library are not in it.", "",
              nv.data_table(rel)]
    L += ["",
          "Cite the research dataset. The two source corpora are its supplements: each file keeps "
          "the licence of its paper, listed in `ATTRIBUTIONS.csv` and `MANIFEST.csv`. The "
          "non-commercial corpus is for non-commercial use only.", "",
          LICENCES,
          "> These are research data extracted by software from published papers. They are not "
          "clinically validated and must not be used for dosing decisions.", ""]
    return "\n".join(L)


def write(docs_dir: Path | None = None) -> Path:
    docs_dir = Path(docs_dir) if docs_dir else paths.docs_dir()
    out = docs_dir / "data.md"
    text = render(docs_dir)
    if not out.is_file() or out.read_text(encoding="utf-8") != text:
        out.write_text(text, encoding="utf-8")
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--docs-dir", type=Path)
    print(write(ap.parse_args().docs_dir))


if __name__ == "__main__":
    main()
