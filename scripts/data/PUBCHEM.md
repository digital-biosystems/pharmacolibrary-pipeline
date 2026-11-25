# PubChem compound subset (local)

Stored in `knowledgebase/inputs/pubchem/` (or `PHARMACOLIB_INPUTS_ROOT/pubchem/`).
The whole dataset directory is untracked, including both subsets and the SQLite index.

What the molar-mass resolver (`pk.molar_mass`) looks names up in before it asks the PubChem
API — PubChem throttles and blocks fast clients, and a KB-wide run makes thousands of lookups.

Built by `scripts/data/fetch-pubchem.sh`, which downloads the NCBI FTP compound extras
(https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/: CID-Synonym-filtered.gz, CID-Mass.gz,
CID-MeSH; ~2.4 GB), cuts the subset and deletes the full files:

| file | holds | size |
|---|---|---|
| `compounds.tsv.gz` | cid, formula, molar mass (g/mol, from the formula with IUPAC atomic weights), name | ~5 MB |
| `synonyms.tsv.gz` | cid, synonym (≤ 25 per compound; all for the KB drugs) | ~30 MB |
| `pubchem.sqlite` | the index the pipeline queries (gitignored, rebuilt by `--build`) | ~0.3 GB |

Kept: the KB drugs' own CIDs, every compound with a MeSH entry, compounds named after a
distinctive KB drug name (in ≤ 300 synonyms — 'ethanol' or 'acetic acid' are drug names too),
and compounds named exactly like a metabolite a paper screen or a DrugBank metabolism reaction
names. Note: CID-Mass carries the monoisotopic/exact mass, not the molar mass; the molar mass
is computed from the formula. PubChem data is public domain.
