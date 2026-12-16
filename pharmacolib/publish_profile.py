"""publish_profile.py — what a build may publish: the PUBLIC site or a LOCAL, unrestricted one.

The pipeline reads inputs whose terms do not allow redistribution, above all DrugBank's full
database (knowledgebase/inputs/drugbank/). Two builds come out of the same knowledge base:

  public  the default. Written to ../pharmacolibrary-docs, the repository that is published.
          Nothing derived from DrugBank's full database is written, and of the paper
          abstracts only those whose licence allows redistribution (ABSTRACT_LICENCES).
          DrugBank's CC0 open data (id, name, synonyms) stays.
  local   everything, for the maintainers' own use. Written to ../pharmacolibrary-docs-local,
          which is never published.

    PHARMACOLIB_PROFILE=local python -m pharmacolib.docs.build_set ...

Each site folder holds a marker file, PROFILE_MARKER, naming its profile, and
paths.docs_dir() refuses to write one profile's build into the other's folder, so a local
build cannot overwrite the published repository by accident.
"""
from __future__ import annotations

import os
from pathlib import Path

PUBLIC, LOCAL = "public", "local"
PROFILES = (PUBLIC, LOCAL)
ENV = "PHARMACOLIB_PROFILE"
PROFILE_MARKER = ".pharmacolib-profile"
PUBLIC_DOCS = "pharmacolibrary-docs"
LOCAL_DOCS = "pharmacolibrary-docs-local"

# Abstract licences (as the literature metadata spells them) that allow the abstract to be
# republished verbatim with attribution. 'unknown', 'none' and 'other-oa' do not: an abstract
# is the publisher's text unless its licence says otherwise.
ABSTRACT_LICENCES = frozenset({
    "cc0", "public-domain", "cc-by", "cc-by-sa", "cc-by-nd",
    "cc-by-nc", "cc-by-nc-sa", "cc-by-nc-nd",
})


def profile() -> str:
    """The active profile, from $PHARMACOLIB_PROFILE (default public). Read on every call, so a
    CLI flag that sets the variable takes effect for the rest of the run."""
    p = (os.environ.get(ENV) or PUBLIC).strip().lower()
    if p not in PROFILES:
        raise ValueError(f"{ENV}={p!r}: expected one of {', '.join(PROFILES)}")
    return p


def set_profile(p: str | None) -> None:
    """Set the profile for this process (a CLI's --profile); None leaves it as it is."""
    if p:
        if p not in PROFILES:
            raise ValueError(f"profile {p!r}: expected one of {', '.join(PROFILES)}")
        os.environ[ENV] = p


def is_public() -> bool:
    return profile() == PUBLIC


def drugbank_allowed() -> bool:
    """May this build write what comes from DrugBank's full database (its prose, actors, ADME
    text, groups, calculated properties, product routes and forms)?"""
    return profile() == LOCAL


def abstract_allowed(licence) -> bool:
    """May this build republish an abstract under this licence?"""
    if not is_public():
        return True
    return str(licence or "").strip().lower() in ABSTRACT_LICENCES


def default_docs_name() -> str:
    return LOCAL_DOCS if profile() == LOCAL else PUBLIC_DOCS


def check_docs_dir(path: Path) -> Path:
    """Refuse a site folder that belongs to the other profile.

    A folder's marker file names its profile. A local build into the published repository
    (by name, or by a marker saying public) is refused, as is a public build into a folder
    marked local. A folder without a marker (a scratch or test tree) is accepted."""
    p = profile()
    path = Path(path)
    marker = path / PROFILE_MARKER
    owner = None
    if marker.is_file():
        owner = marker.read_text(encoding="utf-8").strip().lower() or None
    elif path.name == PUBLIC_DOCS:
        owner = PUBLIC
    if owner and owner != p:
        raise RuntimeError(
            f"{path} is the {owner} site; this build is {p} "
            f"({ENV}={p}). Write a {p} build to ../{default_docs_name()} or set "
            f"PHARMACOLIB_DOCS_DIR to a folder of that profile.")
    return path
