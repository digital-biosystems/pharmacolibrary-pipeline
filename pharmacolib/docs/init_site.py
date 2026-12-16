"""Initialize a complete site from a pinned Git revision, without a second scaffold.

python -m pharmacolib.docs.init_site /path/to/new-site \
    --source ../pharmacolibrary-docs --ref <commit-or-tag>

The local, unpublished site (pharmacolib.publish_profile) is made the same way:

python -m pharmacolib.docs.init_site ../pharmacolibrary-docs-local \
    --source ../pharmacolibrary-docs --ref HEAD --profile local

A local site is marked as such (.pharmacolib-profile), so a public build refuses to write
into it and a local build refuses the public repository. It has no remote and a pre-push hook
that refuses every push: it holds content that may not be redistributed.
"""
import argparse
from pathlib import Path
import subprocess


_NO_PUSH = """#!/bin/sh
echo "This is the LOCAL Pharmacolibrary site (pharmacolib.publish_profile): it holds content" >&2
echo "that may not be redistributed, so it is never pushed. Publish the public build instead." >&2
exit 1
"""


def initialize(destination: Path, source: str, revision: str, profile: str = "public") -> str:
    if destination.exists():
        raise ValueError(f"Destination already exists: {destination}")
    subprocess.run(["git", "clone", "--no-hardlinks", "--no-checkout", "--", source,
                    str(destination)], check=True)
    commit = subprocess.check_output(
        ["git", "rev-parse", "--verify", "--end-of-options", revision + "^{commit}"],
        cwd=destination, text=True).strip()
    subprocess.run(["git", "checkout", "--detach", commit], cwd=destination, check=True)
    if not (destination / "index.html").is_file():
        raise ValueError("Selected revision is not a site checkout (index.html is missing)")
    from pharmacolib import publish_profile as pp
    (destination / pp.PROFILE_MARKER).write_text(profile + "\n", encoding="utf-8")
    if profile == pp.LOCAL:
        subprocess.run(["git", "remote", "remove", "origin"], cwd=destination, check=True)
        hook = destination / ".git" / "hooks" / "pre-push"
        hook.write_text(_NO_PUSH, encoding="utf-8")
        hook.chmod(0o755)
    print(f"Initialized {destination} at {commit} ({profile} site)")
    return commit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--source", default="https://github.com/digital-biosystems/pharmacolibrary-docs.git")
    parser.add_argument("--ref", required=True, help="site commit or tag to check out")
    parser.add_argument("--profile", choices=("public", "local"), default="public",
                        help="publish profile of the new site (default public); a local site "
                             "has no remote and refuses pushes")
    args = parser.parse_args()
    initialize(args.destination, args.source, args.ref, args.profile)


if __name__ == "__main__":
    main()
