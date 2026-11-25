"""Initialize a complete site from a pinned Git revision, without a second scaffold.

python -m pharmacolib.docs.init_site /path/to/new-site \
    --source ../pharmacolibrary-docs --ref <commit-or-tag>
"""
import argparse
from pathlib import Path
import subprocess


def initialize(destination: Path, source: str, revision: str) -> str:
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
    print(f"Initialized {destination} at {commit}")
    return commit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--source", default="https://github.com/digital-biosystems/pharmacolibrary-docs.git")
    parser.add_argument("--ref", required=True, help="site commit or tag to check out")
    args = parser.parse_args()
    initialize(args.destination, args.source, args.ref)


if __name__ == "__main__":
    main()
