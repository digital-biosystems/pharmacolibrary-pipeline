cd "$(dirname "$0")/.."
python -m pharmacolib.literature.fetch_pubmed --retry-empty --source atc --start-from ergotamine
