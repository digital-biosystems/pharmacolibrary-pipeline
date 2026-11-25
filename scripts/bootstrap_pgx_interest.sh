source ~/venv/bin/activate
cd "$(dirname "$0")/.."
echo "Fetching and downloading pgx papers"
drugs=(tolvaptan)
for item in "${drugs[@]}"; do
  echo "$item"
  python -m pharmacolib.literature.fetch_pubmed --drug "$item" --force
  python -m pharmacolib.literature.fetch_pubmed --drug "$item" --pgx --force
  python -m pharmacolib.literature.download     --drug "$item"
done
echo "Done."
