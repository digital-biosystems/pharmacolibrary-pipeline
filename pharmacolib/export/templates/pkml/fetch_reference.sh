#!/usr/bin/env bash
# Download the Open Systems Pharmacology reference .pkml files that REFERENCE.md annotates.
#
# They are NOT vendored into this repo: MoBi / OSPSuite.Core / OSPSuite-R are GPLv2
# (plus clarifying addendum) and this repo carries no license file yet, so redistributing
# their data files is a decision that has not been made. Fetch them locally instead.
#
# Usage: scripts-style, from the repo root
#   bash pharmacolib/export/templates/pkml/fetch_reference.sh [dest_dir]
# Default dest: pharmacolib/export/templates/pkml/_osp_reference/ (gitignored).
set -euo pipefail

dest="${1:-$(dirname "$0")/_osp_reference}"
mkdir -p "$dest"

RAW=https://raw.githubusercontent.com/Open-Systems-Pharmacology

get() {  # get <url-path> <out-name>
  local url="$RAW/$1" out="$dest/$2"
  printf '%-34s ' "$2"
  curl -sSL -o "$out" "$url"
  printf '%8d B\n' "$(stat -c %s "$out")"
}

# minimal MoBi simulations — the structural skeletons
get "OSPSuite.ReportingEngine/develop/tests/data/input-data/simpleMobiEventSim.pkml" eventSim.pkml
get "OSPSuite-R/develop/inst/extdata/simple.pkml"                                    simple.pkml
get "OSPSuite-R/develop/tests/data/simple_v11.pkml"                                  simple_v11.pkml
# a real PK-Sim 12.2 simulation — the v12 version stamps (7.4 MB, PBPK)
get "OSPSuite-R/v12.4.3/inst/extdata/Aciclovir.pkml"                                 v12_Aciclovir.pkml
# MoBi shipped building blocks — dosing application, molecule, observer, transports
get "MoBi/develop/src/Data/Templates/IV%20Bolus.pkml"                                IVBolus.pkml
get "MoBi/develop/src/Data/Templates/IV%20Bolus%20(mg).pkml"                          IVBolus_mg.pkml
get "MoBi/develop/src/Data/Templates/Standard%20Molecule.pkml"                        StdMolecule.pkml
get "MoBi/develop/src/Data/Templates/Standard%20Observer.pkml"                        StdObserver.pkml
get "MoBi/develop/src/Data/Templates/Standard%20Passive%20Transports.pkml"            StdPassive.pkml
# the fixed, drug-independent calculation-methods blob (93% of every .pkml)
get "MoBi/develop/src/Data/AllCalculationMethods.pkml"                                AllCalculationMethods.pkml

echo "→ $dest"
