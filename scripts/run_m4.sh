#!/usr/bin/env bash
# Meeting 4: evaluate the random predictor and the control predictions on the test split.
#
# Usage:
#   scripts/run_m4.sh            # needs data/protein_data/test (dvc pull or download_structures.py test)
#
# Steps:
#   1. reference chains      data/chains/test/<ID>.pdb
#   2. random predictor      outputs/m4/random_models/<ID>.pdb  (seed 0)
#   3. control predictions   outputs/m4/controls/{noise,rigid}_<sigma>/<ID>.pdb
#   4. evaluation            results/m4/<method>.csv (+ _details.csv, .json)
#   5. figures               docs/figures/m4_*.png
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
SIGMAS=(0 1 2 4 8)
RIGID_SIGMAS=(0 1)

[[ -x tools/bin/TMscore ]] || scripts/install_tools.sh

uv run python utils/extract_chains.py test
uv run python -m predictor.predict data/fasta/test.fasta --seed 0 -o outputs/m4/random.pdb
uv run python -m evaluation.controls data/chains/test outputs/m4/controls --sigmas "${SIGMAS[@]}"
uv run python -m evaluation.controls data/chains/test outputs/m4/controls --sigmas "${RIGID_SIGMAS[@]}" --rigid

uv run python -m evaluation.evaluate outputs/m4/random_models data/chains/test -o results/m4/random.csv
for control in "${SIGMAS[@]/#/noise_}" "${RIGID_SIGMAS[@]/#/rigid_}"; do
    uv run python -m evaluation.evaluate "outputs/m4/controls/$control" data/chains/test \
        -o "results/m4/$control.csv"
done
cp data/chains/test/chains.tsv results/m4/test_chains.tsv   # pokrycie strukturą, potrzebne do wykresów
uv run python scripts/plot_m4.py
