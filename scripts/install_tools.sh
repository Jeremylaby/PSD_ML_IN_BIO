#!/usr/bin/env bash
# Install the structure evaluation tools.
#
# Usage:
#   scripts/install_tools.sh
#
# - TMscore (Zhang lab, C++ version) is compiled into tools/bin/TMscore.
# - OpenStructure is used through its official Docker image (no native build).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BIN="$ROOT/tools/bin"
TMSCORE_URL="https://zhanggroup.org/TM-score/TMscore.cpp"
OST_IMAGE="registry.scicore.unibas.ch/schwede/openstructure:latest"

mkdir -p "$BIN"
if [[ ! -x "$BIN/TMscore" ]]; then
    echo "Compiling TMscore from $TMSCORE_URL"
    curl -sfL -o "$BIN/TMscore.cpp" "$TMSCORE_URL"
    g++ -O3 -ffast-math -lm -o "$BIN/TMscore" "$BIN/TMscore.cpp"
    rm "$BIN/TMscore.cpp"
fi
echo "TMscore: $BIN/TMscore"

if command -v docker >/dev/null; then
    docker pull "$OST_IMAGE"
    echo "OpenStructure: $(docker run --rm "$OST_IMAGE" --version 2>/dev/null || echo "$OST_IMAGE")"
else
    echo "Docker not found - install Docker to compute lDDT with OpenStructure" >&2
    exit 1
fi
