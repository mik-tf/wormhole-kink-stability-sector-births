#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PAPER_DIR="$(cd "$HERE/.." && pwd)"
MODE="${1:-quick}"
OUT_DIR="${2:-$PAPER_DIR/results}"
mkdir -p "$OUT_DIR"

bash "$HERE/run_cert.sh" "$OUT_DIR"

if [ "$MODE" = "all" ]; then
    python3 -B "$HERE/verify_wormhole_kink.py" --out "$OUT_DIR"
fi

echo "PASS: replay ($MODE) complete"
