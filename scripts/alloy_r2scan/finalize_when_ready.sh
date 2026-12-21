#!/usr/bin/env bash
set -euo pipefail
ROOT=/home/wug/SiGe_mobility/alloy_r2scan
PROD="$ROOT/production_64"
REPO=/home/wug/epicstar-work/fork
echo "WATCHING $PROD"
while [ ! -f "$PROD/results/x030_summary.json" ]; do sleep 30; done
for c in x000 x010 x020 x030; do
  test -f "$PROD/results/${c}_summary.json"
done
cd "$REPO"
python3 scripts/alloy_r2scan/fit_dv.py \
  --point 0.0 "$PROD/results/x000_summary.json" \
  --point 0.1 "$PROD/results/x010_summary.json" \
  --point 0.2 "$PROD/results/x020_summary.json" \
  --point 0.3 "$PROD/results/x030_summary.json" \
  --key dV_eV --out "$PROD/results/fit_dV_4points.json" > "$PROD/results/fit_dV_4points.log"
echo "FINALIZE_DONE $(date -Is)"
