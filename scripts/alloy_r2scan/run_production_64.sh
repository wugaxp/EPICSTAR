#!/usr/bin/env bash
set -euo pipefail
ROOT=/home/wug/SiGe_mobility/alloy_r2scan
REPO=/home/wug/epicstar-work/fork
PROD="$ROOT/production_64"
LOG="$PROD/run_production.log"
mkdir -p "$PROD/results"

export CUDA_VISIBLE_DEVICES=0,1
export OMP_NUM_THREADS=24
export LD_LIBRARY_PATH=/home/wug/libxc-nvhpc/lib:/opt/intel/oneapi/mkl/latest/lib:${LD_LIBRARY_PATH:-}

log() { echo "[$(date -Is)] $*" | tee -a "$LOG"; }

get_prefix() {
  grep -o "prefix='[^']*'" "$1/pw.in" | head -1 | sed "s/prefix='//; s/'//"
}

run_cell() {
  local comp=$1 cell=$2
  local D="$PROD/$comp/$cell"
  local pref
  pref=$(get_prefix "$D")
  if [ -s "$D/pw.out" ] && grep -q 'JOB DONE' "$D/pw.out"; then
    log "SCF already complete: $comp/$cell"
  else
    rm -rf "$D/tmp"
    log "START SCF $comp/$cell prefix=$pref"
    cd "$D"
    set +e
    /usr/bin/time -f 'WALL=%e' mpirun --oversubscribe -np 2 --bind-to none \
      /home/wug/QE-dm/bin/pw.x -in pw.in > pw.out 2> pw.err
    rc=$?
    set -e
    if [ "$rc" -ne 0 ] || ! grep -q 'JOB DONE' pw.out; then
      log "FAILED SCF $comp/$cell rc=$rc"
      tail -20 pw.out 2>/dev/null | tee -a "$LOG" || true
      strings pw.err 2>/dev/null | tail -10 | tee -a "$LOG" || true
      exit 1
    fi
    log "DONE SCF $comp/$cell $(grep -E 'Sym\. Ops|number of k points|highest occupied|convergence has been achieved|PWSCF' pw.out | tail -5 | tr '\n' ' ')"
  fi
  if [ -s "$D/pp.out" ] && grep -q 'JOB DONE' "$D/pp.out" && \
     grep -q 'plot_num=1,' "$D/pp.in" && [ -f "$D/vtot.cube" ]; then
    log "PP already complete: $comp/$cell"
  else
    cat > "$D/pp.in" <<EOF
&INPUTPP
  prefix='$pref',
  outdir='./tmp',
  plot_num=1,
  filplot='vtot.dat'
/
&PLOT
  iflag=3,
  output_format=6,
  fileout='vtot.cube'
/
EOF
    log "START PP $comp/$cell (plot_num=1 total KS potential)"
    (cd "$D" && export OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=0 && \
      mpirun --oversubscribe -np 1 --bind-to none /home/wug/QE-dm/bin/pp.x -in pp.in > pp.out 2> pp.err)
    if ! grep -q 'JOB DONE' "$D/pp.out" || [ ! -f "$D/vtot.cube" ]; then
      log "FAILED PP $comp/$cell"
      exit 1
    fi
    rm -f "$D/vtot.dat"
    log "DONE PP $comp/$cell"
  fi
}

extract_one() {
  local comp=$1 label=$2
  local D="$PROD/$comp/defect_$label"
  local H="$PROD/$comp/host"
  local pref dpref
  pref=$(get_prefix "$H")
  dpref=$(get_prefix "$D")
  (cd "$REPO" && python3 scripts/alloy_r2scan/extract_dv.py \
    --host-dir "$H" --host-prefix "$pref" \
    --defect-dir "$D" --defect-prefix "$dpref" \
    --host-cube "$H/vtot.cube" --defect-cube "$D/vtot.cube" \
    --natoms 64 --radii-angstrom 3.5,4.0,4.5,5.0 \
    --out "$PROD/results/${comp}_${label}.json" > /dev/null)
}

extract_composition() {
  local comp=$1
  log "START extraction $comp"
  extract_one "$comp" ge
  if [ -d "$PROD/$comp/defect_si" ]; then
    extract_one "$comp" si
  fi
  python3 - "$PROD" "$comp" <<'PY' | tee -a "$LOG"
import json, sys, os
prod, comp = sys.argv[1], sys.argv[2]
base = os.path.join(prod, "results", comp + "_ge.json")
ge = json.load(open(base))
si_path = os.path.join(prod, "results", comp + "_si.json")
si = json.load(open(si_path)) if os.path.exists(si_path) else None
out = {
    "composition": comp,
    "dV_Ge_eV": ge["dV_gamma_ev"],
    "dV_Si_eV": si["dV_gamma_ev"] if si else None,
    "dV_eV": ge["dV_gamma_ev"] - si["dV_gamma_ev"] if si else ge["dV_gamma_ev"],
    "dV_Ge_radii": ge["far_field"],
    "dV_Si_radii": si["far_field"] if si else None,
    "raw_Ge": ge["dE_raw_gamma_ev"],
    "raw_Si": si["dE_raw_gamma_ev"] if si else None,
}
json.dump(out, open(os.path.join(prod, "results", comp + "_summary.json"), "w"), indent=2)
print("SUMMARY", comp, "dV_Ge", out["dV_Ge_eV"], "dV_Si", out["dV_Si_eV"], "dV", out["dV_eV"])
PY
  # Compress the total-potential cubes after extraction to keep /home small.
  for f in "$PROD/$comp"/*/vtot.cube; do
    [ -f "$f" ] && gzip -f "$f"
  done
  log "DONE extraction $comp"
}

# x=0: host + Ge defect only.
for cell in host defect_ge; do run_cell x000 "$cell"; done
extract_composition x000
# x=0.1, 0.2, 0.3: host + Ge and Si defects.
for comp in x010 x020 x030; do
  for cell in host defect_ge defect_si; do run_cell "$comp" "$cell"; done
  extract_composition "$comp"
done
log "ALL PRODUCTION CELLS COMPLETE"
