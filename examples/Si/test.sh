#!/usr/bin/env bash
# Generic EPIC STAR Si example driver (QE8 dm-qe or QE6.3 compatible).
#
# Usage:
#   QE_BIN=/path/to/QE-dm/bin BOLTZ_BIN=/path/to/boltztrap/src \
#   SCRIPT_BIN=/path/to/EPICSTAR/examples/script ./test.sh
#
# Optional environment variables:
#   MPIRUN, NP, OMP_NUM_THREADS, CUDA_VISIBLE_DEVICES,
#   EPIC_THREADS (OpenMP threads for epic.x and tau.epic.x; default nproc)
#
# The small input grids are demonstration/test settings, not production
# converged parameters. See ../../docs/WORKFLOW.md before increasing grids.
set -euo pipefail

QE_BIN="${QE_BIN:-/home/wug/QE-dm/bin}"
BOLTZ_BIN="${BOLTZ_BIN:-/path/to/boltztrap-1.2.5/src}"
SCRIPT_BIN="${SCRIPT_BIN:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../script" && pwd)}"
MPIRUN="${MPIRUN:-mpirun}"
NP="${NP:-2}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

run_mpi() {
  "$MPIRUN" -np "$NP" "$@"
}

# Step 1: SCF
cd "$SCRIPT_DIR/phonon"
run_mpi "$QE_BIN/pw.x" -in scf.in > scf.out 2> test.err

# Step 2: DFPT for dV_scf
run_mpi "$QE_BIN/ph.x" -in ph.in > ph.out 2>> test.err

# Step 3: rerun SCF to include empty bands
run_mpi "$QE_BIN/pw.x" -in scf.elph.in > scf.elph.out 2>> test.err

# Step 4: rerun ph.x to compute el-ph matrix elements (Si.epa.k)
run_mpi "$QE_BIN/ph.x" -in ph.elph.in > ph.elph.out 2>> test.err
cd "$SCRIPT_DIR"

# Step 5.1: NSCF on the dense transport grid
cd "$SCRIPT_DIR/boltztrap"
run_mpi "$QE_BIN/pw.x" -in scf.in > scf.out 2>> test.err
run_mpi "$QE_BIN/pw.x" -in nscf.in > nscf.out 2>> test.err

# Step 5.2: generate BoltzTraP input
"$SCRIPT_BIN/qe2boltz-epic.py" Si nscf.out

# Step 6: run modified BoltzTraP
cd "$SCRIPT_DIR/boltztrap/Si-boltz"
"$BOLTZ_BIN/BoltzTraP" BoltzTraP.def

# Step 7.1: link files needed by epic.x/tau.epic.x
cd "$SCRIPT_DIR/boltztrap"
ln -fs ../phonon/Si.epa.k ./Si.epa.k
ln -fs ./Si-boltz/Si.curv     ./Si.curv
ln -fs ./Si-boltz/Si.sigxx    ./Si.sigxx
ln -fs ./Si-boltz/Si.transdos ./Si.transdos

# Step 7.2: generalized Eliashberg function
OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" \
  OMP_NUM_THREADS="${EPIC_THREADS:-$(nproc)}" "$QE_BIN/epic.x" < epic.in > epic.out 2>> test.err

# Step 8: transport properties
OMP_NUM_THREADS="${EPIC_THREADS:-$(nproc)}" "$QE_BIN/tau.epic.x" < tau.in > tau.out 2>> test.err

# Optional fixed-carrier-density run:
# OMP_NUM_THREADS="${EPIC_THREADS:-$(nproc)}" "$QE_BIN/tau.epic.x" < tau.fixed_doping.in > tau.fixed_doping.out 2>> test.err
