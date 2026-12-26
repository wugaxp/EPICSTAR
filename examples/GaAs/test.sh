#!/usr/bin/env bash
# Generic EPIC STAR GaAs (polar) example driver.
#
# Usage:
#   QE_BIN=/path/to/QE-dm/bin BOLTZ_BIN=/path/to/boltztrap/src \
#   SCRIPT_BIN=/path/to/EPICSTAR/examples/script ./test.sh
#
# The small input grids are demonstration/test settings; see
# ../../docs/WORKFLOW.md for production convergence and polar/Frohlich notes.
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

# Step 2: DFPT for dV_scf and dielectric/Born data
run_mpi "$QE_BIN/ph.x" -in ph.in > ph.out 2>> test.err

# Step 2.1: optional polar Frohlich coupling strength (OpenMP angular samples)
OMP_NUM_THREADS="${EPIC_THREADS:-$(nproc)}" "$QE_BIN/frohlich.x" -in froh.in > froh.out 2>> test.err

# Step 3: rerun SCF with empty bands
run_mpi "$QE_BIN/pw.x" -in scf.elph.in > scf.elph.out 2>> test.err

# Step 4: rerun ph.x for EPA matrix elements (GaAs.epa.k)
run_mpi "$QE_BIN/ph.x" -in ph.elph.in > ph.elph.out 2>> test.err
cd "$SCRIPT_DIR"

# Step 5.1: NSCF on the dense transport grid
cd "$SCRIPT_DIR/boltztrap"
run_mpi "$QE_BIN/pw.x" -in scf.in > scf.out 2>> test.err
run_mpi "$QE_BIN/pw.x" -in nscf.in > nscf.out 2>> test.err

# Step 5.2: generate BoltzTraP input
"$SCRIPT_BIN/qe2boltz-epic.py" GaAs nscf.out

# Step 6: run modified BoltzTraP
cd "$SCRIPT_DIR/boltztrap/GaAs-boltz"
"$BOLTZ_BIN/BoltzTraP" BoltzTraP.def

# Step 7.1: link files needed by epic.x/tau.epic.x
cd "$SCRIPT_DIR/boltztrap"
ln -fs ../phonon/GaAs.epa.k ./GaAs.epa.k
ln -fs ../phonon/GaAs.dyn1.froh ./GaAs.dyn1.froh
ln -fs ./GaAs-boltz/GaAs.curv     ./GaAs.curv
ln -fs ./GaAs-boltz/GaAs.sigxx    ./GaAs.sigxx
ln -fs ./GaAs-boltz/GaAs.transdos ./GaAs.transdos

# Step 7.2: generalized Eliashberg function
# epic.x is one process by default; OpenMP + BLAS are enabled below.
OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" \
  OMP_NUM_THREADS="${EPIC_THREADS:-$(nproc)}" "$QE_BIN/epic.x" < epic.in > epic.out 2>> test.err

# Step 8: transport properties including the polar correction
OMP_NUM_THREADS="${EPIC_THREADS:-$(nproc)}" "$QE_BIN/tau.epic.x" < tau.in > tau.out 2>> test.err
