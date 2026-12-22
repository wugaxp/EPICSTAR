# Examples

- `Si/`: non-polar silicon workflow and reference input files.  The
  BoltzTraP directory contains both the default Gaussian `epic.in` and the
  optional linear-tetrahedron `epic.tetra.in` (line 8 `tetrahedron`; line 7
  must remain blank when no external eigenvalue file is used).
- `GaAs/`: polar gallium-arsenide workflow including `frohlich.x`, with the
  same Gaussian and tetrahedron `epic` inputs.
- `Si.benchmark.tar.gz`, `GaAs.benchmark.tar.gz`: upstream reference
  outputs for comparison.
- `script/qe2boltz-epic.py`: copy of the QE-to-BoltzTraP/EPIC STAR converter
  (kept byte-identical to `src/qe2boltz-epic.py`).

## Running the example drivers

The example `test.sh` scripts use environment variables instead of hardcoded
paths:

```bash
export QE_BIN=/path/to/QE-dm/bin
export BOLTZ_BIN=/path/to/boltztrap-1.2.5/src
export SCRIPT_BIN=/path/to/EPICSTAR/examples/script
export MPIRUN=mpirun       # or the NVIDIA MPI launcher on this machine
export NP=2
export OMP_NUM_THREADS=1   # pw.x/ph.x ranks
export EPIC_THREADS=44     # OpenMP threads for epic.x (default: nproc)
./examples/Si/test.sh
```

Set `CUDA_VISIBLE_DEVICES` (and any MPIIO/GPU binding variables required by
your launcher) before running when the QE binaries are GPU-enabled. The
example inputs use small/demonstration grids; they are intended to verify the
workflow and are **not** converged production settings. Real production
calculations require k/q-mesh, empty-band, smearing, and transport-grid
convergence tests.

The `Si/boltztrap` and `GaAs/boltztrap` directories also contain
`epic.tetra.in`, which selects linear tetrahedron integration on input line 8
(with a blank line 7).  Use it in place of `epic.in` for the `epic.x` step;
the output format and the remaining workflow are unchanged.  Compare the
Gaussian and tetrahedron results on the same k mesh, especially near band
edges (see `docs/AUDIT.md` and `docs/WORKFLOW.md`).

`examples/Si/boltztrap/tau.alloy.in` demonstrates the optional
Murphy-Armando/Fahy (`eph-alloy`) transport mode with the relaxed r2SCAN
hole parameter set (`0.05 r2scan-raw`).  Omit the second token (or use
`published`) to reproduce the original PRB 75/PRL 97 parameters.  Its
`x_Ge=0.05` value is a syntax/model example on the Si benchmark data, not a
converged SiGe VCA production result; use the composition-specific VCA
structure/volume and `x_Ge` for actual Si1-xGex calculations.  The alloy rate
table is written to `prefix.invtau_alloy.dat` (see `docs/WORKFLOW.md` and
`docs/ALLOY_R2SCAN_SUPERCELL.md` for the model, labels, and limits).

## Benchmark reference files

The benchmark archives were produced with the original upstream QE 6.3
code. They are useful for qualitative regression checks, but the corrected
fork intentionally reports:

- positive `n_h` and positive hole mobility (the upstream code used signed
  negative hole density);
- Seebeck coefficients with the paper Eq. (14) sign (n-type negative, p-type
  positive), while `PF` and `kappa` are unchanged by that sign convention;
- total combined carrier density `n_e+n_h` and a correspondingly defined
  combined mobility;
- corrected near-band-edge energy-table indexing and Brooks-Herring impurity
  screening, which slightly changes impurity-limited mobilities and rates.

See [`../docs/AUDIT.md`](../docs/AUDIT.md) for the complete list and the
validation evidence.
