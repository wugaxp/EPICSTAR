# MoS2 q-grid Q2D mobility comparison

This note records the local MoS2 benchmark for the no-Wannier Q2D path
described in [VALIDATION_AND_ROADMAP.md](VALIDATION_AND_ROADMAP.md) §5.
The calculation is a local QE8/PBE, non-SOC, Gamma-phonon benchmark; it is
not a converged production calculation.

## 1. Local QE data

Monolayer MoS2 primitive cell (3 atoms, `ibrav=4`, `celldm(1)=6.02019`,
`celldm(3)=5.33626`, `ecutwfc=25 Ry`, `assume_isolated='2D'`, 24 bands,
26 electrons):

- slab area: `8.789280 Ang^2`;
- effective slab height: `16.999976 Ang`;
- QE `ph.x` produced `mos2.dyn.xml` and `mos2.epa.k`;
- the 12x12x1 full-k NSCF save contains 144 k points and 144 `wfc*.dat`
  files (FFT grid `20 x 20 x 108`).

The direct Fortran path uses `q2d_wfc_mod.f90`.  `epic.x` reads the QE save
wavefunctions and `dyn.xml`, performs the FFT and the atom-resolved
\(M_{\kappa mn}(k,Q)\)/\(S_{\kappa mn}(k,Q)\) overlaps, sums the Q2D vertex
over in-plane \(G_\parallel\), and writes the periodic q-grid
\(|g(k,q)|^2\) table internally.  No Python-generated table is required in
this path.

```text
epic.in line 11: <blank; old optional M/S table>
epic.in line 12: mos2.q2d.in

mos2.q2d.in:
  save_dir = /path/to/mos2.save
  dyn_file = /path/to/mos2.dyn.xml
  q_mesh = 12 12
  bands = 14 14          # 1-based QE band indices
  gmax = 0
  temperature = 300.0
  sigma_eV = 0.01
```

`epic.x` writes `mos2.epic.q2d`; `tau.epic.x` reads it automatically and
adds its energy-resolved rate to `invtau`.  The temporary M/S table
(`mos2.epic.q2d.ms`) is deleted by `epic.x` after the Keldysh transform.
The old Python exporter remains available for cross-validation and legacy
workflows:

```bash
python scripts/q2d_dipolar.py --export-ms mos2.q2d.ms \
    --save mos2.save --dyn mos2.dyn1.xml \
    --q-mesh 6 6 --bands 13 --gmax 0
```

(`--bands 13` is zero-based; it is the 14th QE band, the lowest conduction
band of this 26-electron cell.)

## 2. Direct Fortran M/S validation

On the 12x12x1 full-k MoS2 save, the Fortran direct table and the independent
Python `q2d_dipolar.py --export-ms` table agree at q=4x4 to:

- `max |Delta g^2| / max(g^2) = 6.3e-14` (all 144 k, 15 q, 9 modes);
- k-point coordinates agree to `5e-13`, q points and `k+q` maps exactly;
- alpha tensor agrees to `3.5e-12` bohr.

The q=6 and q=12 direct Fortran tables have `max |g^2| = 3.90e-5 eV^2` and
`2.80e-4 eV^2`, respectively.  The direct k-grid Keldysh kernel has already
been independently validated against a Python reference at `1.27e-9`
relative (`scripts/validate_q2d_fortran.py`).

## 3. Mobility comparison

Common settings: 12x12x1 full k NSCF/transport grid (144 k points), 300 K,
0.01 eV energy broadening, `gmax=0`, non-SOC PBE, Gamma phonons.  Values are
at the first conduction chemical-potential sample (`mu = -4.30 eV`, electron
density about `1.5e25 m^-3`, sheet density about `1.4e12 cm^-2`).

Two direct Fortran calculations are reported:

1. **Q2D-only:** `epic.g2` body zeroed; only the direct Fortran M/S -> q-grid
   Keldysh rate is retained.  This is a long-wavelength dipolar-only test,
   not a complete MoS2 mobility.
2. **Gamma-EPA + Q2D:** the full local EPIC STAR calculation (nonzero
   Gamma-point DFPT EPA tensor from `mos2.epa.k` plus the direct Q2D
   q-grid rate).

| q mesh | nq | Q2D-only mobility (m^2/Vs) | Q2D-only (cm^2/Vs) | Gamma-EPA+Q2D (m^2/Vs) | Gamma-EPA+Q2D (cm^2/Vs) |
|---|---:|---:|---:|---:|---:|
| 4x4 | 15 | `1.661E+03` | `1.66E+07` | `2.372E-01` | `2.37E+03` |
| 6x6 | 35 | `1.352E+02` | `1.35E+06` | `2.335E-01` | `2.33E+03` |
| 12x12 | 143 | `4.668E+01` | `4.67E+05` | `2.259E-01` | `2.26E+03` |

The Q2D-only rate is small and strongly q-grid dependent because it contains
only the long-wavelength dipolar channel and excludes the short-range DFPT
phonon coupling; its absolute mobility is not the MoS2 total mobility.
The Gamma-EPA+q2d result is stable at about `2.3e3 cm^2/Vs` for q4-q12,
still about 5.5x above the ~410 cm^2/Vs first-principles literature value.
This residual is expected: the benchmark uses only Gamma phonons with a
PBE 25 Ry cutoff, no SOC, no full q-dispersion DFPT, and one conduction band.

| Source | MoS2 electron mobility at 300 K |
|---|---:|
| Present local Gamma-EPA+Q2D, 12x12 q (direct Fortran) | `~2260 cm^2/Vs` |
| Present local Q2D-only, 12x12 q (direct Fortran) | `~4.7e5 cm^2/Vs` (dipolar-only; not total) |
| First-principles (PRB 85, 115317 (2012)) | `~410 cm^2/Vs` |
| Unified 2D transport calculation (arXiv:2312.00577) | `~221 cm^2/Vs` |
| Single-layer MoS2 transport experiment (Nat. Nanotechnol. 6, 147 (2011)) | `~200 cm^2/Vs` |

The earlier sidecar-only numbers in an older revision of this note
(`~674 cm^2/Vs` at q12) were not reproduced by the direct Fortran
wavefunction path and should not be used as production references.  The
direct Fortran table is reproduced exactly by the independent Python
exporter, so the present q4/q6/q12 table is the traceable local benchmark.
The q2d-only values also show why a long-wavelength-only benchmark is not a
substitute for full DFPT short-range electron-phonon coupling.

## 4. Limitations and reproducibility

- The wavefunction FFT, M/S overlaps and the q-grid Keldysh sum are now both
  in Fortran (`q2d_wfc_mod.f90` + `q2d_keldysh_mod.f90`), called by `epic.x`.
  `tau.epic.x` consumes the resulting `prefix.epic.q2d`; no Python table is
  required for production.
- The profile is PBE, non-SOC, Gamma phonon only, one conduction band and
  `gmax=0`.  A production comparison needs SOC, full q DFPT, and a converged
  k/q mesh.
- The direct Fortran table for q4 reproduces the independent Python
  `q2d_dipolar.py` table to `6.3e-14` relative; the Fortran Keldysh kernel
  is regression-tested independently by `scripts/validate_q2d_fortran.py`
  (`1.27e-9` relative).

## 5. Rebuilt benchmark and convergence tests (2027-01-02)

The original local input had a non-2H S-site arrangement and the Gamma-only
`MoS2.epa.k` produced a zero short-range `epic.g2` in the direct q-grid path.
The benchmark was therefore rebuilt with the QE 2D MoS2 test geometry:

- Mo `(1/3, 2/3, 0)`, S `(2/3, 1/3, ±0.091944235)`, `ibrav=4`, `celldm(1)=6.02019`,
  `celldm(3)=5.33626`, `ecutwfc=25 Ry`, `assume_isolated='2D'`;
- SCF gap `1.706 eV`; VBM `-5.9713 eV`; CBM `-4.2659 eV` at K;
- 12x12x1 full-k NSCF (`nosym`, `noinv`), 144 k, 24 bands;
- 2x2x1 DFPT phonons and 2x2x1 EPA (`MoS2.epa.k`, 4 q points), so the
  short-range `epic.g2` is nonzero;
- direct Fortran Q2D wavefunction M/S and q-grid Keldysh, and direct Onsager
  transport spectra (`qe2boltz-epic.py --onsager`).

The old section-3 `Gamma-EPA+Q2D` numbers are superseded for the rebuilt
geometry and should not be used as a production MoS2 mobility.

### Q2D q-grid convergence

Fixed `k=12x12`, electron Gaussian width `0.02 eV`, Q2D `sigma_eV=0.01 eV`,
short-range EPA `q=2x2`; mobility at `mu=-4.30 eV` (`n=1.505e26 m^-3`):

| Q2D q mesh | mob_xx (m^2/Vs) | mob_yy (m^2/Vs) | mob_xx (cm^2/Vs) |
|---:|---:|---:|---:|
| 4x4 | `0.08447` | `0.08391` | `844.7` |
| 6x6 | `0.08371` | `0.08306` | `837.1` |
| 8x8 | `0.08212` | `0.08128` | `821.2` |
| 12x12 | `0.08103` | `0.08006` | `810.3` |

`q=8 -> q=12` changes the mobility by about `1.3 %`; the remaining drift is
consistent with the long-range Q2D dipole kernel and the finite Q2D q mesh.

### k-grid check

Fixed Q2D `q=12x12`, short-range EPA `q=2x2`, electron width `0.02 eV`;
`mu=-4.30 eV`:

| k mesh | mob_xx (m^2/Vs) | mob_yy (m^2/Vs) | mob_xx (cm^2/Vs) |
|---:|---:|---:|---:|
| 12x12 | `0.08103` | `0.08006` | `810.3` |
| 18x18 | `0.1285` | `0.1303` | `1285` |
| 24x24 | `0.1107` | `0.09499` | `1107` |

The k-grid check is **not converged**: 18x18 and 24x24 differ by about 20 % and
the 24x24 tensor is anisotropic by about 15 %. This is not a converged
production k mesh; the short-range EPA and transport spectral grid must be
refined together (or the tetrahedron/optimized-tetrahedron path used with a
matching uniform grid).

### Broadening check

Fixed Q2D `q=12x12`, k=12x12, `mu=-4.30 eV`; the electron Gaussian width
(line 6 of `epic.in`) and Q2D `sigma_eV` were varied together:

| width (eV) | mob_xx (m^2/Vs) | mob_yy (m^2/Vs) |
|---:|---:|---:|
| 0.01 | `0.1176` | `0.1100` |
| 0.02 | `0.0820` | `0.0811` |
| 0.04 | `0.01326` | `0.01271` |

The mobility is strongly width-dependent on the present coarse short-range
q and k grids. A converged MoS2 mobility therefore cannot be quoted from this
benchmark yet; the best traceable central value at the baseline
(`k=12x12`, Q2D `q=12x12`, width `0.02 eV`) is about
`0.081 m^2/Vs = 810 cm^2/Vs` at `mu=-4.30 eV` (about `890 cm^2/Vs` at
`mu=-4.50 eV`), still about a factor 2-4 above the `200-410 cm^2/Vs`
literature range. The remaining discrepancy and spread are dominated by the
coarse 2x2 short-range DFPT q grid and the non-converged k/broadening
sampling, not by the Fortran Q2D M/S implementation (which was independently
validated to `6.3e-14` relative on the M/S table and `1.27e-9` on the Keldysh
kernel).

### Reproducibility notes

- The local `ph.x` used for the 2x2 EPA run was the patched DM-QE binary;
  the temporary debug edits used during the run were removed and `ph.x` was
  rebuilt before finishing.
- The local work directory is `/home/wug/Work/epicstar_q2d_mos2_conv`; large
  wavefunction/EPA intermediates were removed after the run. Mobility tables,
  input files, and `results/summary.csv` are retained under `results/`, and
  the summary convergence tables are recorded here.
