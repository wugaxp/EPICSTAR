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
