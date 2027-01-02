# MoS2 q-grid Q2D mobility comparison

This note records the local MoS2 benchmark for the no-Wannier Q2D path
described in [VALIDATION_AND_ROADMAP.md](VALIDATION_AND_ROADMAP.md) §5.
The calculation is a local QE8/PBE, non-SOC, Gamma-phonon benchmark; it is
not a converged production calculation.

## 1. Local QE data

Monolayer MoS2 primitive cell (3 atoms, `ibrav=4`, `celldm(1)=6.02019`,
`celldm(3)=5.33626`, `ecutwfc=25 Ry`, `assume_isolated='2D'`, 24 bands):

- slab area: `8.789280 Ang^2`;
- effective slab height: `16.999976 Ang`;
- `tr(alpha2D)`: `16.277436 Ang`;
- Gamma phonon modes (9): one small acoustic mode and optical branches
  `300.03, 300.03, 415.22, 468.94, 468.94, 524.40 cm^-1`;
- QE `ph.x` produced `mos2.dyn1.xml` and `mos2.epa.k`.

The wavefunction M/S extraction is the existing no-Wannier sidecar:

```bash
python scripts/q2d_dipolar.py --export-ms mos2.q2d.ms \
    --save mos2.save --dyn mos2.dyn1.xml \
    --q-mesh 6 6 --bands 13 --gmax 0
```

(`--bands 13` is zero-based; it is the 14th QE band, the lowest conduction
band of this 26-electron cell.)  The exporter computes atom-resolved
`M_{kappa mn}`/`S_{kappa mn}`, the Q2D dipolar vertex, the in-plane
`G_parallel` sum and writes the `|g(k,q)|^2` table consumed by Fortran.

The Fortran path is:

```text
epic.in line 10: <blank or legacy .froh.q2d>
epic.in line 11: mos2.q2d.ms
epic.x -> mos2.epic.q2d
tau.epic.x reads mos2.epic.q2d and adds the rate to invtau
```

`q2d_keldysh_mod.f90` performs the periodic-k/q Keldysh sum in Fortran (the
optional 11th `epic.in` line).  The q2d-only comparison below used a zero
`epic.g2` body to isolate this channel from the separate Gamma-only DFPT
EPA term; `tau.epic.x` still read the same energy grid and transport files.

## 2. Q2D-only mobility versus q mesh

Common settings: 12x12x1 full k NSCF/transport grid (144 k points),
300 K, 0.01 eV energy broadening, `gmax=0`, non-SOC PBE, Gamma phonons.
Values are at the first conduction chemical-potential sample (`mu=-4.30 eV`,
sheet density about `1.4e12 cm^-2`):

| q mesh | `nq` (nonzero q) | q2d-only mobility (m^2/Vs) | (cm^2/Vs) | relative to literature 410 |
|---|---:|---:|---:|---:|
| 4x4 | 15 | `2.541E+01` | `2.541E+04` | 62x |
| 6x6 | 35 | `2.230E-01` | `2.23E+03` | 5.4x |
| 12x12 | 143 | `6.740E-02` | `6.74E+02` | 1.6x |

The trend is monotonic as the nonzero q grid is refined; the 12x12 result
is already within a factor 1.6 of the commonly quoted `~410 cm^2/Vs`
first-principles value and a factor 3 of the `221 cm^2/Vs` value from a
recent unified 2D transport calculation.  It is still not converged: the
small-q part of the 2D Keldysh integral is sampled sparsely, and q=0 is
excluded because the dipolar vertex vanishes there in the present
implementation.

## 3. Comparison with published values

| Source | MoS2 electron mobility at 300 K |
|---|---:|
| Present local Q2D-only benchmark, 12x12 q mesh | `~674 cm^2/Vs` |
| Present local Q2D-only benchmark, 6x6 q mesh | `~2230 cm^2/Vs` |
| First-principles (PRB 85, 115317 (2012)) | `~410 cm^2/Vs` |
| Unified 2D transport calculation (arXiv:2312.00577) | `~221 cm^2/Vs` |
| Single-layer MoS2 transport experiment (Nat. Nanotechnol. 6, 147 (2011)) | `~200 cm^2/Vs` |

The local 12x12 value is higher than the published intrinsic phonon-limited
values, as expected for a coarse q grid with only Gamma phonons, no SOC, no
full 2D DFPT long-range subtraction, and an unscreened substrate-free model
(other than the Keldysh `alpha2D` denominator).  It should be treated as a
**convergence and implementation benchmark**, not a production prediction.
The older 2x2 Gamma-EPA+q2d run gave `~6.5 cm^2/Vs`, but that run is
under-converged in the opposite direction (only one q=0 EPA block), so it is
not a valid absolute comparison.

## 4. Limitations and reproducibility

- The M/S wavefunction FFT and Q2D vertex are still extracted by
  `scripts/q2d_dipolar.py`; Fortran `epic.x`/`tau.epic.x` consume the
  exported `|g(k,q)|^2` table and perform the q-grid Keldysh sum.
- The profile is PBE, non-SOC, Gamma phonon only, one conduction band and
  `gmax=0`.  A production comparison needs SOC, full q DFPT, and a converged
  k/q mesh.
- The Fortran kernel is regression-tested independently by
  `scripts/validate_q2d_fortran.py`; the periodic-q Keldysh implementation
  matches the independent Python evaluation to `1.27e-9` relative.
