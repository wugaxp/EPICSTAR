# EPIC STAR Code Audit, Fixes, and Validation

Audit date: 2026-12-20. Scope: the QE 8 `dm_qe` overlay (`epic.f90`,
`tau.epic.f90`, `frohlich.f90`), `src/qe2boltz-epic.py`, the BoltzTraP
patches, and the build/run documentation in this fork.

The audit combined line-by-line source review, comparison with the upstream
QE 6.3 EPIC STAR patch and the published EPIC STAR paper (Deng et al.,
*npj Comput. Mater.* **6**, 46 (2020)), and numerical checks against the
shipped Si and GaAs benchmark archives. The main goal was to ensure that
reported transport results are numerically meaningful and that failures are
explicit rather than silent.

## 1. Correctness bugs fixed

### 1.1 QE-to-BoltzTraP converter (`src/qe2boltz-epic.py`)

| Severity | Problem | Fix and verification |
|---|---|---|
| High | Symmetry rows in QE 8 can carry a fractional-translation column `f = ( 0.2500000 )` on the same line. The old parser read the last three integers on the line and corrupted 24 of 48 Si operations into values such as `2500000`. | Parse the first parenthesized integer triplet on each row, transpose to the BoltzTraP convention, and validate `det = +-1`. On the official Si benchmark the generated `.struct` now matches the reference exactly. |
| High | `--epa-eig` shifted band indices when `nbnd_exclude > 0` while `epic.x` indexes bands relative to the full `epa.k` band list; this could trigger `nbnd_ext < nbnd` or silently use the wrong bands. | The external `.epa.eig` file always writes all `nbnd` bands; `nbnd_exclude` affects only the BoltzTraP input. Verified with `nbnd_exclude=1`. |
| High | The `--epa-eig` star expansion used only spatial rotations. Non-centrosymmetric cells (e.g. GaAs) also reduce k points by time reversal `k -> -k`, so some `epa.k` k+q points were missing. | Expand both `S k0` and `-S k0` by default, with `--no-time-reversal` for magnetically ordered calculations. On the GaAs benchmark, star expansion reduced missing ph.x k points from 15/20 to 0/20 for the small printed q blocks; Si still expands to exactly the full 24^3 grid (13,824 points). |
| High | The QE 8 LSDA line `number of electrons = 8.00 (up: 4.00, down: 4.00)` was parsed from the final number, giving 4.00 instead of the total 8.00. | Parse the total after `=` (falling back to the last token for older formats). The representative LSDA line now returns 8.00. |
| Medium | `calculation='bands'` outputs can contain `band energies (ev)` but usually lack the Fermi/HOMO-LUMO record; the parser neither accepted the block wording nor documented the missing-Fermi failure clearly. | Accept both `bands (ev)` and `band energies (ev)` blocks and document that a `calculation='nscf'` output with `verbosity='high'` is required for the Fermi record. |
| Medium | Energy-file construction used repeated Python string concatenation, which is O(N²) for dense grids and large band counts. | Stream the output with a file handle; symmetry is parsed once instead of re-reading the output. |
| Medium | `examples/script/qe2boltz-epic.py` was stale and retained the old symmetry, `nbnd_exclude`, and parser bugs. | Synchronized byte-for-byte with `src/qe2boltz-epic.py`; parity checked with `cmp`. |

### 1.2 `epic.x` (`src/qe8-overlay/PHonon/PH/epic.f90`)

| Severity | Problem | Fix and verification |
|---|---|---|
| High | The OpenACC Gaussian-table data clause omitted `nsubbnd` (referenced inside the kernel), and the matrix table used `copy` instead of a write-only mapping. | Added `nsubbnd` to `copyin`, wrote every Gaussian element on the device with `copyout`, and used `copyout` for the fully overwritten `el_ph_abs` table. CPU-vs-OpenACC smoke outputs differ by at most `2e-14` (`F` and `invq2` are bitwise equal). |
| Medium | `symdyn_munu_new` was called for every energy pair even when `vtmp1 == 0` and `el_ph_sum` was identically zero. | Skip the symmetry transform when `vtmp1 == 0`; still update the long-range contribution and modes as before. |
| Medium | The legacy header field for average phonon frequency was always written as zero, leaving `tau.epic`'s now-unused margin/legacy metadata misleading. | Accumulate `sqrt(w2)` over q points per branch and write the average in cm^-1 in both `.epic.g2` and `.epic.invq2`. For the Si smoke case this gives plausible branch averages (106-492 cm^-1) while the physical `g2` values remain unchanged. |
| Medium | External eigenvalue matching does a linear scan of the expanded file for every q and every k, and the first pass re-reads the entire unformatted `epa.k`. | Documented as performance bottlenecks in section 3; the converter now expands the star and all bands so the matching is well-defined. A future hash/sorted lookup is recommended for very large grids. |

### 1.3 `tau.epic.x` (`src/qe8-overlay/PHonon/PH/tau.epic.f90`)

| Severity | Problem | Fix and verification |
|---|---|---|
| High | Fixed-density mode was accidentally disabled by a working-tree initialization (`fixed_n=.false.`) after the input had set it true. | Removed the overwrite; fixed-density runs now reach the bisection. Positive and negative target tests (`+1e26` and `-1e26 m^-3`) converge to the requested density and a chemical potential away from the scan endpoint. |
| High | `tf-eph` did not read the dielectric-constant line, leaving `eps_r` uninitialized for Thomas-Fermi screening. | Read line 9 for `tf-eph` and `imp`; allow `eps_r=0` as a placeholder when a `.froh` file supplies the dielectric constant; validate the final value. Tested Si `tf-eph` and GaAs `.froh` paths. |
| High | `tdf` accumulation for the Seebeck coefficient omitted the minus sign from paper Eq. (14) (`S = 1/(-eT) K0^-1 K1`). N-type Si reported positive Seebeck, opposite the standard sign. | Negate both `sigS_e` and `sigS_h` accumulations. Seebeck outputs now have the standard n-type/p-type signs; `PF = sigS*S` and `kappa` remain unchanged for fixed scattering data because they are quadratic in `sigS/S`. |
| High | `n_h` was built from `f-1`, so it was negative for holes; `ntot = n_e + n_h` subtracted holes from electrons, making combined mobility ill-conditioned near neutrality and hole mobility negative. | `n_h` is now the positive hole density `-\int (f-1) \rho dE`; `ntot=n_e+n_h` is the total carrier density; `mob_h` is positive; impurity charge neutrality uses `abs(n_e-n_h)`; the fixed-doping bisection keeps its signed net carrier density internally. Verified with n-type and p-type fixed-doping runs. |
| High | Brooks-Herring screening parameter used `1/m*` instead of `m*` relative to paper Eq. (11): `gamma = 8 m_b E L^2/hbar^2 = 4 (m_b/m_e) E/(h2b2me*LDm2)`. | Replaced the inverse mass with `abs(m_eff_b(i))` in both valence and conduction loops. The benchmark impurity scattering rates change accordingly and are now consistent with Eq. (11). |
| High | The Eliashberg tables were indexed by grid-step count (`loc_ev-i`) while the BoltzTraP grid can be offset from the input band edge; near-edge states could be skipped or looked up at the wrong energy, and out-of-window indices could read beyond array bounds. | Locate loop boundaries from `en(i)<=ev` and `en(i)>=ec`, compute table `ii` from the actual energy via `nint((en(i)-ev)/dev)+1` and conduction analog, validate all indices, and guard final-state `jj` against the transdos grid. `dev/dec` must match the transdos step within 1e-5. |
| High | `m_eff_b` was uninitialized in the gap and at edge points, and Frohlich loops indexed `i+-dloc_wfroh` without bounds or band checks. | Initialize `m_eff_b` for all grid points from the energies (zero in the gap), and guard every Frohlich endpoint against `1..nlines` and the correct valence/conduction mass sign. |
| High | CRTA mode left `epic.g2`/scattering arrays uninitialized and later crashed in `navg`/deallocation. | CRTA reads the `.epic.g2` header for band edges, skips all scattering-rate arrays and `tau/invtau` output, and guards all conditional allocations/deallocations. CRTA now exits successfully on the Si benchmark. |
| Medium | Uninitialized `temp2` in the temperature check; T=0 was accepted despite `1/T`. | Reject `temp1 <= 0 K` with a clear message; use `implicit none`. |
| Medium | The 2D matrix branch of the transport tensor code used total `sigS` for both electron and hole Seebeck. | Use `sigS_e` and `sigS_h`; the 3D branch uses the corresponding `S_e`/`S_h` explicitly. |
| Medium | Curvature determinant was not checked before division/cube root, and an open error for `curv` relied on an uninitialized `iostat`. | Open `curv` with `err=101` and a nonzero `stop 1`; compute the determinant, require positive finite curvature, and set `m_eff=0` for indefinite/degenerate curvature instead of propagating NaN/Inf. |
| Medium | Output tensor loops printed lower-triangle elements under upper-triangle headers; `ncarrier` and `invtau` headers had wrong units/sign labels. | Output upper-triangle indices in the documented `xx,xy,xz,yy,yz,zz` order; correct headers to m^-3 and s^-1. |
| Medium | Missing `curv` file ended with exit code 0 after printing a message. | The error label now stops with code 1. |

### 1.4 Frohlich utility (`src/qe8-overlay/PHonon/PH/frohlich.f90`)

No verified numerical port bug was found beyond the required QE 8 `atm`
length update (3 -> 6) and documentation/comments. The GaAs `frohlich.x`
benchmark reproduces the reference output to numerical precision (mode 6
relative difference ~2e-7; tiny acoustic modes are at the 1e-21 noise
level).

## 2. Verification summary

### 2.1 Build and runtime

- `dm_qe` compiled with NVFortran 26.11, CUDA 13.4, Libxc, MKL, and OpenACC;
  `ph.x`, `epic.x`, `tau.epic.x`, and `frohlich.x` were rebuilt and
  installed into `/home/wug/QE-dm/bin`.
- `ldd` reported no unresolved runtime libraries for the new binaries.
- `epic.x` external-eigenvalue smoke with symmetry-expanded k points
  (64/64 in the small smoke, 13,824 for the official 24^3 Si benchmark)
  completed successfully; the star-expanded 64-point test produced a bitwise
  identical `.epic.g2` to the full-grid external file.

### 2.2 Official benchmark checks

- Converter on `examples/Si.benchmark`:
  - `Si.struct` matches the reference symmetry operators; the old parser
    failed 24/48 operations.
  - `Si.energy` agrees with the reference to a maximum absolute difference of
    `5e-12 Ry` (reference precision 12 digits).
  - `Si.intrans` agrees numerically; only comment text differs.
- Converter on `examples/GaAs.benchmark`:
  - Detects 24 symmetry operations without inversion.
  - Time-reversed star expansion covers the printed ph.x q-block k points:
    0 missing with time reversal versus 15 missing without it (for the 20
    printed small-grid points).
- `epic.x` OpenACC vs CPU reference on the smoke dataset:
  - `g2` max absolute difference `2.0e-14`;
  - `F` and `invq2` max difference `0` (bitwise equal);
  - CPU 0.9 s vs OpenACC 1.8 s on this tiny grid, showing that accelerator
    setup/copy overhead can exceed the table-build saving for small jobs.
- `tau.epic.x` official Si benchmark:
  - `imp`, `eph`, `tf-eph`, and `crta` all exit with code 0.
  - Fixed doping `+1e26 m^-3` gives `n_e=1.00000003e26 m^-3` at
    `mu=6.76655 eV`; fixed doping `-1e26 m^-3` gives
    `n_h=1.000001e26 m^-3` at `mu=6.19756 eV`.
  - `h.mobility` is now positive; `Seebeck` is negative for n-type Si and
    positive for p-type fixed doping; `ncarrier` reports positive `n_e`,
    `n_h`.
  - A deliberately mismatched `epic.in` energy step is rejected with a clear
    message; a missing `curv` file exits with code 1; T=0 K is rejected.
  - GaAs `.froh` runs, including an `imp` input with `0.0 0.0` as the
    dielectric placeholder, complete without out-of-bounds reads.

### 2.3 Expected differences from the upstream benchmark archives

The archives in `examples/*.benchmark.tar.gz` were generated by the original
upstream code before the fixes above. Therefore they are useful for
qualitative/regression comparison but exact numerical equality is not
expected for quantities affected by the corrected physics:

- `n_h` and hole mobility now have positive signs; `n_h` therefore changes
  sign while its magnitude is unchanged.
- Seebeck outputs change sign (the absolute value also shifts slightly because
  the energy-table mapping and impurity scattering are corrected).
- `ntot` is now total carrier density `n_e+n_h`, so combined `mobility.dat`
  changes (and no longer diverges near charge neutrality).
- `invtau`/`mobility`/`PF`/`kappa` change near band edges because table
  indices are now energy-based and the first valence/conduction grid points
  are no longer skipped; impurity rates additionally reflect the corrected
  Brooks-Herring `gamma`.
- For the official Si `imp` run at `mu=6.5 eV`, `e.mobility` changes from
  `0.1458` to `0.1487 m^2/V/s` and `h.mobility` from `-0.09452` to
  `+0.09506 m^2/V/s`; the changes are consistent with the corrected near-edge
  window and impurity factor. The full comparison values are in the
  benchmark output logs generated during validation.

## 2b. Second audit (round 2, 2026-12-20)

Independent re-review of all sources (`epic.f90`, `tau.epic.f90`,
`qe2boltz-epic.py`, BoltzTraP patches, overlay scripts), with numpy
re-implementations of the paper equations and benchmark re-runs.

| Severity | Finding | Fix / evidence |
|---|---|---|
| Medium | `qe2boltz-epic.py` ignored QE's per-operation `Time Reversal` flags. In magnetic noncollinear runs an operation with `t_rev=1` maps k -> -S k and global k -> -k is absent; the old expansion assigned eigenvalues of non-equivalent k points (and `--no-time-reversal` left points missing). | Parse `t_rev`, detect magnetic runs, map k -> -S k for `t_rev=1`, drop global -k images. Magnetic GaAs 4^3 test: 64/64 points, 0 overlaps (old: 26 overlaps with TR, 8 missing without). |
| Medium | Band lines with eigenvalues <= -100 eV (QE `8F9.4` fields touching, `-105.1234-100.5000`) were dropped, aborting deep-semicore runs; `*****` overflow was not reported. | Parse numbers by regex; explicit error on `*`. Benchmark `.energy` files byte-identical. |
| Medium | `boltztrap-1.2.5-modern.patch` passed `bs%engre` instead of `lifetbs%engre` also when a lifetime file is read (`tauinput`), silently replacing tau(k) by E(k). Not on the EPIC path. | Pass a pointer that is `lifetbs%engre` when `tauinput`, else `bs%engre`. Si benchmark `.transdos/.sigxx/.curv` match the reference to <= 1.7e-7 relative. |
| Low | `epic.x` did not pass the `t_rev` flags read from `epa.k` to `symdynph_gq_new`, which reads them from `symm_base` (all 0 in `epic.x`). Only magnetic systems affected. | Copy into `symm_base%t_rev` per q. |
| Low | `tau.epic.x` transport window extended one energy step beyond the last `epic.g2` row: that point got Frohlich/impurity but no phonon rate (tau spike x7 GaAs, x14000 Si at the window end). | Window ends at `nev-1`/`nec-1` steps. End-point tau ratios now 0.99 (Si, GaAs); interior mobilities unchanged (Si 0.1443/0.09342, GaAs h 0.02742). |
| Low | CRTA sigma/mobility/PF/kappa are per unit tau but were labelled in SI units. | Headers state "per unit tau". |
| Low | Mobility/Seebeck NaN when a carrier density or conductivity is exactly zero (low T). | Zero guards; singular-tensor guard in `matinv2/3`. 20 K scan: no NaN. |
| Low | `.froh` without `prefix.epic.invq2` double-counted the LO long-range part silently. | Stop with an error. |
| Low | Fixed-doping bisection with a zero target ran all 500 steps. | Also stop on mu convergence; warn if not converged. |
| Low | `epic.x` valence `nde` used `int(dEmax/de)` with negative `de` (two steps less margin). | Use `abs(de)`; `ndemax` unchanged for equal steps. |
| Low | k-index `*****` (>99999 k points) not parsed; apply script omitted `make depend`; docs lacked the NSCF-grid divisibility rule. | Fixed / documented. |

Verified correct in round 2: EPIC 1/tau (2394 entries), Brooks-Herring
rates (400), Thomas-Fermi lengths, Frohlich closed form, n_e/n_h, CRTA
sigma and S, all against numpy to <= 5e-8 relative; converter output
byte-identical to upstream on both benchmarks; star expansion exact against
`nosym` full-grid NSCF for Si, GaAs and noncollinear Si.

Inherited model choice, not changed: the Frohlich rate uses the effective
mass at the final state E +- hbar*omega, whereas paper Eq. (9) is written
with m_b(E); the difference is +5% to -3% for GaAs 0.02-0.3 eV above the
CBM.  Irrelevant for non-polar SiGe.

## 2c. Tetrahedron integration of the electronic double-delta (2026-12-21)

`epic.x` now accepts an optional 8th input line selecting the k-space
double-delta integration method:

- `gaussian` (default; old 7-line inputs remain byte-compatible): original
  electron/phonon Gaussian broadening path.
- `tetrahedron` (alias `tetra`): linear tetrahedron integration of the
  electronic double-delta on the uniform k mesh.  Tetrahedra are constructed
  with QE's `opt_tetra_init` using the q-specific little group and the
  `epa.k` header grid/shift; the phonon-frequency q sum keeps the Gaussian
  width from line 6.  The direct analytic weights are obtained by intersecting
  the two linear energy-level planes with the simplex and integrating the
  barycentric coordinates over the intersection segment, for both energy
  orientations `(E, E')` and `(E', E)`.  The tetrahedron accumulation is
  OpenMP-parallel with thread-local target buffers and a final reduction.

Validation performed:

- The Fortran weight routine matches the independent line-intersection
  implementation and QE's nested `elph_tetra_delta1/delta2` double-delta
  formulas on random tetrahedra and target energies.
- A synthetic QE 8 `epa.k` (2x2x2 full k mesh, one q, two bands, three
  phonon modes, band- and k-dependent matrix elements) was generated and
  compared against an independent Python tetrahedron reference.  All 125
  nonzero `gavg` rows matched to within the 8-digit printed precision
  (< 1e-6 relative; most differences ~1e-8).  A first target-range
  optimization had omitted swapped-orientation contributions; the synthetic
  check exposed it and the target bounds now cover both orientations.
- On the Si smoke `epa.k` (4x4x4 grid): tetrahedron and Gaussian runs both
  produce finite non-negative `gavg` and identical `epic.F` (F depends only
  on the phonon/q Gaussian); `epic.g2` values are of comparable magnitude.
- OpenMP tetrahedron runs with 1 and 4 threads agree to 7.4e-13 absolute in
  `gavg`; on the smoke input with 200 energy points the runtime decreased
  from 3.79 s to 1.97 s at 4 threads (current loaded machine; illustrative
  only).  Gaussian mode remains unchanged.

Known limitations/caveats of tetrahedron mode:

- As reported in the original EPIC STAR Supplementary Note 4, linear
  tetrahedron integration of a gapped band can give zero `alpha^2F` between a
  band edge not sampled by the k mesh and the nearest sampled energy, which
  can overestimate low-energy scattering times.  Keep Gaussian broadening as
  the production default unless a convergence comparison supports the
  tetrahedron result on the chosen k mesh.
- The phonon-frequency q integration remains the discrete weighted q sum with
  Gaussian phonon broadening; only the electronic k double-delta uses
  tetrahedra.
- `tetrahedron-optimized` selects QE's `tetra_type=2` 20-point optimized
  tetrahedron stencil (`opt_tetra_init` + `wlsm`).  The four effective vertex
  energies and matrix elements are smoothed with the QE `wlsm` weights before
  the same linear double-delta kernel is applied; the linear path is unchanged.
  Validation on the extracted `x=0` gamma-q block of the production q8
  `epa.k`: linear and optimized runs both finish; optimized shifts the edge
  bins where linear is zero and changes 52,629 of 151,200 `gavg` values
  (max absolute change 21.6 in raw `g2` units; linear vs old-binary linear
  max difference `1e-9`, relative `<1e-7`).  Reproduce/compare the two output
  files with `scripts/validate_optimized_tetra.py`.  The optimized stencil still
  keeps the full `el_ph_abs` table and does not replace k-mesh convergence.
- Exactly parallel initial/final energy gradients (e.g. vertical same-band
  finite-frequency q=0 transitions, flat-band degeneracies) make the exact
  linear double-delta singular; those tetrahedron/band-pair weights are set to
  zero.  Non-collinear magnetic blocks with `nkstot /= 2*nksqtot` are rejected
  by tetrahedron mode.
- Per-thread memory scales as
  `nmodes^2 * ne * (2*ndemax-1) * 16` bytes for `sum_q`; large `ne`,
  `ndemax`, and thread counts should be checked against available RAM.

## 2d. Murphy-Armando/Fahy alloy scattering (2026-12-21)

`tau.epic.x` now supports optional elastic alloy scattering for Si1-xGex via
the `-alloy` suffix on the SMRTA mode name:

- `eph-alloy`: intrinsic electron-phonon + alloy;
- `tf-eph-alloy`: Thomas-Fermi-screened electron-phonon + alloy;
- `imp-alloy`: Thomas-Fermi-screened electron-phonon + impurity + alloy;
- `crta-alloy` is rejected because CRTA is defined per unit relaxation time.

For `-alloy` modes one additional line specifies the Ge mole fraction `x_Ge`
in `[0,1]`, optionally followed by an alloy parameter-set label
(`published`, `r2scan-raw`/`r2scan`/`r2scan-relaxed`, or `r2scan-aligned`),
placed after line 8 for `eph-alloy` or after line 9 for
`tf-eph-alloy`/`imp-alloy`. Omitted labels keep `published`. Old inputs
without the suffix are unchanged. The mode accepts spinor/SOC `gs=1` or scalar
`gs=2` DOS; the alloy routine converts the spinor transdos (which includes both
Kramers partners) by dividing by two to match PRB 75's per-spin DOS convention.
Pair `gs=1` with `published-soc` for a self-consistent SOC hole calculation;
the scalar fits are meant for `gs=2`. The model supports the published Murphy-Armando/Fahy
parameterizations and the relaxed 64-atom HGH-parent r2SCAN hole fits:

- Conduction electrons (Delta valleys): PRL 97, 096606 (2006), Eq. (1) and
  Table II. With the six equivalent Delta valleys,
  `rho_Delta,total = 6 rho_valley`, summing one intravalley, one g-type
  (opposite), and four f-type (perpendicular) final valleys gives
  `(V_Delta^2 + V_Delta_g^2 + 4 V_Delta_f^2) * rho_Delta,total / 6` with the
  `2*pi/hbar` prefactor. The code uses the spin-resolved BoltzTraP DOS
  (`transdos` is states/Ry/spin; the existing `gs` conversion is retained).
- Valence holes: PRB 75, 155201 (2007), Eq. (6), using the full LH+HH DOS
  from `transdos` per spin. The prefactor uses the figure-consistent
  conventional-cell volume `a0^3 = 4*volume` (8x the literal printed
  `a0^3/8`), which reproduces PRB 75 Figs. 1-2 and experimental p-SiGe
  mobilities; the literal printed normalization underestimates hole alloy
  rates by 8x. Selectable fits:
  - `published` (default): scalar-relativistic (SOC-off)
    `dV = 0.1250 x^2 - 0.0787 x + 0.6992 eV`;
  - `published-soc`: PRB 75 SOC-on fit
    `dV = 0.1662 x^2 - 0.1061 x + 0.8049 eV` (sensitivity comparison);
  - `r2scan-raw` (aliases `r2scan`, `r2scan-relaxed`): fully relaxed
    64-atom HGH-parent r2SCAN raw `N*dE` fit,
    `dV = -0.01569828 x^2 + 0.04229629 x + 0.71739845 eV`;
  - `r2scan-aligned`: same relaxed cells after far-field potential
    alignment, `dV = 0.25253308 x^2 - 0.15827573 x + 0.65218451 eV`.
  The r2SCAN extraction and its finite-size caveats are in
  [`ALLOY_R2SCAN_SUPERCELL.md`](ALLOY_R2SCAN_SUPERCELL.md) sections 6.8-6.9.
  The n-type `V_Delta`, `V_Delta_g`, and `V_Delta_f` coefficients remain the
  published PRL 97 values for every label; n-type channels were not
  re-extracted with r2SCAN.
- The per-atom volume is `a0^3/8 = volume/2` for the two-atom primitive
  diamond cell; electron rates use it directly, while hole rates use
  `a0^3 = 4*volume` for the PRB 75 figure-consistent normalization.
  The composition factor `x(1-x)` is applied once. The
  resulting rates are stored in `prefix.invtau_alloy.dat` with columns
  `mu (eV)`, `E (eV)`, `P_intra`, `P_inter_g`, `P_inter_f`, `P_total` in
  s^-1 (for holes `P_intra = P_total` and the intervalley columns are zero).
- Elastic alloy rates are added to the total SMRTA rate
  (`1/tau = sum_i 1/tau_i`) before computing the transport distribution;
  they are not combined by adding mobilities. The rates are evaluated in
  the nondegenerate/low-density elastic limit and are independent of
  chemical potential.

Validation performed:

- A direct Python re-implementation of both parameterizations using the
  shipped Si benchmark `transdos` reproduced selected valence and conduction
  `invtau_alloy.dat` rates to `< 2e-8` relative (limited by the 8-digit
  output columns). The conduction channel fractions followed the
  `V_Delta^2 : V_Delta_g^2 : 4 V_Delta_f^2` weights.
- For `x_Ge=0`, all alloy rates are exactly zero; `tau.dat` and the
  combined mobility are identical to the non-alloy `eph` run on the same
  benchmark files. For `x_Ge=0.05` and `x_Ge=0.30` on the Si benchmark,
  the combined 300 K mobility at `mu=6.5 eV` changes from
  `0.1467 m^2/V/s` (`eph`) to `0.1073` and `0.05688 m^2/V/s`,
  respectively, with the expected monotonic decrease. These are
  syntax/model regression checks on the benchmark data, not production
  SiGe results.
- The alloy rate output is consistent with the change in total inverse
  lifetime `1/tau(x) - 1/tau(0)` to the printed precision. Invalid cases
  (missing composition, `x_Ge` outside `[0,1]`, unknown parameter-set label,
  `gs != 2`, and `crta-alloy`) stop with nonzero exit codes and explicit
  diagnostics. `imp-alloy` was exercised on the fixed-doping benchmark input.
- `published` and omitted-label runs are byte-identical for old inputs. The
  `r2scan-*` labels were validated on the same benchmark: for each
  composition the hole rate ratio relative to `published` matches
  `(dV_label/dV_published)^2` to the printed precision, conduction rates are
  unchanged (published n-type coefficients), `x_Ge=0` gives zero alloy rates
  and the non-alloy mobility, and aliases/case-insensitive labels agree.
  **Note:** the hole-mobility rows below were generated with the literal
  printed `a0^3/8` hole prefactor before the PRB 75 figure normalization was
  fixed; they are superseded for production interpretation. Benchmark-level
  mobility recalculation with the fixed Si electronic data
  (not converged SiGe production) gives:

  | x_Ge | electron published/raw/aligned (cm²/Vs) | hole published (cm²/Vs) | hole r2scan-raw (cm²/Vs) | hole r2scan-aligned (cm²/Vs) |
  |---:|---:|---:|---:|---:|
  | 0.00 | 1574 | 983.6 | 983.6 | 983.6 |
  | 0.05 | 1143 | 756.7 | 745.2 | 781.0 |
  | 0.10 | 921.6 | 636.5 | 619.1 | 669.9 |
  | 0.15 | 787.7 | 561.7 | 540.5 | 599.4 |
  | 0.20 | 699.4 | 511.2 | 487.4 | 551.2 |
  | 0.25 | 638.3 | 475.6 | 450.1 | 516.7 |
  | 0.30 | 595.0 | 450.1 | 423.4 | 491.5 |

  Electron mobility is identical across labels because `V_Delta`,
  `V_Delta_g`, and `V_Delta_f` remain published. A 64-atom HGH r2SCAN
  eigenvalue-splitting audit at xi=1/2 and X agrees with the PRL 97
  off-diagonal g/f amplitudes within about 0.03 eV; the diagonal V_Delta
  retains the far-field alignment systematic, so no unvalidated n-type r2SCAN
  label is installed. The full JSON/CSV output is
  in `/home/wug/SiGe_mobility/epicstar_r2scan_mobility/`; reproduce with
  `scripts/alloy_r2scan/recalc_epicstar_alloy_mobility.py`. These values use
  the fixed Si benchmark DOS/`epic.g2` and are parameter-sensitivity checks,
  not a production SiGe mobility curve. Running the same benchmark in `eph`
  and `eph-alloy` isolates the electron alloy effect: at x_Ge=0.05/0.10/
  0.15/0.20/0.25/0.30 the electron mobility drops by
  27.4/41.4/50.0/55.6/59.4/62.2% from the 1574 cm²/Vs non-alloy value;
  the conduction alloy rate is ~61-62% f-type intervalley, ~20%
  intravalley, and ~18-19% g-type (`electron_effect/` and
  `scripts/alloy_r2scan/analyze_electron_alloy.py`). This is an isolated
  alloy-model sensitivity result, not a composition-converged VCA mobility.

Known limitations of this alloy model:

- The `published` label uses LDA/GW supercell fits for all channels. The
  `r2scan-raw` and `r2scan-aligned` labels replace only the p-type hole `dV`
  with the relaxed 64-atom HGH-parent r2SCAN fit; `V_Delta`, `V_Delta_g`,
  and `V_Delta_f` remain the published PRL 97 values because n-type channels
  have not been re-extracted with r2SCAN. See
  [`ALLOY_R2SCAN_SUPERCELL.md`](ALLOY_R2SCAN_SUPERCELL.md) for the
  relaxation, 128-atom spot check, and far-field caveats (including the
  documented finite-size/alignment systematic on `r2scan-aligned` and the
  still-unrelaxed x=0.2 Ge threshold exception).
- The electron model is intended for Si-rich, unstrained alloys
  (`x_Ge <= 0.30`) with six degenerate Delta valleys. The Delta-L/L
  channels near the Delta-L crossover, strain-induced valley splitting, and
  valley-resolved DOS weighting are not included; the code warns for
  `x_Ge > 0.30`. Holes use the scalar-relativistic (SOC-off) fit and the
  total LH+HH DOS; split-off-band and SOC-specific spinor treatment require
  a future extension.
- The alloy rate is a scalar energy-dependent elastic rate in the existing
  SMRTA framework. It does not add a k-resolved collision kernel; the
  intentionally lightweight implementation preserves EPIC STAR's optical-
  phonon energy-averaging workflow and avoids introducing k-resolved RTA/ITA
  or Wannier overhead at this stage.
- The input-validity checks use nonzero `stop 1`; the existing legacy
  `stop 'message'` error paths elsewhere in `tau.epic.x` are unchanged.

References:

- F. Murphy-Armando and S. Fahy, "First-Principles Calculation of Alloy
  Scattering in GexSi1-x," *Phys. Rev. Lett.* **97**, 096606 (2006),
  <https://doi.org/10.1103/PhysRevLett.97.096606>.
- S. Joyce, F. Murphy-Armando, and S. Fahy, "First-principles calculation
  of p-type alloy scattering in Si1-xGex," *Phys. Rev. B* **75**, 155201
  (2007), <https://doi.org/10.1103/PhysRevB.75.155201>.
- F. Murphy-Armando and S. Fahy, "First-principles calculation of
  carrier-phonon scattering in n-type Si1-xGex alloys," *Phys. Rev. B*
  **78**, 035202 (2008), <https://doi.org/10.1103/PhysRevB.78.035202>.

## 3. Performance implementation (phase 1/2), measurements, and remaining bottlenecks

### 3.1 Implemented in this revision

- **`epic.x` Gaussian reduction (memory-bounded sparse/OpenMP kernel).**
  `gaussian_scatter_window` builds `el_ph_abs` in k-point chunks and
  accumulates independent energy-pair `(jj,kk)` blocks. The tuple
  `(nkchunk, nb_jj)` comes from `EPIC_MAX_MEM_MB` (default `1024`;
  `EPIC_VERBOSE=1` logs it). The default `EPIC_USE_BLAS=0` applies only
  nonzero Gaussian weights directly to the output; `EPIC_USE_BLAS=1`
  selects the dense host `zgemv` reference. Independent rows/pairs are
  OpenMP-parallel, and the active band slice `el_ph_win` scales as
  `nsubbnd^2` rather than `nbnd^2`.
  **Host-path changes:** the Gaussian table is built directly on the host
  with OpenMP unless `gpu_contract` is active and fills only the narrow
  support around each band energy; `el_ph_win` packing and
  `el_ph_abs_chunk` assembly are OpenMP-parallel; `trntnsc` uses no
  external `zcopy`; and `symdyn_munu_fast` handles `3*nat <= 24` (e.g. the
  2-atom SiGe VCA cell) with explicit loops and automatic arrays, avoiding
  the per-pair heap allocation and two `zgemm` calls in QE
  `dyn_pattern_to_cart`/`compact_dyn`. Larger cells fall back to
  `symdyn_munu_new`.
- **`epic.x` indexed stream I/O.** `epa.k` is opened as an unformatted
  stream and indexed once through its record markers
  (`index_unformatted_stream`). The first pass reads only the 32-record q
  block header/w2 offsets; the second pass seeks directly to owned q
  blocks. Non-owner MPI ranks skip payload records without transferring
  them. `.epa.eig` hashing is unchanged. Outputs remain identical to the
  sequential-record baseline (up to the small-cell symmetry sum order
  described in section 3.2).
- **`epic.x` sparse FP64 GPU contraction.** `EPIC_USE_GPU_CONTRACT=1` now
  selects `epic_gpu_sparse_contract` in `epic_gpu_sparse.cu`, replacing the
  old dense cuBLAS GEMM. One CUDA block handles one active `(jj,kk)` pair;
  each 256-column tile is compacted in deterministic column order to
  shared nonzero `(col, weight)` lists, and one thread per symmetry row
  accumulates only those nonzeros in host summation order. `vtmp1` and the
  long-range scalar weight are accumulated in the same kernel, removing
  the dense weight matrix and separate reduction scan. The helper is
  compiled only when `DFLAGS` contains `-D__CUDA` (`nvcc
  --gpu-architecture=sm_$(CUDA_ARCH)`, plus `-lstdc++` at link); CPU builds
  do not reference it. On RTX 2060 SUPER the compact sparse kernel reduced
  q8 contraction from 5.46 s (first sparse prototype) and 30.44 s (dense
  cuBLAS) to 0.786 s, matching the host path.
  The 2026-12-27 update removes the `gauss_ee` device-to-host-to-device
  round trip (the table is built and retained on the device), caches the
  k-dependent Gaussian factors within each `(ikc,isub)` column group, and
  accumulates the long-range scalar in parallel during the tile scan
  followed by a warp/block reduction; the old serial thread-0 scan over
  every k column was the largest single kernel bottleneck. L40S q8/q11
  contraction is now 0.059/0.331 s versus feat2 host 0.147/0.908 s at T96
  (q8/q11 output is bitwise identical to the host path).
- **`epic.x` MPI q distribution.** With the normal dm-qe `-D__MPI` build
  (`use mpi`), rank 0 reads the input controls from stdin and broadcasts
  them; irreducible q blocks are assigned round-robin. Non-owner ranks skip
  the 31 remaining payload records of an unassigned q block, and
  `gavg`, `gavg_lr`, `v1`, and `F` are combined with `MPI_ALLREDUCE` before
  rank 0 writes `prefix.epic.*`. Single-process runs and the existing
  OpenACC table regions remain supported. MPI and OpenMP can be combined;
  set `OPENBLAS_NUM_THREADS=1`/`MKL_NUM_THREADS=1` to avoid nested BLAS
  oversubscription.
- **`frohlich.x`.** The angular-sample diagonalization pass and the
  mode-vertex/Simpson-weight pass are OpenMP-parallel; the eigenvector
  similarity-matching pass remains serial because it carries the previous
  direction's mode ordering. It is still a single-process tool (do not
  launch it under MPI, as all ranks would write `.froh`).
- **`tau.epic.x`.** Independent chemical-potential loops (Fermi/Bose,
  carrier and screening densities, inverse scattering rates,
  Frohlich/impurity contributions, `tau`, transport distribution, and
  conductivity moments) are OpenMP-parallel over `m`. The transport
  distribution is fused with the moment accumulation (no full
  `tdf(nd,nd,nlines,nmu)` array), and `epic.invq2` is streamed directly into
  `gavg_v/gavg_c` only when Frohlich is active (no duplicate `gavg_lr_*`
  tables). Chemical-potential samples are now processed in bounded blocks
  of at most 64 samples: the `fe`, `feminusone`, `neg_dfde`, `tau`,
  `invtau`, and `invtau_imp` work arrays have shape `(..., <=64)` rather
  than `(..., nmu)`, and only the middle diagnostic slice is retained for
  `tau.dat`/`invtau.dat`. Each sample's energy sums stay in the original
  order and OpenMP still parallelizes the independent samples within a
  block. Measured on the Si `nmu=800` benchmark: peak RSS dropped from
  567 MB to 69 MB (8.2x) with unchanged 1.21 s wall time and bitwise
  identical mobility, tau, and invtau outputs; `crta`, `eph`, `eph-alloy`,
  and Frohlich checks are unchanged. File reading/output and the small
  2x2/3x3 matrix operations remain serial.

### 3.2 Production validation and timing (2026-12-27)

Measured on two hosts with 2x AMD EPYC 9654 (384 hardware threads total,
1.5 TB RAM) and two NVIDIA L40S GPUs (sm_89, driver 615.71.09), using the
real q8 x=0 (`fr00`, 29 q blocks, 8 bands, 40 MB `epa.k`) and q11 x=0
(`vca000`, 56 q blocks, 8 bands, 247 MB `epa.k`) production inputs:

| Host / build / path | q8 wall (s) | q11 wall (s) | q8 contraction (s) | q11 contraction (s) | Output validation |
|---|---:|---:|---:|---:|---|
| feat2 CPU, before `symdyn_munu_fast` (T48) | 5.51 | 11.31 | 0.235 | 1.305 | F/invq2 exact |
| feat2 CPU, final (T96) | 2.13 | 5.01 | 0.152 | 0.904 | F/invq2 exact; g2 q8 max 1.0e-9, q11 exact |
| feat2 CPU, final (T48) | 2.21 | 5.61 | 0.231 | 1.440 | same |
| feat1 host path (T96) | 2.56 | 6.87 | 0.292 | 1.669 | same |
| feat1 GPU sparse path (T48/T96 best, previous) | 2.64 (T48) | 4.32 (T96) | 0.145 | 0.856 | bitwise equal to feat1 host path |
| feat2 CPU, 2026-12-27 rerun (T96) | 2.20 | 5.17 | 0.147 | 0.908 | bitwise equal to reference |
| feat1 GPU optimized kernel (T96) | 2.93 | 4.67 | 0.059 | 0.331 | bitwise equal to CPU/GPU reference |

The pre-fast-symmetry row is the feat2 gfortran/OpenBLAS build after
indexed I/O and host OpenMP table building but with the upstream
`symdyn_munu_new` path; its q8/q11 symmetry blocks were 3.58/6.74 s.
`symdyn_munu_fast` reduced those blocks to 0.07/0.12 s, giving the final
2.1-2.6x end-to-end CPU improvement. On feat1 the GPU sparse path is 1.6x
faster end-to-end on q11 and within 3% on q8; GPU contraction alone is 2.0x
faster on q8 and 1.95x faster on q11 than the host direct-sparse
contraction. On the local RTX 2060 SUPER (1:32 FP64:FP32), compact sparse
GPU contraction is 0.786 s for q8 versus 0.299 s on the host, so the
consumer-GPU FP64 boundary still favors the host.

The 2026-12-27 rerun confirms the same boundary: the optimized GPU kernel is
2.5-2.8x faster than the host contraction and makes q11 9% faster end-to-end
(4.67 versus 5.17 s), while q8 remains slower on the GPU (2.93 versus 2.20 s)
because file I/O, per-window OpenACC setup, and host symmetry dominate once
contraction is below 0.06 s. Two-rank/two-GPU MPI runs on feat1 show 0.166 s
contraction per rank on q11, but 5.07 s end-to-end wall time because MPI and
per-rank CUDA startup cost about 3 s; MPI scaling is therefore useful for
larger q sets, while two independent q11 calculations are better run as two
single-rank GPU jobs on the two L40S cards.

`g2` differs from the pre-fast-symmetry baseline only by the last printed
digit on q8 (`max_abs = 1.0e-9`, `max_rel = 1.7e-8`, 0 entries above
`1e-8` absolute) because the explicit small-matrix sums use the host loop
order instead of QE's zgemm order; q11 is bitwise identical. `F` and
`invq2` are bitwise identical on both grids. GPU sparse output is bitwise
identical to the corresponding host-path output.

### 3.3 Synthetic validation and timing

The following measurements use a standalone gfortran/OpenMP/OpenBLAS harness
with minimal QE stubs and a generated unformatted `epa.k`; they validate
the implementation and show scaling trends, not a production dm-qe
benchmark. All outputs were compared to the pre-change baseline (formatted
`.epic.g2`, `.epic.invq2`, `.epic.F` files were byte-identical in these
runs; BLAS/MPI roundoff should still be checked on production grids).

| Case | Runtime | Notes |
|---|---:|---|
| 1 q, nk=128, nbnd=8, ne=100, 6 modes: original serial | 3.39 s | direct contraction |
| same, new direct, 1 thread | 3.29 s | sparse fallback |
| same, new BLAS, 1 thread | 1.90 s | `EPIC_USE_BLAS=1` |
| same, new BLAS, 4 OpenMP threads | 0.96 s | 3.5x vs original |
| 4 q, nk=128, nbnd=8, ne=80, 6 modes: serial direct | 7.42 s | 1 rank, direct |
| same, serial BLAS | 3.74 s | 1 rank |
| same, MPI 2 ranks BLAS | 2.77 s | q round-robin + reduction |
| same, MPI 4 ranks BLAS | 1.85 s | 4 q blocks |
| same, OpenMP 4 threads serial island | 1.47 s | 4 threads, BLAS |
| chunking check: nk=512, nq=1, ne=20: 1024 MB budget | 0.36 s | full chunk |
| same: `EPIC_MAX_MEM_MB=2` | 0.48 s | `kchunk=140/512`, `jjblock=1/20`, outputs identical |
| `tau.epic.x` Si benchmark, nmu=200, 4 threads | 0.59 s | I/O-dominated, outputs identical |
| `tau.epic.x` Si benchmark, nmu=800, 4 threads | 1.32 s | pre-blocking; vs 1.50 s serial; outputs identical |
| `tau.epic.x` Si benchmark, nmu=800, 8 threads | 1.21 s | blocked<=64; 567 -> 69 MB peak RSS; bitwise identical |
| `frohlich.x` stub, nmesh=51, 4 threads | n/a | output identical to baseline and 1-thread |

For `frohlich.x`, the real QE `dyndiag` cost depends on the dm-qe build and
system size; run the target GaAs/polar case with `OMP_NUM_THREADS=1` and
`OMP_NUM_THREADS=<cores>` after building the overlay to measure speedup.

### 3.4 Remaining bottlenecks and recommendations

1. **GPU sparse kernel boundary and remaining overhead.** The compact sparse
   FP64 kernel is useful and exact, but GPU acceleration is not universally
   faster than the host path. On RTX 2060 SUPER (1:32 FP64:FP32,
   ~0.22 TFLOP/s) it is slower than the T48 host path; on L40S it wins on
   contraction (2x) and end-to-end q11 (1.6x), while q8 is nearly a tie
   because per-q/window OpenACC allocation, packed-slice copies, and host
   symmetry/I/O dominate after contraction falls below 0.15 s. Two fusion
   variants were implemented and measured on L40S q11: direct fusion of the
   `el_ph_abs` product into the sparse scan increased contraction from
   0.856 s to 1.22 s (recomputing the product per symmetry row), and a
   shared-memory mode cache for the same fusion increased it to 3.20 s
   (shared-memory occupancy loss). Neither beat the precomputed-table
   sparse kernel, so both were reverted. The retained + updated kernel is
   dominated by the sparse column scan; per-window OpenACC buffer creation,
   host `el_ph_win` packing, q-block reading, and host symmetry remain
   visible in the 4.67 s q11 wall time while contraction itself is only
   0.331 s. The Gaussian table (`gauss_ee`) was subsequently hoisted to a
   persistent max-shape GPU allocation for the whole `ijob=5` q loop, with
   explicit `nsub_stride`/`nkstot_stride` passed to the CUDA kernel; the
   active slice is rewritten each q/window. On the local RTX 2060 SUPER q8
   benchmark (T2, 29 q) window total fell from 3.81 to 3.44 s and `g2`, `F`,
   `invq2` remained byte-identical; host and two-rank MPI GPU outputs were
   also byte-identical. The accumulator and pair-list arrays are now
   persistent across q/window calls as well (byte-identical outputs; the
   local q8 wall time is statistically unchanged because symmetry, not
   allocation, dominates there). Remaining GPU opportunities: (a) persistent
   device storage for the variable-size `el_ph_abs_chunk` and custom CUDA
   stream launches, (b) a tiled fusion that materializes each product column
   once without reducing occupancy, and (c) full-rate FP64 hardware or
   validated mixed precision. The tetrahedron branch still keeps the full `el_ph_abs`
   table and is not GPU-accelerated. The optimized kernel requires
   FP64-capable hardware; the consumer RTX 2060 SUPER boundary remains
   host-favored.
2. **`epic.x` remaining I/O.** `.epa.k` is now indexed and only owned q
   payloads are read, but each rank still performs serial stream reads and
   seeks; native MPI-IO collective reads/pre-indexed offsets are the next
   step for much larger files. Output `g2/F/invq2` is still formatted by
   rank 0.
3. **Per-pair symmetry and Gaussian tables.** `symdyn_munu_fast` removes the
   small-cell BLAS/allocation overhead, and the host Gaussian table uses a
   narrow support range, but symmetry still runs on the host once per active
   `(jj,kk)` pair and large cells fall back to `symdyn_munu_new`/BLAS. The
   host Gaussian table remains dense; per-band sparse intervals and batched
   symmetry contraction are the next algorithmic opportunities.
4. **`tau.epic.x` remaining I/O.** Memory is now bounded to 64 chemical
   potentials at a time (peak RSS 69 MB at `nmu=800`, versus 567 MB before);
   the remaining `tau.epic.x` bottleneck is serial list-directed formatted
   input of large `epic.g2`/`epic.invq2` tables and serial formatted output.
   A future format-aware reader (or optional binary cache) could shorten
   that I/O, but changing the on-disk format would break compatibility with
   existing EPIC STAR outputs, so it is left as a documented boundary.
   `tdf` and duplicate `gavg_lr_*` arrays remain removed.
5. **`frohlich.x` matching and memory.** The serial similarity-matching pass
   (and its tiny `nmesh` matrices) remains the critical path for large
   `nmesh`; the precompute buffers `z_s`/`w2_s`/`inveps_s` scale as
   `O(nmesh^2*(3*nat)^2)`. It is intentionally single-process.

## 4. Remaining limitations and risks

- **Pure r2SCAN DFPT is not available in QE 8.** The mixed-functional
  workflow (PBE DFPT/EPA + r2SCAN NSCF eigenvalues through `--epa-eig`) is
  implemented and documented; it must be reported as mixed-functional. The
  static/relaxation `pw.x` r2SCAN supercell route for re-extracting the p-type
  alloy `dV` parameter completed and is installed as the optional
  `r2scan-raw`/`r2scan-aligned` labels in `tau.epic.x`; see
  [`ALLOY_R2SCAN_SUPERCELL.md`](ALLOY_R2SCAN_SUPERCELL.md) sections 6.8-6.9.
- **Full SOC production runs require fully relativistic pseudopotentials.**
  Converter SOC/noncollinear handling and `epic.x`/`tau.epic.x` `nspin=4`
  paths are implemented and now validated against matched fully-relativistic
  FR-LDA SOC-on endpoints (Kramers pairs, 13824-point external eigenvalues,
  `nspin=4` `epa.k`, and `tau` `gs=1` mobility; see §1.8).  QE 8 still
  rejects noncollinear meta-GGA, so r2SCAN+SOC production uses the documented
  FR-LDA correction transfer.
- **Magnetic time reversal.** `--epa-eig` expands `k -> -k` for non-magnetic
  systems and uses QE's per-operation `t_rev` flags for magnetic ones
  (detected automatically).  Collinear magnetic LSDA is still merged into one
  sorted `.energyso` for BoltzTraP; separate per-spin BoltzTraP runs are
  safer there.
- **LSDA external eigenvalues.** `--epa-eig` rejects collinear LSDA because
  the single-file external format does not represent two spin channels.
- **CRTA input.** CRTA requires the `.epic.g2` header for VBM/CBM edges and
  does not emit `tau.dat`/`invtau.dat`; it is intended for constant-tau
  screening, not as a replacement for `eph`/`imp`.
- **Anisotropic curvature signs in BoltzTraP.** The upstream EPIC BoltzTraP
  patch stores `abs(curvaturegrid)` per curvature component. For cubic VCA
  SiGe (and Si/GaAs) this is adequate, but for strongly anisotropic/lower
  symmetry materials the signed tensor should be verified or symmetrized
  before trusting the effective-mass determinant.
- **`calculation='bands'`.** Use `calculation='nscf'` for the converter so the
  Fermi/HOMO-LUMO record is present; a `bands` output without that record is
  rejected explicitly.
- **Documentation vs. upstream inputs.** The corrected `n_h`/mobility and
  Seebeck signs and the new `tf-eph`/`imp` dielectric-line requirement differ
  from older upstream examples; update any legacy analysis scripts that
  assumed signed negative hole densities or opposite Seebeck signs.


### 1.5 q-direction-resolved Frohlich update

The polar/Frohlich path was extended without changing the legacy spherical
record:

- `frohlich.x` now also writes `fildyn.froh.qdir`: directional mode
  frequencies and `|q|^2|g^L|^2`, with Simpson solid-angle weights (normalized by `tau.epic.x`), on the `nmesh x nmesh` grid.  The legacy `.froh` record and its
  spherical average remain valid.
- `epic.x` accepts an optional 9th input line naming the qdir table.  It
  weights the long-range subtraction by the direction-dependent vertex per q
  point, subtracts it from `g2`, writes `prefix.epic.qdir` and writes a zero
  legacy `.epic.invq2` record.  Without line 9 the previous spherical path is
  unchanged.
- `tau.epic.x` detects the matching `<frohname>.qdir` and
  `<prefix>.epic.qdir` files and averages the analytic Frohlich rate over the
  directional frequencies/couplings; otherwise it retains the legacy
  spherical path.  The same effective-mass formula is used per direction;
  anisotropic band masses remain explicit future work.  An opt-in
  long-wavelength Q2D path (`frohlich.x lfroh_2d=.true.` -> `.froh.q2d`;
  `epic.in` line 10) adds the q→0 dipolar term with
  \(\alpha^{2D}=c(\epsilon^{\infty}-1)/(4\pi)\) and mode effective
  charges; `q2d_s2` is the out-of-plane `S^2` hook.
  `q2d_wfc_mod.f90` now implements the wavefunction FFT and atom-resolved
  `M`/`S` overlap and Q2D vertex sum directly in Fortran from QE
  `prefix.save` and `dyn.xml` (`epic.in` optional **12th line** = a
  key=value config file with `save_dir`, `dyn_file`, `q_mesh`, `bands`,
  `gmax`, `temperature`, `sigma_eV`).  `q2d_keldysh_mod.f90` performs the
  periodic-k/q Keldysh sum and writes `prefix.epic.q2d`, which `tau.epic.x`
  detects and adds to `invtau`.  The direct 12th line supersedes the legacy
  line-10/11 paths to avoid double counting; `q2d_dipolar.py --export-ms`
  remains as an independent cross-validation sidecar.  Both modules are
  linked into `epic.x`; `tau.epic.x` consumes the Fortran-produced table and
  links `q2d_keldysh_mod.f90`.  See `docs/VALIDATION_AND_ROADMAP.md` §5 and
  `docs/Q2D_MOS2_COMPARISON.md`.

Validation performed:

| Test | Result |
|---|---|
| GaAs isotropic, `nmesh=101`: qdir weights sum and weighted averages | weights `0.999999`; mode-6 frequency/vertex agree with legacy `.froh` to output precision |
| Synthetic anisotropic dielectric (`eps = diag(15,11,18)`) | directional mode-6 frequencies `287.26-296.12 cm^-1` and vertex `4.12e-4-1.07e-3 eV^2 Ang^-2`; weighted average reproduces legacy scalar to `<3e-7` relative |
| `epic.x` constant qdir vertex (`c2=1e-3`) on Si `fr00.epa.k` | `g2` equals the legacy output minus `invq2*c2` to `9.5e-7` absolute; marker written; legacy `invq2` is zero |
| `tau.epic.x` isotropic GaAs qdir vs legacy | identical mobilities at both chemical potentials (`0.7448 m^2/Vs`) |
| `tau.epic.x` synthetic anisotropic qdir | finite result (`0.7936 m^2/Vs` vs legacy scalar `0.7448`) without crashes; 441 qdir directions |
| `scripts/validate_frohlich_qdir.py` | independent parser/weighted-average check passes for isotropic and anisotropic tables |
| `scripts/validate_q2d_fortran.py` | PASS; periodic-k/q Keldysh Fortran kernel matches independent Python evaluation to 1.27e-9 relative |
| direct Fortran `q2d_wfc_mod` M/S (MoS2 12x12 k, q4) | PASS; table matches independent Python `q2d_dipolar.py` to 6.3e-14 relative |
| `epic.x` direct line-12 Q2D (MoS2 q4/q6/q12) | exit 0; writes `mos2.epic.q2d`; `tau.epic.x` consumes it |
| `epic.x` with synthetic 11th-line Q2D M/S table (`si.epa.k`, MPI np=1/2) | exit 0; writes `si.epic.q2d`; MPI reduction path completes |
| `tau.epic.x` with generated `si.epic.q2d` | exit 0; detects and adds the Q2D energy-resolved rate; mobility changes relative to zero-rate baseline |
| local MoS2 M/S export (`q2d_dipolar.py --export-ms`, 12x12 k, q4/q6) | M(q=0)=1, finite S; q2d-only transport convergence table recorded in `docs/Q2D_MOS2_COMPARISON.md` |

The qdir path uses nearest-direction lookup for `epic.x` subtraction; the
angles are resolved at the requested `nmesh` resolution.  Mode ordering is
still the branch order shared with the legacy `.froh` record; explicit
tests should be repeated when a material has crossing/degenerate polar
branches.

### 1.6 Direct Onsager spectral path (optional, checks BoltzTraP curvature dependence)

`qe2boltz-epic.py --onsager` and `tau.epic.x` now support an optional direct
Onsager spectral route in addition to the patched BoltzTraP path:

- The converter expands the irreducible QE NSCF star onto the full uniform
  k mesh, zero-pads the periodic band-energy Fourier grid (`--onsager-refine`,
  default 3), evaluates central-difference Rydberg velocities and curvature
  tensors, and bins `dos`, `sigxx` and scalar `m_eff` on the `epic.g2`
  window (`PREFIX.onsager.*`).  It does not call BoltzTraP or Wannierise.
- `tau.epic.x` auto-detects `PREFIX.onsager.sigxx`/`transdos`/`m_eff` and
  uses them instead of `PREFIX.transdos`/`sigxx`/`curv`; legacy 8-line inputs
  and the BoltzTraP route are unchanged when the onsager files are absent.
- The direct path rejects non-uniform k paths and collinear LSDA (two spin
  channels); spinor/SOC inputs are rejected by default and require the
  experimental `--onsager-allow-spinor` opt-in (see §1.8).

Si benchmark cross-validation (24^3 NSCF, 1e23 m^-3 fixed density, intrinsic
`eph`):

| quantity | direct Onsager | BoltzTraP legacy | difference |
|---|---:|---:|---:|
| common-window DOS integral | 1.65771 | 1.62714 | +1.9 % |
| common-window `sigxx(1,1)` integral | 0.134225 | 0.134154 | +0.05 % |
| mobility at fixed n = 1e23 m^-3 (300 K) | 0.1481 m^2/Vs | 0.1571 m^2/Vs | -5.7 % |
| mobility at fixed mu = 6.5 eV | 0.1483 m^2/Vs | 0.1574 m^2/Vs | -5.8 % |
| carrier density at fixed mu = 6.5 eV | 1.482e22 m^-3 | 9.173e21 m^-3 | +61.6 % |

The density difference at fixed mu is dominated by the band-edge tail and the
different periodic interpolation (direct Fourier refinement vs BoltzTraP
`lpfac=5`); use fixed-doping comparison or denser NSCF grids before trusting
absolute fixed-mu carrier densities from the direct route.  The direct scalar
`m_eff` is approximate and is not a replacement for the signed curvature
tensor in polar/impurity production.  `scripts/validate_onsager_direct.py`
checks the direct files, finite values, tensor symmetry, grid step and
common-window integrals.


### 1.7 AMSET-style external impurity channels and opt-in neutral impurity

The `imp` mode already implements the Brooks-Herring ionized-impurity rate
with Thomas-Fermi screening (`LDm2` from `dn/dmu`), fixed `n_imp` or
charge-neutrality density, and Rydberg-converted effective masses.  This is
the AMSET `IMP` physical channel (AMSET also exposes analytical ADP/POP/PIE
rates; EPIC STAR intentionally keeps the DFPT EPA electron-phonon rate and
does not double-count analytical phonon terms).

Added in this round:

- `epic_type` suffix `-neutral` (combinable with `-alloy`, e.g.
  `imp-alloy-neutral`); old `eph`/`tf-eph`/`imp` inputs remain unchanged.
- Optional third value on line 9: `n_imp eps_r [n_neutral]`; missing third
  value is read as zero so old two-value inputs remain valid.
- Erginsoy (1950) neutral-impurity rate
  `1/tau = 20 eps_r eps0 N_neutral hbar^3 / (e^2 m*^2)` using the
  energy-dependent `m_eff` table, added only in `1/tau_total`.
- Output `prefix.invtau_neutral.dat`; default modes do not emit or add it.
- `scripts/validate_neutral_impurity.py` independently recomputes the SI
  formula from `m_eff.dat` and checks every tabulated energy (Si benchmark,
  `n_neutral = 1e24 m^-3`, `eps_r = 14.323856554`: 398 rows checked, maximum
  relative difference `3.51e-4`, from the legacy Fortran physical constants).
- Regression checks on the official Si benchmark: `imp` with two-value line 9
  reproduces the previous impurity route; `imp-neutral` changes mobility as
  expected (e.g. at mu = 6.50 eV, 0.1390 -> 0.09617 m^2/Vs with
  n_neutral = 1e24 m^-3); `imp-alloy-neutral` parses and runs.
- Boundary: AMSET analytical ADP/POP/PIE rates are not duplicated in
  EPIC STAR.  Piezoelectric long-range scattering remains a separate future
  item because it needs a material-specific piezoelectric tensor/interface
  and has no AMSET numerical benchmark installed here.  The neutral model
  is a scalar effective-mass Erginsoy approximation, not an ab-initio
  defect calculation.


### 1.8 Spinor/SOC production validation

Validated against the matched fully-relativistic PZ/LDA FR-on Si endpoint
(`soc_effect_literature/x000_fr_lip_on`, 300 K, q=4^3, nk=4^3, 24^3 NSCF):

- QE output: 413 irreducible k points, 48 symmetry operations, `noncolin` +
  `spin-orbit` markers, 8 electrons, 16 spinor bands; the converter reports
  `soc=True, noncolin=True` and Kramers pair maximum splitting 0.0 eV.
- `qe2boltz-epic.py --epa-eig` expands to 13824 k points x 16 bands; the
  generated `fr00.epa.eig` is identical (0.0 eV in every band) to the
  reference file, and the written `.energyso` has 413 k headers / 6608
  eigenvalues with `nelec=8.0`.
- Current `epic.x` on the `nspin=4` `fr00.epa.k` completes all 8 q points
  and writes `epic.g2` matching the reference numerically to 1e-8 absolute
  (1.3e-6 relative).
- Current `tau.epic.x` with `gs=1` on the reference spinor spectra reproduces
  the published endpoint mobilities: electron 0.1929 m^2/Vs (1929 cm^2/Vs),
  hole 0.1548 m^2/Vs (1548 cm^2/Vs), with isotropic cubic tensors
  (off-diagonal ~1e-17).
- `scripts/validate_soc.py` checks parser flags, Kramers pairs, spinor
  `nelec/nbnd`, `epa.eig` star expansion/reference comparison, `.energyso`
  k count, `tau` `gs=1`, and optional `epic.g2` reproduction.
- `tau.epic.x` now emits warnings when `energyso` is present but `gs != 1`,
  or scalar `energy` is present with `gs=1`, preventing silent spinor DOS
  double counting.
- Direct Onsager spectra are rejected by default for spinor/SOC inputs:
  Fourier interpolation of individually degenerate Kramers bands produced a
  non-cubic off-diagonal velocity tensor and mobilities (1576 e / 1910 h
  cm^2/Vs vs 1929/1548 from BoltzTraP) in the same endpoint.  The
  experimental `--onsager-allow-spinor` flag exists only for diagnostics;
  production SOC should use the default BoltzTraP/TETRA route.

Remaining SOC boundaries: QE 8 noncollinear meta-GGA is not available;
fully-relativistic pseudopotentials are mandatory; magnetic noncollinear
runs use QE `t_rev` flags but were not production-benchmarked here; the
existing FR-LDA SOC transfer to r2SCAN remains a hybrid correction, not a
direct noncollinear r2SCAN calculation.

### 1.9 Generic multivalley/strain alloy tables and constant-potential mode

The `-alloy` path is no longer limited to the hard-coded SiGe D2/D4/L/G
parameterization:

- `x_Ge table FILE [strain]` reads a small ASCII `EPICSTAR_ALLOY_TABLE_V2`
  table with up to eight arbitrarily named valley species, degeneracies,
  CBM-relative edges, effective masses, non-parabolicity, an
  `S_eV2(initial,target)` channel matrix, a valence `dV_h`, and an optional
  global `alloy_weight` (default `x(1-x)`). The Fortran reader is
  slash-safe for both quoted and unquoted paths. SiGe names select the
  historical Delta/L/Gamma output grouping; arbitrary names write the first
  three species plus total.
- `x_Ge constant U_eV [volume_scale] [alloy_weight]` implements a
  material-agnostic scalar elastic alloy potential using total `transdos`
  DOS; it has no valley or binary-species assumption. `volume_scale` sets
  the per-volume normalization (`1.0` input cell volume, `0.5` for the
  two-atom primitive diamond cell), and `alloy_weight` allows an effective
  multicomponent factor. It is opt-in and additive to the DFPT EPA rate.
- `scripts/export_multivalley_alloy_table.py` writes the SiGe Stage-E table
  (including optional `--alloy-weight` and `--edge-source raw|target`);
  `scripts/validate_alloy_table.py` independently recomputes table rates.
- Cross-check on the x=0.85 VCA benchmark (raw edge source, 599 energy rows,
  1080 rate entries): maximum relative difference between `tau.epic.x` and
  the independent Python table formula was 1.6e-6. A generic renamed-species
  table and the constant-potential input both ran and produced the expected
  total-rate columns; legacy `published`/`r2scan` paths remained unchanged.

### 1.10 Optional k-resolved iterative BTE / MRTA

- Added `scripts/iterative_bte.py`, a self-contained k-resolved companion
  solver consuming a symmetric linearized collision kernel `W_ij` (NPZ) plus
  velocities, weights, occupations and volume.  It computes RTA, MRTA and
  iterative-BTE conductivity/mobility tensors.
- Why a companion tool: the native `epic.g2` tables are energy-averaged and
  do not contain the angular/k-resolved collision operator required for a
  genuine iterative BTE or MRTA correction.  `tau.epic.x` therefore remains
  unchanged SMRTA/CRTA; no silent approximate iterative mode was added.
- Kernel convention: `W_ij = P_ij f_i(1-f_j) = W_ji` in s^-1, source
  `b_i^beta = v_i,beta f_i(1-f_i)`, liability `L=diag(sum_j W_ij)-W`, and
  conductivity `e^2/(kBT V) sum_i w_i v_i,a f_i(1-f_i) chi_i,beta`.
  MRTA uses the angular-weighted diagonal `sum_j W_ij(1-cos theta_ij)`;
  iterative BTE solves the full system with constant-mode gauge treatment.
- Validation (`scripts/validate_iterative_bte.py`, local, no remote jobs):
  - exact two-state backscattering model gives `RTA/RTA = 1`,
    `iterative/RTA = MRTA/RTA = 0.5` (expected rate doubles);
  - isotropic sphere: `MRTA/iterative` agree within 2% at `a=0` and the
    `a=0.5` ratio follows `1/(1-a/3) = 1.2` within 8% on the 512-point
    Fibonacci sphere;
  - random symmetric 20-state kernel: iterative result matches an
    independent dense gauge-fixed solve to `2e-12` max relative difference;
  - non-symmetric kernel is rejected with a ValueError.
- Boundary: a true first-principles iterative BTE/MRTA run still requires a
  k-resolved kernel from a source that retains it (EPW/Perturbo or a future
  k-resolved EPIC output); the companion solver does not generate that
  kernel from energy-averaged `epic.g2` and does not add Wannier overhead to
  the fast native path.  MRTA for inelastic kernels uses the standard
  angular-weighted diagonal convention and should be interpreted accordingly.


### 1.11 Analytical high-throughput mode (P2 #9)

- Added `scripts/analytical_transport.py`, an explicitly approximate
  parabolic-band RTA mode modeled on the lightweight AMSET workflow.  It is
  independent of the DFPT EPA route, never reads `epic.g2`, and raises an
  error if a config sets `dfpt_epa`/`use_dfpt_epa`, preventing accidental
  double counting with periodic DFPT scattering.
- Implemented channels: scalar acoustic deformation potential (ADP), finite
  temperature Fröhlich polar optical (POP) with absorption/emission, Brooks-
  Herring ionized impurity (IMP) with Fermi-surface screening, Erginsoy
  neutral impurity, constant-potential alloy scattering using the same
  volume/DOS convention as the `tau.epic.x constant` mode, and an opt-in
  isotropic scalar screened piezoelectric (PIE) channel (added in a follow-up
  after the initial analytical mode).
- Input is a self-contained JSON material config (bands with effective
  masses/valley degeneracy/edge offsets, dielectric constants, channel
  parameters, T and density arrays); output is JSON and optional CSV with
  fixed-density mobility, chemical potential, conductivity and band metadata.
- Local validation (`scripts/validate_analytical_transport.py`; no remote
  jobs): constant neutral-impurity rate reproduces exact `e*tau/m*` Drude
  mobility at 300/600 K and 1e16/1e20 m^-3 (max relative error 3.6e-4 from
  finite energy-grid integration); POP rate agrees with an independent
  4001-point angular quadrature at 20/50/100 meV to 3e-6; Brooks-Herring
  rate agrees with independent quadrature to 3e-4; PIE rate agrees with
  independent angular quadrature to 5.5e-6; mixed-channel run returns finite
  positive mobility; DFPT EPA combination is rejected.
- Boundary: the model is a screening/order-of-magnitude tool, not a
  replacement for DFPT EPA.  It assumes isotropic parabolic bands,
  intravalley-only channels, no wavefunction overlap, no piezoelectric (PIE)
  full-tensor piezoelectric scattering (only the opt-in isotropic scalar PIE
  approximation is implemented), and no spinor/SOC reconstruction.  AMSET is
  not installed locally, so the validation is against independent SI
  formulas/quadrature rather than a direct AMSET numerical benchmark.


### 1.12 Cross-code validation and regression suite (P2 #10)

- Added `scripts/cross_code_benchmark.py` (schema `EPICSTAR_CROSS_CODE_V1`)
  to compare EPIC STAR values with explicit EPW/Perturbo/Phoebe/AMSET/
  experiment references using numeric, JSON, `*.mobility.dat` and
  `*.sigma.dat` sources, component/energy/density selectors, unit conversion,
  and relative/absolute tolerances.  Missing optional tools marked by
  `requires_code` become explicit `skipped` cases.
- Added `scripts/run_validation_suite.py` (schema
  `EPICSTAR_VALIDATION_SUITE_V1`) to run syntax compilation, iterative-BTE
  validation, analytical-transport validation, cross-code self-test,
  optional external-tool probe and optional manifest comparison.  Data-
  dependent validators are reported as skipped unless called directly.
- Local results (no remote jobs):
  - `cross_code_benchmark.py --self-test`: pass (JSON pass/fail, sigma->mobility
    conversion, missing-tool skip);
  - local manifest comparing `epicstar_smoke/si.mobility.dat` with
    `epicstar_smoke/si.sigma.dat` at `mu=6.92 eV`: pass;
  - suite summary: 5 pass, 0 fail, 6 explicit data-validator skips;
  - tool probe under `--tool-dir /home/wug/QE-dm/bin`: `epic.x`,
    `tau.epic.x`, `frohlich.x`, `pw.x`, `ph.x`, `epw.x` found;
    `perturbo`, `phoebe`, `amset` not found.
- Boundary: no numerical cross-code comparison with EPW/Perturbo/Phoebe/AMSET
  is claimed for this machine because those Python packages are not installed;
  the suite provides the manifest/parsing/probe infrastructure and skips
  unavailable references transparently.  EPW executable availability is
  probed but running a full EPW benchmark remains an explicit external step.

### 1.13 Isotropic piezoelectric channel in analytical mode

- Added opt-in `piezo`/`piezoelectric` channel to
  `scripts/analytical_transport.py` with effective scalar coupling
  `piezo_constant_C_m2`, elastic constant (or density + sound velocity), static
  dielectric in the matrix element and high-frequency dielectric in free-
  carrier screening.
- Formula (SCREENED longitudinal acoustic approximation):
  `Gamma_PIE(E) = e^2 p^2 kBT m* / (4*pi*eps0^2*eps_s^2*C*hbar^3*k) * log(1 + 4 k^2/beta^2)`,
  with `beta^2 = e^2/(eps0*eps_h) * dn/dmu`.  It is a scalar isotropic
  approximation to the cubic piezoelectric tensor and is separate from DFPT
  EPA.
- Validation (`scripts/validate_analytical_transport.py`, local): PIE analytic
  rate agrees with a 200001-point independent angular quadrature of
  `1/(q^2+beta^2)` at 20/50/100 meV to `5.5e-6` max relative difference; mixed
  ADP+PIE+POP+IMP+neutral+alloy calculation returns finite positive mobility.
- Boundary: no full anisotropic piezoelectric tensor orientation average;
  GaAs/SiGe production remains on DFPT EPA; AMSET/Phoebe/Perturbo unavailable
  locally for numerical cross-code comparison.


### 1.14 Consolidated validation, figures, and roadmap

- Added [`docs/VALIDATION_AND_ROADMAP.md`](VALIDATION_AND_ROADMAP.md) with
  the local validation matrix, software positioning table (EPIC STAR/EPW/
  Perturbo/Phoebe/AMSET, with explicit documentation caveats), figures, and
  prioritized remaining improvements.
- Added `scripts/make_validation_figures.py`; it regenerates
  `docs/validation_metrics.json` and three figures:
  `validation_residuals.png`, `validation_coverage.png`, and
  `external_tool_probe.png`.
- Current local evidence (no remote jobs): suite 4 pass / 0 fail / 6 explicit
  data-validator skips; SOC local endpoint check passed with zero failures
  and Kramers splitting 0.0 eV; local EPIC-STAR mobility/sigma consistency
  manifest passed; analytical residuals are 3.64e-4 (constant-tau),
  3.04e-6 (POP), 2.73e-4 (IMP), 5.50e-6 (PIE), and 1.96e-12 (iterative BTE
  dense solve).
- Boundary: external numerical EPW/Perturbo/Phoebe/AMSET comparisons remain
  pending because Perturbo/Phoebe/AMSET are not installed locally and no
  complete matched EPW benchmark was run; the document marks them as pending
  rather than claiming agreement.

### 3.5 2027-01 MPI/I/O hardening (P1 #7 partial)

- **`epic.x` record-index broadcast.** With MPI enabled, rank 0 now scans the
  unformatted `epa.k` record markers once and broadcasts `rec_pos/rec_len`; all
  ranks still open their own stream handle and read only their assigned q
  payloads, but they no longer repeat the full-file metadata scan.  Local
  q8 `fr00` check (2-core RTX 2060 host, two oversubscribed MPI ranks vs one
  rank): output `fr00.epic.g2` and `fr00.epic.F` byte-identical to the serial
  baseline; 2-rank wall 4.08 s vs 4.92 s one-rank on this small local case
  (not a production scaling claim).  The local GPU sparse path also runs after
  the change and matches the host g2 within 1.0e-10 absolute (last printed
  digit only).
- **`tau.epic.x` formatted-reader fast path and multi-block fix.**
  `epic.g2` and `epic.invq2` body records are parsed from a character line
  using the fixed `(3i8, nmodes e18.8e3)` format first, with an automatic
  internal list-directed fallback for legacy/reformatted files.  The old and
  new binaries reproduce the official Si benchmark outputs (sigma, mobility,
  tau, invtau, ncarrier, Seebeck, invtau_imp) byte-for-byte at `nmu=2`; a
  deliberate spacing change in the first g2 body record still parses via the
  fallback and reproduces the same mobilities.  While testing the blocked
  reader, a pre-existing `m_eff_b` allocation leak was found for
  `nmu > 64` in the `imp`/Frohlich/neutral paths: it is now deallocated at the
  end of each `nmu` block.  The local Si `nmu=200` run now completes
  (1.40 s, 2 threads) and reproduces the `nmu=2` endpoint mobilities exactly.
- **Still open:** native MPI-IO collective payload reads, persistent GPU
  device workspaces/custom CUDA launch, `tau.epic.x` MPI/GPU parallelization,
  and a binary cache remain boundaries; the local RTX 2060 (1:32 FP64:FP32)
  confirms the existing host-favored consumer-GPU boundary.
