# EPIC STAR End-to-End Workflow (dm-qe / QE 8 Port)

This document explains the complete workflow implemented by this fork. It is
written for the QE 8 `dm_qe` tree and the patched BoltzTraP 1.2.5. The
shorter build instructions are in [`../README_DMQE.md`](../README_DMQE.md);
the audit findings and validation evidence are in
[`../docs/AUDIT.md`](AUDIT.md).

## 1. What the calculation produces

EPIC STAR computes energy-dependent electron-phonon and impurity scattering
rates and then solves the scalar-relaxation-time Boltzmann transport equation
(BTE). The main stages are:

1. `pw.x` and `ph.x` produce the electronic structure, phonons, and EPA
   electron-phonon matrix elements (`prefix.epa.k`).
2. `epic.x` accumulates the generalized Eliashberg functions
   (`prefix.epic.g2`, `prefix.epic.invq2`, `prefix.epic.F`).
3. `qe2boltz-epic.py` converts a dense NSCF `pw.x` output to BoltzTraP input
   and optionally writes the external eigenvalue file used by `epic.x`.
4. Patched `BoltzTraP` generates `prefix.transdos`, `prefix.sigxx`, and
   `prefix.curv`.
5. `tau.epic.x` reads the transport distribution and Eliashberg functions and
   writes `sigma`, mobility, Seebeck, power factor, and electronic thermal
   conductivity for electron-only, hole-only, and total contributions. With
   the optional `-alloy` mode it also adds elastic Murphy-Armando/Fahy (M-A/F)
   alloy scattering before solving the transport integrals.

The central BTE transport moments are

\[
K^p_{\alpha\beta} = \int \Sigma_{\alpha\beta}(E)
(E-\mu)^p \left[-\frac{\partial f^0}{\partial E}\right] {\rm d}E ,
\qquad
\Sigma_{\alpha\beta}(E) = \bar v^2_{\alpha\beta}(E)\rho(E)\tau(E),
\]

with

\[
\sigma = e^2 K^0,\qquad
\mathbf{S} = \frac{1}{-eT} [K^0]^{-1} K^1,\qquad
\kappa_e = \frac{1}{T}\left(K^2-K^1[K^0]^{-1}K^1\right).
\]

`tau.epic.f90` uses the same formulas with energy in eV (so the numerical
factor from eV to V cancels) and includes the minus sign in the `sigS`
accumulation required by the Seebeck convention of Eq. (14) of Deng et al.,
*npj Comput. Mater.* **6**, 46 (2020).

## 2. Prerequisites and directory conventions

Set the executable paths and launcher for your machine, for example:

```bash
export QE_BIN="${QE_BIN:-/home/wug/QE-dm/bin}"
export BOLTZ_BIN="${BOLTZ_BIN:-/path/to/boltztrap-1.2.5/src}"
export SCRIPT_BIN="${SCRIPT_BIN:-/path/to/EPICSTAR/examples/script}"
export MPIRUN="${MPIRUN:-mpirun}"
export NP="${NP:-2}"
export OMP_NUM_THREADS=1
```

The required binaries are:

- `$QE_BIN/pw.x`
- `$QE_BIN/ph.x`
- `$QE_BIN/epic.x`
- `$QE_BIN/tau.epic.x`
- `$QE_BIN/frohlich.x` (polar materials only)
- `$BOLTZ_BIN/BoltzTraP` (built with both EPIC patches)
- `$SCRIPT_BIN/qe2boltz-epic.py`

The QE8 overlay must be applied and built as described in
[`../README_DMQE.md`](../README_DMQE.md). The QE8 `ph.x` guard allows
`electron_phonon='epa'` with fixed occupations, which is required by the
Si/SiGe workflow.

Pseudopotentials should be norm-conserving or ultrasoft pseudopotentials
supported by QE 8. For a VCA alloy, the virtual UPF must be generated before
the SCF run and its valence electron count and band structure must be checked.
For SOC, use fully relativistic pseudopotentials with
`noncolin=.true., lspinorb=.true.`.

## 3. Choosing grids and convergence settings

A representative production plan for Si/SiGe is:

- SCF/DFPT **q-grid**: start from the irreducible q mesh supported by your
  practical DFPT cost (for example 4x4x4 to 11x11x11 depending on the
  material and available time). EPIC STAR evaluates `epa.k` matrix elements
  on the `ph.x` q grid; the q mesh must be converged for the Eliashberg
  function.
- SCF and phonon k-grid: use a converged electronic k grid for the initial
  SCF/DFPT/EPA stages.
- Dense **NSCF k-grid**: use a converged dense mesh (for production Si/SiGe,
  e.g. 20x20x20-24x24x24 or finer) for the BoltzTraP transport distribution
  and for the optional external `r2SCAN` eigenvalues.  With external
  eigenvalues the grid must contain every `ph.x` k and k+q point: each N_i
  must be a multiple of nq_i and of nk_i (unshifted) or 2*nk_i (shifted,
  k_i=1).  Example: the shipped Si `ph.elph.in` (nk=4, k1=1) uses
  k=(1/8,1/8,1/8), which lies on 24^3 but not on 20^3.
- Energy broadening in `epic.in`: the examples use an electronic Gaussian
  width of 0.2 eV and a phonon width of 0.005 eV; converge these for the
  target material.  The optional 8th input line selects the electronic
  k-space double-delta integration method: `gaussian` (default) or
  `tetrahedron` (linear tetrahedron integration on the uniform k mesh) or
  `tetrahedron-optimized` (QE 20-point optimized tetrahedron stencil).
  In both modes the phonon-frequency q sum uses the line-6 phonon width;
  the electron width is ignored in tetrahedron mode.  Linear tetrahedron
  integration can miss `alpha^2F` between an unsampled band edge and the
  nearest grid energy, especially for gapped systems (the original EPIC
  STAR paper kept Gaussian as its production default; Supplementary
  Note 4), so compare both methods in convergence tests.
- The BoltzTraP energy grid step is fixed by the converter to
  `deltae = 0.0002 Ry`. In eV this is

  \[
  \Delta E_{\rm BoltzTraP} = 0.0002 \times 13.6056919302
  \approx 0.002721138386\ {\rm eV}.
  \]

  The `dE_v` and `dE_c` fields in `epic.in` must have the same magnitudes:
  `dE_v = -0.0002*rytoev` and `dE_c = +0.0002*rytoev`. `tau.epic.x` checks
  this explicitly and stops if the two grids disagree; it maps energies by
  grid index and does not interpolate between different energy steps.

Always perform convergence tests for the electronic k mesh, q mesh, empty
bands, energy widths, and transport k mesh before reporting production
mobilities.

## 4. Step-by-step calculation

### Step 1 - SCF

Run a self-consistent `pw.x` calculation with fixed occupations for the
polar/Frohlich path:

```bash
$MPIRUN -np $NP $QE_BIN/pw.x -in scf.in > scf.out 2> scf.err
```

Typical requirements:

- `occupations='fixed'`
- converged `ecutwfc` and `ecutrho`
- converged k grid
- `prefix` matching all later files
- `verbosity='high'` for the later NSCF output conversion

For a VCA alloy, use the VCA UPF and the same lattice/atomic structure in all
steps. For SOC, set `noncolin=.true., lspinorb=.true.`.

### Step 2 - DFPT and optional Frohlich vertex

Run the DFPT `ph.x` calculation to obtain the phonon perturbation potential
and dynamical matrices:

```bash
$MPIRUN -np $NP $QE_BIN/ph.x -in ph.in > ph.out 2> ph.err
```

For polar materials only, run `frohlich.x` with a small input namelist:

```text
&input fildyn='GaAs.dyn1', asr='crystal', lfroh=.true., nmesh=100/
```

```bash
$QE_BIN/frohlich.x -in froh.in > froh.out 2> froh.err
```

This creates `prefix.dyn1.froh` (legacy spherical average) and
`prefix.dyn1.froh.qdir` (directional mode frequencies and
`|q|^2|g^L|^2` on the `nmesh` Simpson grid).  Si/SiGe is nonpolar; omit this
step and leave the `.froh` filename blank in `tau.epic.x` input.

**2D polar materials (opt-in Q2D long-wavelength path):**

```text
&input fildyn='MoS2.dyn1', asr='crystal', lfroh=.true.,
       lfroh_2d=.true., loto_2d=.true., q2d_s2=0.0/
```

`frohlich.x` writes `prefix.dyn1.froh.q2d` with the slab area, effective
thickness, in-plane \(\alpha^{2D}=c(\epsilon^{\infty}-1)/(4\pi)\) and
mode-resolved in-plane/out-of-plane Q2D strengths; the companion
`prefix.dyn1.froh` has zero 3D coupling.  Append the `.froh.q2d` filename as
the optional **10th line** of `epic.in`; `epic.x` adds the q→0 Q2D contribution
to `g2` using the existing band-overlap weights, and `tau.epic.x` detects the
`.q2d` file so it does not add a 3D Fröhlich rate.  `q2d_s2` is the
out-of-plane `S^2` factor (default 0).  This is a q→0 long-wavelength
completion using the q=0 Gamma modes; band-resolved wavefunction `M/S`
overlaps and a q-resolved 2D Keldysh scattering kernel remain open (see
`VALIDATION_AND_ROADMAP.md` §5).
**Wavefunction-resolved M/S and 2D Keldysh reference:**

```bash
python scripts/q2d_dipolar.py --probe-save --save prefix.save --band-v 13 --k-index 4
python scripts/q2d_dipolar.py --template-q2d prefix.dyn1.froh.q2d \
       --save prefix.save --dyn prefix.dyn1.xml
python scripts/q2d_dipolar.py --update-q2d prefix.dyn1.froh.q2d \
       --save prefix.save --dyn prefix.dyn1.xml --band-c 13 --k-index 4
python scripts/q2d_dipolar.py --self-test
```

`q2d_dipolar.py` computes the atom- and band-resolved overlaps
`M_{\kappa mn}`/`S_{\kappa mn}` directly from QE wavefunction files, sums
the Q2D dipolar vertex over in-plane `G_parallel`, and provides the exact
parabolic 2D Keldysh integral plus a generic periodic-band q-grid rate.
`--update-q2d` writes the mode-level wavefunction `S^2` factors into the
Q2D table consumed by `epic.x`; `frohlich.x`/`epic.x` then use those values
without Wannier projection.  The Fortran production path still uses the
q=0 completion; a full q-resolved 2D kernel inside `tau.epic.x` remains
open and the Python reference is independent of the Fortran transport grid.


### Step 3 - SCF with empty bands

Re-run `pw.x` with the same k grid and a sufficient number of empty bands:

```bash
$MPIRUN -np $NP $QE_BIN/pw.x -in scf.elph.in > scf.elph.out 2> scf.elph.err
```

The number of bands must include all valence and conduction bands needed by
the `epic.x` band-index ranges (`nbnd_min_v`, `nbnd_max_v`, `nbnd_min_c`,
`nbnd_max_c`).

### Step 4 - EPA electron-phonon matrix elements

Run `ph.x` on the same q grid with

```text
electron_phonon = 'epa'
trans = .false.
```

```bash
$MPIRUN -np $NP $QE_BIN/ph.x -in ph.elph.in > ph.elph.out 2> ph.elph.err
```

The output file is `prefix.epa.k`. In the dm-qe QE8 build, the EPA stage uses
the GPU/OpenACC DFPT kernels when available; the log contains
`GPU acceleration is ACTIVE`.

### Step 5 - Dense NSCF

Run a dense `pw.x` NSCF calculation, preferably with `calculation='nscf'` and
`verbosity='high'`:

```bash
$MPIRUN -np $NP $QE_BIN/pw.x -in nscf.in > nscf.out 2> nscf.err
```

NSCF/SCF requirements for the conversion:

- QE prints the Fermi energy or HOMO/LUMO record. A `calculation='nscf'`
  output with `verbosity='high'` is the supported format.
- `verbosity='high'` prints band eigenvalues, crystal-coordinate k points,
  and symmetry operations.
- If using symmetry, the converter parses the QE symmetry operations and
  expands the irreducible k list over the crystal point group and its
  time-reversed images (important for non-centrosymmetric crystals such as
  GaAs).
- Magnetically ordered calculations are detected automatically: QE then
  prints a `Time Reversal 0|1` flag per operation, an operation with
  `t_rev=1` maps k -> -S k, and no global -k images are added (E(k) and
  E(-k) need not be equal).  `--no-time-reversal` only suppresses the
  global -k images of a non-magnetic run.

### Step 6 - Convert the NSCF output

```bash
python qe2boltz-epic.py prefix nscf.out --epa-eig
```

Optional arguments:

```text
python qe2boltz-epic.py PREFIX nscf.out [nbnd_exclude] \
    [--epa-eig] [--epa-eig-file FILE] [--soc] \
    [--no-time-reversal] [--boltz-dir DIR]
```

The converter writes:

- `PREFIX-boltz/BoltzTraP.def`
- `PREFIX-boltz/PREFIX.intrans`
- `PREFIX-boltz/PREFIX.energy` (or `.energyso` for spinor/LSDA data)
- `PREFIX-boltz/PREFIX.struct`
- optionally `PREFIX.epa.eig` (with `--epa-eig`)

Key details:

- Energies printed by QE in eV are written to the BoltzTraP energy file in
  Ry. `--epa-eig` writes the external eigenvalue file in eV because `epic.x`
  divides the values by `rytoev` internally.
- `nbnd_exclude` removes the lowest bands from the BoltzTraP input. The
  external `.epa.eig` file always contains all `nbnd` bands so the band
  indices in `epic.in` continue to match `prefix.epa.k`.
- `--epa-eig` uses the QE output symmetry operations to expand the
  irreducible NSCF k list to its full star and time-reversed images. This is
  required because `prefix.epa.k` contains k and k+q points in the shifted
  `ph.x` grid. For a `nosym`/`noinv` full k grid the star is the identity.
- Collinear LSDA external eigenvalues are not implemented (two spin
  channels are not represented by the single `.epa.eig` format); use scalar
  or SOC/noncollinear runs for the external-eigenvalue workflow.

### Step 7 - Run patched BoltzTraP

```bash
cd PREFIX-boltz
$BOLTZ_BIN/BoltzTraP BoltzTraP.def
```

This creates `PREFIX.transdos`, `PREFIX.sigxx`, `PREFIX.curv`, and related
files. Link or copy the needed files into the directory where `epic.x` and
`tau.epic.x` will run:

```bash
ln -sf PREFIX-boltz/PREFIX.curv     ./PREFIX.curv
ln -sf PREFIX-boltz/PREFIX.sigxx    ./PREFIX.sigxx
ln -sf PREFIX-boltz/PREFIX.transdos ./PREFIX.transdos
ln -sf /path/to/phonon/PREFIX.epa.k ./PREFIX.epa.k
```

### Step 8 - Run `epic.x`

Minimal input:

```text
prefix.epa.k
prefix
epic
6.2586 -0.0027211383860484776 200 1 4
6.6992  0.0027211383860484776 200 5 8
0.2 0.005
```

The seventh line is optional. Leave it blank (or omit it) to use the
eigenvalues stored in `prefix.epa.k`. To override them with dense NSCF
eigenvalues, put the external file name on the seventh line:

```text
prefix.epa.eig
```

The optional eighth line selects the electronic k-space double-delta
integration method: omit it or leave it blank for the default `gaussian`,
or put `tetrahedron` (alias `tetra`) for linear tetrahedron integration, or
`tetrahedron-optimized` (aliases `tetrahedron_opt`, `optimized-tetrahedron`,
`opt-tetra`, `tetra-opt`) for the QE 20-point optimized stencil.  With no
external eigenvalue file, keep a blank seventh line before the method:

```text
6.2586 -0.0027211383860484776 200 1 4
6.6992  0.0027211383860484776 200 5 8
0.2 0.005

tetrahedron
```

Tetrahedron mode uses QE's `opt_tetra_init` on the uniform k mesh stored in
`prefix.epa.k` with the q-specific little group.  It requires the regular
k grid/shift described by the `epa.k` header and rejects non-collinear
magnetic blocks with `nkstot /= 2*nksqtot`; the default Gaussian mode is
unchanged for old 7-line inputs.  For a gapped band, linear tetrahedron
integration can produce zero `alpha^2F` between a band edge not sampled by
the k mesh and the nearest sampled energy, so do not assume it always
improves a coarse-grid mobility without comparing against Gaussian
broadening.  Exact vertical same-band finite-frequency `q=0` transitions
also have zero double-delta weight.

Then run:

```bash
$QE_BIN/epic.x < epic.in > epic.out 2> epic.err
```

`epic.x` writes:

- `prefix.epic.g2` - generalized Eliashberg function
- `prefix.epic.invq2` - long-range `1/q^2` correction table
- `prefix.epic.F` - phonon-broadening helper table

The `dE_v`/`dE_c` signs must be negative for valence and positive for
conduction, and their magnitudes must equal the BoltzTraP energy step
`0.0002*rytoev` in eV. Band-index fields refer to the bands in `prefix.epa.k`.
For polar materials, append the `.froh.qdir` filename as an optional 9th
line to `epic.in`; `epic.x` then removes the q-direction-resolved long-range
term and writes `prefix.epic.qdir` (with `epic.invq2` zeroed).  Use the same
`.froh` file in `tau.epic.x` line 8; the presence of both files selects the
qdir rate automatically.

### Step 9 - Run `tau.epic.x`

Example input for an intrinsic Si calculation:

```text
Si
2
300
6.5 6.51
2
eph
39.14770475

0.0 14.323856554
```

Several things in this input changed or are easy to overlook:

- Line 2 is the spin degeneracy `gs`: use `2` for scalar calculations, `1`
  for LSDA or noncollinear/SOC spinor calculations.
- Line 5 is `nmu [n_carrier]`. If only `nmu` is supplied, the code scans
  chemical potentials between line 4's limits. If a second number is
  supplied, it is a fixed **signed** carrier density in m^-3 (positive
  n-type, negative p-type); line 5 then forces `nmu=1`.
- Line 6 is `crta`, `eph`, `tf-eph`, or `imp`. Append `-alloy`
  (`eph-alloy`, `tf-eph-alloy`, `imp-alloy`) to add elastic
  Murphy-Armando/Fahy alloy scattering and/or `-neutral` (`imp-neutral`,
  `imp-alloy-neutral`, `eph-neutral`) for opt-in Erginsoy neutral-impurity
  scattering. CRTA cannot be combined with alloy or neutral.
- Line 8 is the `.froh` filename for polar materials or a blank line. If the
  corresponding `prefix.dyn1.froh.qdir` and `prefix.epic.qdir` exist, the
  direction-resolved Fröhlich path is used and `epic.invq2` is ignored.
- Line 9 (`n_imp eps_r [n_neutral]`) is required for `tf-eph`, `imp`, and
  `-neutral`; use `n_imp=0` for charge-neutral ionized-impurity density.
  The optional third number is the neutral-impurity density (m^-3); omitting
  it keeps old two-value inputs unchanged. When a `.froh` file is supplied,
  `eps_r=0` may be used as a placeholder and the dielectric constant from
  the `.froh` file is used after it is read.
- For `-alloy` modes add one line containing the composition parameter `x_Ge`
  in `[0,1]`, optionally followed by an alloy parameter-set label, immediately
  after line 8 (`eph-alloy`) or after line 9 (`tf-eph-alloy`/`imp-alloy`).
  Labels are `published` (default; PRB 75 no-SOC hole + PRL 97 electron),
  `published-soc` (PRB 75 SOC-on hole fit for comparison), `r2scan-raw` (aliases
  `r2scan`, `r2scan-relaxed`; relaxed 64-atom HGH-parent r2SCAN raw `N*dE`
  fit), `r2scan-aligned` (relaxed 64-atom far-field aligned fit), or the
  generic `table FILE [strain]` / `constant U [volume_scale] [alloy_weight]`
  forms described below. For example, an intrinsic e-ph plus alloy input using
  the relaxed r2SCAN hole parameterization is:

  ```text
  Si
  2
  300
  6.5 6.51
  2
  eph-alloy
  39.14770475

  0.05 r2scan-raw
  ```

  Alloy modes accept `gs=1` (noncollinear/SOC spinor BoltzTraP DOS; divided by
  two to obtain the PRB 75 per-spin convention) or `gs=2` (scalar). The
  legacy SiGe labels are retained as shortcuts; the model below writes
  `prefix.invtau_alloy.dat`.
- For a material beyond SiGe, the alloy line also accepts two generic forms:

  ```text
  0.5 table /path/to/alloy.table [strain]
  0.5 constant U_eV [volume_scale] [alloy_weight]
  ```

  `table` reads an external multivalley/strain table with arbitrary valley
  species names (up to 8), degeneracies, CBM-relative edges, effective
  masses, non-parabolicity, a channel matrix `S_eV2(initial,target)`, a
  valence `dV_h`, and an optional global `alloy_weight` (default `x(1-x)`).
  The table describes one composition/strain node and `tau.epic.x` checks
  the requested `x` and optional strain against its header. Paths containing
  `/` work with or without quotes. `constant` uses a scalar scattering
  potential `U_eV` with total `transdos` DOS and no valley or binary species
  assumption:
  `Gamma(E) = (pi/hbar) * alloy_weight * (volume*volume_scale) * U^2 * rho(E)`.
  Default `volume_scale=1` uses the input cell volume; set `0.5` for a
  two-atom primitive diamond cell. For non-binary alloys `alloy_weight` can
  be an effective multicomponent disorder weight (e.g. `sum_i c_i(1-c_i)`
  or the pair-weight convention of the chosen model).
- `scripts/export_multivalley_alloy_table.py` writes the table format from
  the Stage-E k.p model; `scripts/validate_alloy_table.py` independently
  recomputes the table rates from the table and transport files and checks
  the Fortran output.
- In CRTA mode no scattering-rate arrays exist, so `tau.dat` and
  `invtau.dat` are not emitted. The `.epic.g2` header is still read for the
  VBM/CBM band edges.  CRTA sigma, mobility, PF and kappa_e are per unit
  relaxation time (multiply by tau in s); the Seebeck coefficient is
  tau-independent.
- The transport window ends at the last tabulated `epic.x` energy
  (`nev-1`/`nec-1` steps from the band edge); choose `N_v`, `N_c` in
  `epic.in` so the window covers several k_BT plus the Fermi-level range.
- Legacy `.froh` (without qdir) requires `prefix.epic.invq2` (written by
  `epic.x`), which
  removes the long-range LO part from g2 before the analytic Frohlich term is
  added; `tau.epic.x` stops if it is missing.

 Run:

 ```bash
 $QE_BIN/tau.epic.x < tau.in > tau.out 2> tau.err
 ```

 ### Direct Onsager spectra (optional, no BoltzTraP)

For cases where the BoltzTraP curvature/velocity interpolation path is not
available or must be cross-checked, `qe2boltz-epic.py --onsager` writes a
direct spectral set from the same dense NSCF eigenvalues. Run it **after
Step 8** because the energy grid is read from `PREFIX.epic.g2`:

```bash
python qe2boltz-epic.py PREFIX nscf.out --onsager \
    --epic-g2 PREFIX.epic.g2 --onsager-refine 3 --onsager-dir .
```

It writes:

- `PREFIX.onsager.transdos` - direct density of states (states/Ry/spin),
- `PREFIX.onsager.sigxx` - direct velocity-tensor DOS (`v_i v_j` weighted),
- `PREFIX.onsager.m_eff` - energy-bin scalar effective mass (m_e).

`tau.epic.x` automatically selects these files when `PREFIX.onsager.sigxx`
exists in its run directory; otherwise it keeps the legacy BoltzTraP
`PREFIX.transdos`/`PREFIX.sigxx`/`PREFIX.curv` path unchanged. The direct
route:

- expands the irreducible QE k list over its crystal symmetries and time
  reversal onto a uniform full mesh;
- uses periodic Fourier zero-padding (`--onsager-refine`, default 3) to
  evaluate smooth central-difference velocities and curvature without
  Wannier projection or a BoltzTraP call;
- uses the Rydberg atomic velocity convention and the same energy-grid
  normalization as the BoltzTraP `sigxx` path.

Requirements and limits:

- NSCF k points must form a complete uniform mesh (bands/path outputs are
  rejected); not implemented for collinear LSDA (two spin channels).
- Direct m_eff is an energy-bin scalar approximation; the legacy `curv`
  tensor remains the default for polar/impurity production until the direct
  mass is converged.
- Spinor/SOC inputs are **rejected by default** in `--onsager` mode:
  Fourier interpolation of individually Kramers-degenerate bands is not
  production-validated (it can distort the velocity tensor).  Use the
  BoltzTraP/TETRA route for SOC; `--onsager-allow-spinor` is an explicit
  experimental opt-in.
- The direct carrier density above a band edge is more sensitive to the
  interpolation than BoltzTraP's `lpfac` Fourier grid. In the Si benchmark
  (24^3 NSCF, fixed carrier density 1e23 m^-3, intrinsic e-ph) direct
  mobility is 0.1481 m^2/Vs vs 0.1571 for BoltzTraP (-5.7 %);
  common-window spectral integrals agree to 1.9 % (DOS) and 0.05 %
  (`sigxx`). At fixed chemical potential 6.5 eV the carrier density differs
  by a factor 1.62 because it is dominated by the band-edge tail.
- `scripts/validate_onsager_direct.py` checks grid/format, positivity,
  symmetry, and integrated DOS/`sigxx` against legacy files. No AMSET or
  Phoebe run is implied by this check; QE/BoltzTraP and the direct route
  are the two cross-validated paths.

### M-A/F alloy scattering (optional)

The `-alloy` modes implement the elastic alloy-disorder scattering
parameterizations of Murphy-Armando, Fahy, and co-workers for Si1-xGex:

- Conduction electrons use the Delta-valley intravalley and g/f intervalley
  matrix elements from PRL 97, 096606 (2006), Eq. (1) and Table II. With
  the six equivalent Delta valleys and the spin-resolved BoltzTraP DOS, the
  rate is

  \[
  \Gamma_\Delta(E) = \frac{2\pi}{\hbar} x(1-x)\frac{a_0^3}{8}
  \left(|V_\Delta|^2+|V_{\Delta g}|^2+4|V_{\Delta f}|^2\right)
  \frac{\rho_\Delta(E)}{6},
  \]

  where `x = x_Ge`, `a0^3/8 = volume/2` for the two-atom primitive diamond
  cell, and `rho_Delta(E)` is the spin-resolved total Delta DOS from
  `prefix.transdos`. The four perpendicular f-type valleys and the single
  opposite g-type valley are included explicitly; the Delta-L/L channels
  are not included because `transdos` is not valley-resolved and L valleys
  are remote for `x_Ge <= 0.30`.
- Valence holes use the light-/heavy-hole expression from PRB 75, 155201
  (2007), Eq. (6),

  \[
  \Gamma_v(E) = \frac{\pi}{\hbar} x(1-x) a_0^3
  |\delta V|^2\left[\rho_+(E)+\rho_-(E)\right],
  \]

  with a selectable `dV_h(x)` fit:
  - `published` (default): scalar-relativistic (SOC-off)
    `dV = 0.1250*x^2 - 0.0787*x + 0.6992 eV` (PRB 75);
  - `published-soc`: PRB 75 SOC-on fit, intended for `gs=1` spinor DOS
    `dV = 0.1662*x^2 - 0.1061*x + 0.8049 eV` (sensitivity comparison);
  - `r2scan-raw`/`r2scan`/`r2scan-relaxed`:
    `dV = -0.01569828*x^2 + 0.04229629*x + 0.71739845 eV` (fully
    relaxed 64-atom HGH-parent r2SCAN raw `N*dE` fit);
  - `r2scan-aligned`:
    `dV = 0.25253308*x^2 - 0.15827573*x + 0.65218451 eV` (same cells after
    far-field alignment; finite-size/alignment systematic documented in
    `ALLOY_R2SCAN_SUPERCELL.md`).

  **Hole prefactor normalization:** PRB 75 Eq. (6) prints `a0^3/8`, but its
  Fig. 1 rates and Fig. 2 alloy-limited mobilities are reproduced only by
  the conventional-cell volume `a0^3 = 4*volume` (8x the printed
  `a0^3/8`). Direct evaluation of the literal printed prefactor gives
  alloy-limited mobilities ~8x too large and total p-type mobilities ~3x
  above PRB 75 and experiment. `tau.epic.x` uses the figure-consistent
  `a0^3` normalization for holes; n-type rates keep the PRL 97 `a0^3/8`
  normalization, which reproduces PRL 97 Fig. 2.
  The LH+HH DOS sum is read directly from `transdos` per spin; the split-off
  band and additional non-parabolic corrections are not added separately.
  The n-type `V_Delta`, `V_Delta_g`, and `V_Delta_f` coefficients remain the
  published PRL 97 Table II values for all labels; they have not been
  re-extracted with r2SCAN.
- The composition factor `x(1-x)` is applied once in the legacy labels; in
  `table` mode the header `alloy_weight` is used (default `x(1-x)`); in
  `constant` mode the optional `alloy_weight` (default `x(1-x)`) is used.
  The elastic rate is added to the SMRTA total rate
  (`1/tau = sum_i 1/tau_i`), not to mobility. Legacy
  `prefix.invtau_alloy.dat` records `mu (eV)`, `E (eV)`, `P_intra`,
  `P_inter_g`, `P_inter_f`, and `P_total`; table mode records SiGe grouped
  channels (`Delta=D2+D4`, `L`, `Gamma`, total) or the first three arbitrary
  table species plus total; constant mode records `P_alloy` and `P_total`.
  The header records the active model and provenance.
- `x_Ge=0` or `x_Ge=1` gives zero alloy rate in legacy/constant modes unless
  an effective multicomponent `alloy_weight` is supplied. The legacy electron
  model assumes cubic degenerate Delta valleys and is intended for Si-rich
  `x_Ge <= 0.30`; the code warns for larger `x_Ge`. The `table` mode removes
  the valley/binary assumption; `constant` removes both valley and
  matrix-element assumptions at the cost of a scalar potential.

#### Re-extracting the p-type `dV` parameter with r2SCAN supercells

The `published` M-A/F parameters remain the default when no label is given.
QE `pw.x` r2SCAN supercells have now re-extracted the p-type matrix element
`dV` following PRB 75, 155201 (2007), Eq. (4) and Eq. (6), and the relaxed
64-atom fit is installed as the optional `r2scan-raw` / `r2scan-aligned`
labels in `tau.epic.x`:

1. Validate matched scalar-relativistic Si/Ge pseudopotentials and generate
   the VCA host UPF with `virtual_v2.x`; run a 2-atom Si/Ge/VCA check with
   `input_dft='r2scan'` and Libxc enabled.
2. Relax substitutional Si/Ge defect supercells and their VCA hosts with
   `pw.x` (no `ph.x` step is involved, so the QE 8 meta-GGA `ph.x` guard is
   not triggered).
3. Extract the aligned VBM shift `dE^A`, form
   `dV^A ≈ N dE^A` and `dV(x) = dV^Ge(x) - dV^Si(x)`.
4. Validate with a reference-functional comparison against the PRB 75 no-SOC
   trend, then converge cutoff, k grid, relaxation, potential alignment, and
   supercell size (16-atom pilot, 64-atom production, 128-atom spot check).
5. Fit `dV(x)` on the agreed composition points `x=0.0, 0.1, 0.2, 0.3` and add
   it as separately labelled optional parameter sets in `tau.epic.x`:
   - `r2scan-raw` (`r2scan`/`r2scan-relaxed`):
     `dV = -0.01569828*x^2 + 0.04229629*x + 0.71739845 eV`;
   - `r2scan-aligned`:
     `dV = 0.25253308*x^2 - 0.15827573*x + 0.65218451 eV`.

The complete protocol, relaxed 64-atom results, equations, workspace layout,
remaining supercell caveats, and benchmark mobility recalculation are in
[`docs/ALLOY_R2SCAN_SUPERCELL.md`](ALLOY_R2SCAN_SUPERCELL.md) sections
6.7–6.9. The n-type `V_Delta`, `V_Delta_g`, and `V_Delta_f` coefficients are
not re-extracted with r2SCAN and remain the published PRL 97 values. The
benchmark mobility recalculation is a parameter-set regression on fixed Si
benchmark transport data, not a converged SiGe production mobility.

References:

- F. Murphy-Armando and S. Fahy, *Phys. Rev. Lett.* **97**, 096606 (2006),
  <https://doi.org/10.1103/PhysRevLett.97.096606>.
- S. Joyce, F. Murphy-Armando, and S. Fahy, *Phys. Rev. B* **75**, 155201
  (2007), <https://doi.org/10.1103/PhysRevB.75.155201>.
- F. Murphy-Armando and S. Fahy, *Phys. Rev. B* **78**, 035202 (2008),
  <https://doi.org/10.1103/PhysRevB.78.035202>.

## 5. VCA, r2SCAN, and SOC

### VCA

1. Generate the virtual pseudopotential with `virtual_v2.x` using two
   pseudopotentials with compatible core/valence/projector structure.
2. Validate the virtual UPF: electron count, valence configurations, band
   structure, and lattice constant must be sensible for the target alloy.
3. Use the same VCA pseudopotential for SCF, DFPT, EPA, and NSCF. The
   converter writes the QE `number of electrons` as a real-valued BoltzTraP
   `nval`; fractional electron counts are supported by BoltzTraP's
   `bandana`/transport logic.
4. For a VCA with a different valence electron count than a pure endpoint,
   keep the same `nbnd`/band-index conventions across all stages.

### r2SCAN

QE 8 `ph.x` does not implement meta-GGA phonon derivatives and stops for
r2SCAN/hybrid functionals. The supported workflow in this repository is the
mixed-functional workflow:

1. Run PBE SCF/DFPT/EPA (or another functional supported by `ph.x`) to
   produce `prefix.epa.k`.
2. Run the dense NSCF with `input_dft='r2SCAN'` (with Libxc enabled in
   dm-qe).
3. Convert the r2SCAN NSCF output with `--epa-eig`.
4. Add the external eigenvalue filename as line 7 of the `epic.x` input.

The resulting Eliashberg functions combine PBE electron-phonon matrix
elements with r2SCAN band energies. Label the result as a mixed-functional
result, not as a pure r2SCAN DFPT calculation. A pure r2SCAN phonon
 calculation requires implementing meta-GGA DFPT in QE itself. Static and
 relaxation `pw.x` r2SCAN supercells are supported; the completed p-type
 alloy-parameter re-extraction is documented in
 [`ALLOY_R2SCAN_SUPERCELL.md`](ALLOY_R2SCAN_SUPERCELL.md) and installed as
 `r2scan-raw`/`r2scan-aligned` labels in `tau.epic.x`.

### SOC

1. Use fully relativistic pseudopotentials.
2. Set `noncolin=.true., lspinorb=.true.` in the QE inputs.
3. `qe2boltz-epic.py` detects `with spin-orbit` output, writes
   `prefix.energyso`, and writes spinor band energies in `--epa-eig`.
   `--soc` can force spinor handling if a custom output lacks the marker.
4. Set `gs=1` in `tau.epic.x` input. `tau.epic.x` warns if `energyso` is
   present with `gs != 1`, or if scalar `energy` is present with `gs=1`.
5. For non-magnetic SOC, time-reversed star expansion is valid; for magnetic
   SOC runs the converter uses QE's per-operation `t_rev` flags (no option
   needed) and `epic.x` passes the `t_rev` flags from `epa.k` to the
   symmetrization.  Verify the k-point matching against the actual `epa.k`.
6. Run the SOC validator before production:

   ```bash
   python scripts/validate_soc.py --nscf-out nscf.out \
       --epa-eig fr00.epa.eig --reference-eig reference/fr00.epa.eig \
       --energyso fr00.energyso --tau-input tau_eph.in \
       --epic-g2 fr00.epic.g2 --reference-g2 reference/fr00.epic.g2
   ```

   It checks `soc/noncolin` detection, Kramers pair splittings (non-magnetic
   runs), spinor `nelec`/`nbnd`, external eigenvalue star expansion, the
   `.energyso` k count, the `tau.epic.x` spin degeneracy and optional
   reference `.epa.eig`/`.epic.g2` files.

## 6. Output files and conventions

`epic.x` outputs:

- `prefix.epic.g2`: header (`nwin, nmodes`), valence/conduction energy-window
  headers, branch-averaged phonon frequencies in cm^-1, then
  `gavg(nu, kk, jj, ii)` records.
- `prefix.epic.invq2`: long-range `1/q^2` table in the same layout.
- `prefix.epic.F`: phonon-broadening helper table.

`tau.epic.x` outputs (including electron-only `e.` and hole-only `h.` files):

- `prefix.ncarrier.dat`: `mu`, positive electron concentration `n_e`, and
  positive hole concentration `n_h` (all in m^-3).
- `prefix.tau.dat` and `prefix.invtau.dat` (SMRTA modes only): scattering
  lifetime and mode-resolved rates.
- `prefix.invtau_imp.dat` (`imp` mode only): Brooks-Herring ionized-impurity
  rates (AMSET-style external channel).
- `prefix.invtau_neutral.dat` (`-neutral` modes): Erginsoy neutral-impurity
  rates, computed with the optional `n_neutral` on line 9.
- `prefix.invtau_alloy.dat` (`-alloy` modes): elastic M-A/F alloy rates
  (`P_intra`, `P_inter_g`, `P_inter_f`, `P_total`) in s^-1.
- `prefix.TFlength.dat` (`tf-eph`/`imp`): Thomas-Fermi and Debye screening
  lengths.
- `prefix.sigma.dat`, `prefix.Seebeck.dat`, `prefix.PF.dat`,
  `prefix.mobility.dat`, `prefix.kappa.dat` and corresponding `e.`/`h.`
  files.

Conventions implemented in the current port:

- `n_e` and `n_h` are both positive carrier concentrations in m^-3.
- `ntot = n_e + n_h` is the total carrier concentration used by the combined
  mobility and Debye length.
- Combined mobility is the conductivity divided by `e*(n_e+n_h)`; electron
  and hole mobilities are the separate positive quantities
  `sigma_e/(e n_e)` and `sigma_h/(e n_h)`.
- Seebeck coefficients follow paper Eq. (14): n-type electron contributions
  are negative and p-type hole contributions are positive.
- Tensor columns are written in the header order `xx, xy, xz, yy, yz, zz`.
  The output loops use the upper-triangle indices, which matters for the
  generally non-symmetric Seebeck matrix.
- `m_eff.dat` reports the effective mass in electron-mass units; indefinite
  curvature is assigned zero rather than producing NaN/Inf.

## 7. GPU / parallelism and performance

### QE stages

`pw.x` and `ph.x` use the dm-qe CUDA/OpenACC build. For a production run on
multiple GPUs, launch one MPI rank per GPU with the appropriate
`CUDA_VISIBLE_DEVICES` mapping and `--bind-to`/thread settings. Confirm the
log contains `GPU acceleration is ACTIVE`; the active production job on this
machine uses this path.

### `epic.x`

The electronic Gaussian table and `el_ph_abs` table builds have OpenACC
regions when compiled with `-acc`. The dominant Gaussian scattering
reduction runs on the host because it calls `symdyn_munu_new` per energy
pair. It is memory-bounded and blocked over k points and energy rows:

* `EPIC_MAX_MEM_MB` (default `1024`) budgets the host workspace for the
  temporary `el_ph_abs` k chunk, accumulated pair matrices, and per-thread
  weight vectors; set `EPIC_VERBOSE=1` to log the chosen `kchunk`/`jjblock`.
* `EPIC_USE_BLAS=0` (default) applies only nonzero Gaussian weights
  (direct sparse update; bitwise reference and fastest on production SiGe
  grids); `EPIC_USE_BLAS=1` selects dense host BLAS `zgemv`. The optional
  `EPIC_USE_GPU_CONTRACT=1` path uses the compact sparse FP64 CUDA kernel
  in `epic_gpu_sparse.cu` (one block per active pair, shared nonzero lists,
  no dense weight matrix/reduction scan). It is opt-in and hardware
  dependent: on L40S q11 is faster than host (4.32 vs 6.87 s end-to-end at
  T96) and q8 is near parity; on RTX 2060 SUPER the host path remains
  faster. See `README_DMQE.md` and `AUDIT.md` for measurements.
* `epa.k` is indexed once through its unformatted record markers; `.epa.eig`
  is hashed once per rank. Host-table build uses OpenMP over the narrow
  band-energy support, `el_ph_win` packing and `el_ph_abs` assembly are
  OpenMP-parallel, and `symdyn_munu_fast` handles small cells
  (`3*nat <= 24`). On the 2xEPYC 9654 / 384-thread CPU host, final q8/q11
  wall times at T96 are 2.13/5.01 s, versus 5.51/11.31 s before the fast
  symmetry path; `F`/`invq2` are bitwise identical and q8 `g2` differs only
  at the `1e-9` print-rounding level (q11 is exact).
* Gaussian mode is OpenMP-parallel over independent energy rows/pairs; with
  host BLAS use `OPENBLAS_NUM_THREADS=1` or `MKL_NUM_THREADS=1` (e.g.
  `OMP_NUM_THREADS=44` on this machine).
* In the normal dm-qe MPI build (`-D__MPI`) the irreducible q blocks are
  distributed round-robin over MPI ranks. Rank 0 reads the input controls
  from stdin and broadcasts them; non-owners skip the large per-q payload
  records; the accumulated `gavg`, `gavg_lr`, `v1`, and `F` are summed with
  `MPI_ALLREDUCE` and only rank 0 writes the output files:

  ```bash
  export OPENBLAS_NUM_THREADS=1
  mpirun -np 2 "$QE_BIN/epic.x" < epic.in > epic.out 2> epic.err
  ```

  All ranks must share the same working directory and readable input file.
  Combine MPI and OpenMP by setting `OMP_NUM_THREADS` per rank. BLAS/MPI
  summation order can change the last printed digits versus the direct
  single-rank path; validate with a convergence/roundoff tolerance.

Tetrahedron mode traverses the full-grid tetrahedra once per band pair,
accumulates contributions into thread-local target buffers, and reduces
them after the loop; its last digits can vary with `OMP_NUM_THREADS`. It
keeps the full `el_ph_abs` table and can require substantial per-thread
memory. On a small Si smoke grid the OpenACC table build gives no speedup
because of accelerator setup. The dominant cost scales as

\[
O(N_q N_E N_\omega N_k^{irr} N_{\rm bnd}^2 N_{\rm ph}^2)
\]

and is discussed in [`AUDIT.md`](AUDIT.md). Avoid assuming GPU speedup for
`epic.x` without measuring the target grid.

### `frohlich.x` and `tau.epic.x`

`frohlich.x` now parallelizes its angular-sample diagonalizations and the
Frohlich-vertex/Simpson-weight pass with OpenMP (`OMP_NUM_THREADS`); the
eigenvector-matching pass remains serial because it carries the previous
direction. It is still a single-process tool and must not be launched under
MPI (all ranks would write the same `.froh` file).

`tau.epic.x` processes chemical-potential samples in blocks of at most 64
and parallelizes the independent sample loops (Fermi/Bose,
carrier/screening densities, inverse scattering rates, Frohlich/impurity
contributions, tau, transport distribution, and conductivity moments) with
OpenMP. This bounds the work arrays to `O(nlines*64)` rather than
`O(nlines*nmu)` while preserving the per-sample energy summation order. The
transport distribution is fused with the moment accumulation and the
long-range `epic.invq2` correction is streamed into `gavg_v/gavg_c`; the
former `tdf` and duplicate `gavg_lr` arrays are gone. File I/O and the final
small matrix operations remain serial; the serial formatted I/O boundary is
documented in [`AUDIT.md`](AUDIT.md). It is not MPI/GPU parallelized.

## 8. Validation checklist

Before trusting a production mobility:

1. Check SCF/DFPT/EPA logs for convergence and the expected number of k/q
   points and bands.
2. Verify `prefix.epa.k` exists and is non-empty, and that the number of q
   points matches the intended q mesh.
3. Verify `nscf.out` has the Fermi/HOMO-LUMO record and `verbosity='high'`.
4. Check `prefix.struct` symmetry operators and k-point count; compare with a
   known reference for the same structure.
5. Confirm `dE_v = -0.0002*rytoev` and `dE_c = +0.0002*rytoev` (matching the
   BoltzTraP grid) in `epic.in`.
6. Check `tau.epic.x` outputs for positive `n_e`, `n_h`, positive electron
   and hole mobilities, finite values, and consistent `PF`/`kappa`.
7. Run a convergence sequence in k/q mesh, empty bands, and Gaussian
   broadening; if using `tetrahedron`, compare against Gaussian on the same
   grid and check that the transport-relevant energies are sampled by the k
   mesh. Compare against available experimental/theoretical data.
8. For `-alloy` runs, confirm `x_Ge=0` gives zero `invtau_alloy.dat` rates and
   reproduces the non-alloy mobility, check that `invtau_alloy.dat` has the
   expected `P_inter_g`/`P_inter_f` channels, and combine scattering rates
   (not mobilities) when comparing scattering mechanisms.
9. Keep mixed-functional (PBE DFPT + r2SCAN bands), VCA, alloy model, and
   SOC labels explicit in the reported results.

For the upstream benchmark files and the differences expected after the
audit fixes, see [`AUDIT.md`](AUDIT.md).

## 10. Optional k-resolved iterative BTE / MRTA

### 10.1 Scope and boundary

`tau.epic.x` uses the energy-averaged generalized Eliashberg functions and
therefore evaluates RTA/SMRTA.  The EPIC STAR energy-averaging step discards
the k- and angle-resolved scattering kernel needed for a true MRTA or
iterative BTE.  Do not infer an iterative correction from `epic.g2` without
additional angular information.

For users who have a k-resolved linearized collision kernel (for example from
EPW/Perturbo, a k-resolved export, or a model calculation), use the optional
companion solver:

```bash
python scripts/iterative_bte.py input.npz --methods rta,mrta,iterative
```

It computes the RTA, momentum-relaxation-time (MRTA) and iterative-BTE
conductivity/mobility tensors in one pass, without modifying the native
fast EPIC STAR workflow or requiring Wannier projection inside EPIC STAR.

### 10.2 NPZ input schema

Required arrays:

| key | shape | meaning |
|---|---|---|
| `energies_eV` | `(nstate,)` | band energy in eV (used to construct Fermi occupation if needed) |
| `velocities_m_s` | `(nstate,3)` | band velocity in m/s |
| `weights` | `(nstate,)` | BZ integration weights; for a full uniform grid `sum(weights)` is the number of represented bands (normally one per active carrier branch) |
| `volume_A3` | scalar | unit-cell volume in Angstrom^3 |
| `occupations` | `(nstate,)` | equilibrium occupation in `[0,1]` (or supply `temperature_K` and `mu_eV` instead) |
| `W_i`, `W_j`, `W_v` | sparse triplets | symmetric linearized collision kernel in s^-1, off-diagonal `i != j` |
| `W` | dense `(n,n)` | alternative to sparse triplets; must be symmetric |

Optional: `temperature_K` (used if `occupations` is absent), `mu_eV`, and
`carrier_density_m3` (overrides the mobility denominator; otherwise
`sum(weights*occupations)/volume` is used).  The diagonal of `W` is ignored
and reset to zero; negative or non-symmetric kernels are rejected.

The kernel convention is

\[
W_{ij}=P_{ij}f_i(1-f_j)=W_{ji},
\]

the symmetric linearized detailed-balance kernel.  With
\(b_i^\beta=v_{i\beta} f_i(1-f_i)\), the solver evaluates

\[
L_{ii}=\sum_{j\ne i}W_{ij},\quad L_{ij}=-W_{ij},\quad L\chi^\beta=b^\beta,
\]

and

\[
\sigma_{\alpha\beta}=\frac{e^2}{k_BT V}\sum_i w_i v_{i\alpha}f_i(1-f_i)\chi_i^\beta.
\]

RTA uses only the diagonal `L_ii`; MRTA uses the momentum-weighted diagonal
`sum_j W_ij (1 - cos theta_ij)`; iterative BTE solves the full `L` matrix
with the constant-mode gauge removed when the kernel conserves particle
number.  A non-zero residual or asymmetry is reported in the JSON output.

### 10.3 Local validation

```bash
python scripts/validate_iterative_bte.py
```

The validation tests an exact two-state backscattering model
(`iterative = MRTA = 0.5 RTA`), an isotropic sphere (`MRTA = iterative` and
the `1/(1-a/3)` angular trend), an independent dense linear solve of a
random symmetric kernel, and rejection of a non-symmetric kernel.  This is
an optional solver; it does not alter the default SMRTA `tau.epic.x` results.


## 11. Optional analytical high-throughput mode (AMSET-style)

`scripts/analytical_transport.py` provides a fast, deliberately approximate
alternate path for screening.  It is **not** the DFPT EPA workflow and never
reads `epic.g2`; a config requesting `dfpt_epa` is rejected.  Use either the
DFPT EPA path (`epic.x` + `tau.epic.x`) or this analytical model, not both
summed together.

### 11.1 Model and input schema

The model assumes isotropic parabolic bands and intravalley RTA scattering.
A JSON config specifies material bands for one or both carriers, dielectric
constants, optional scattering channels, and temperature/density grids:

```json
{
  "material": "example",
  "temperature_K": [300.0, 450.0],
  "carrier_density_m3": [1.0e16, 1.0e18],
  "dielectric": {"static": 11.7, "high_frequency": 10.5},
  "bands": {
    "electron": {
      "spin_degeneracy": 2,
      "bands": [
        {"mass_m0": 0.30, "valley_degeneracy": 1, "edge_offset_eV": 0.0}
      ]
    }
  },
  "scattering": {
    "adp": {"deformation_potential_eV": 8.0, "elastic_constant_GPa": 160.0},
    "piezo": {"piezo_constant_C_m2": 0.2, "elastic_constant_GPa": 160.0},
    "pop": {"frequency_eV": 0.05},
    "imp": {"n_imp_m3": 1.0e22, "charge_state": 1},
    "neutral": {"n_neutral_m3": 1.0e19},
    "alloy": {"potential_eV": 0.5, "alloy_weight": 0.25, "volume_A3": 40.0}
  }
}
```

Run:

```bash
python scripts/analytical_transport.py config.json \
    --carrier electron --output result.json --csv result.csv
```

`adp` uses either `elastic_constant_GPa` or
`density_kg_m3` + `sound_velocity_m_s`; `pop` uses the top-level static and
high-frequency dielectric constants; `alloy` uses the same constant-potential
convention as `tau.epic.x` (`w V U^2` times total per-spin DOS).  Values for
effective masses and deformation potentials must be supplied from a converged
band/DFT calculation; this mode does not infer them from a QE output.

### 11.2 Formulas implemented

The transport calculation solves for the chemical potential at fixed carrier
density using Fermi-Dirac statistics and evaluates

\[
\sigma = \frac{g_s e^2}{3}\int dE\, \sum_i g_i(E) v_i^2(E)\tau_i(E)
\left(-\frac{\partial f}{\partial E}\right),
\qquad \mu_{\rm mob}=\sigma/(e n).
\]

Current channel implementations are:

- acoustic deformation potential:
  \(\tau^{-1}_{ac} = (2\pi/\hbar)(D_A^2 k_BT/C)g_{\rm tot}(E)\);
- polar optical:
  Fröhlich \(1/q^2\) golden-rule rate with angular integration, including
  absorption and emission for a single effective LO frequency;
- piezoelectric acoustic: isotropic scalar screened rate
  \(\tau^{-1}_{PIE}=(e^2 p_{\rm eff}^2 k_BT m^*)/
  (4\pi\epsilon_0^2\epsilon_s^2 C\hbar^3 k)\ln(1+4k^2/\beta^2)\),
  with effective coupling `piezo_constant_C_m2`, elastic constant/velocity and
  high-frequency screening; this is a scalar approximation to the full cubic
  piezoelectric tensor;
- ionized impurity: Brooks-Herring screened Coulomb rate with screening from
  \(\beta^2=(e^2/\epsilon_0\epsilon_s)\,\partial n/\partial\mu\);
- neutral impurity: Erginsoy constant rate
  \(\tau^{-1}=20\epsilon_s\epsilon_0 N_n\hbar^3/(e^2 m^{*2})\);
- constant alloy potential:
  \(\tau^{-1}=(\pi/\hbar)\,w V_{\rm cell}U^2 g_{\rm tot}(E)\).

`scripts/validate_analytical_transport.py` checks the exact Drude
constant-tau limit, independent numerical angular quadratures for POP,
Brooks-Herring and isotropic piezoelectric rates, mixed channels, and the
DFPT-EPA exclusion.

### 11.3 Boundaries

This mode is intentionally approximate and should not be mixed into
first-principles production results.  It omits intervalley/valley-repopulation
scattering, anisotropic warped valence bands, wavefunction overlap integrals,
full-tensor anisotropic piezoelectric scattering (the opt-in `piezo` channel
is an isotropic scalar approximation), and spinor/SOC band reconstruction.
It is suitable for rapid screening and independent order-of-magnitude checks;
quantitative SiGe production remains on the DFPT EPA path.


## 12. Cross-code validation and regression suite

### 12.1 Suite command

```bash
python scripts/run_validation_suite.py \
    --tool-dir /path/to/QE/bin \
    [--manifest cross_code_manifest.json] \
    [--report-json suite.json --report-md suite.md]
```

`run_validation_suite.py` always checks:

- Python syntax of all scripts in `scripts/`;
- `validate_iterative_bte.py`;
- `validate_analytical_transport.py`;
- `cross_code_benchmark.py --self-test`;
- optional external-tool probe for `epic.x`, `tau.epic.x`, `frohlich.x`,
  `pw.x`, `ph.x`, `epw.x`, `perturbo`, `phoebe`, `amset` and common Python
  modules.

Data-dependent validators (`validate_alloy_table.py`,
`validate_frohlich_qdir.py`, `validate_neutral_impurity.py`,
`validate_onsager_direct.py`, `validate_optimized_tetra.py`,
`validate_soc.py`) are explicitly reported as `skipped` in a clean checkout;
run them directly with the corresponding completed calculation directory or
include their results in a benchmark manifest.  A manifest failure or a
required external-code comparison failure returns a non-zero exit status;
missing optional tools are reported as `skipped`.

### 12.2 Cross-code manifest format

`scripts/cross_code_benchmark.py` accepts JSON with schema
`EPICSTAR_CROSS_CODE_V1`:

```json
{
  "schema": "EPICSTAR_CROSS_CODE_V1",
  "cases": [
    {
      "name": "Si electron benchmark",
      "epicstar": {
        "mobility_dat": "run/si.mobility.dat",
        "selector": {"mu_eV": 6.5},
        "component": "xx"
      },
      "reference": {
        "code": "EPW",
        "value": 1213.0,
        "unit": "cm2/Vs"
      },
      "relative_tolerance": 0.10
    }
  ]
}
```

Supported `epicstar`/`reference` sources:

- `value` with `unit` (`cm2/Vs` or `m2/Vs`);
- `json` path + dotted `key` (for example `results.0.mobility_cm2_Vs`);
- `mobility_dat` path + selector (`{"mu_eV": ...}`,
  `{"carrier_density_m3": ...}`, or `{"row": i}`) + tensor component
  (`xx/xy/xz/yy/yz/zz`);
- `sigma_dat` path converted to mobility via
  \(\mu=|\sigma|/(e n)\) (the file must have a non-zero carrier density at
  the selected row).

Relative file paths are resolved relative to the manifest.  A case may set
`requires_code`; if that executable/module is not detected by the probe, the
case status is `skipped` with an explicit reason rather than a false failure.
The report contains all values, relative/absolute differences, tolerances,
metadata, and a Markdown table useful as a regression record.

### 12.3 Known local status and boundaries

The suite and comparator were tested in the local checkout.  The local tool
probe currently finds the QE/EPIC STAR binaries under `/home/wug/QE-dm/bin`
(`epic.x`, `tau.epic.x`, `frohlich.x`, `pw.x`, `ph.x`, `epw.x`); `amset`,
`phoebe`, and `perturbo` are not installed in the local Python environment or
on `PATH`.  No external-code benchmark is fabricated in that situation: the
suite reports these external references as skipped until a manifest with
available outputs/values is supplied.  The cross-code self-test checks
pass/fail/skip handling, JSON parsing, `mobility.dat` and `sigma.dat`
conversion, and tolerance arithmetic.  Data-dependent validators remain
available for direct use on completed calculations.

## 13. Consolidated validation evidence and roadmap

See [`VALIDATION_AND_ROADMAP.md`](VALIDATION_AND_ROADMAP.md) for the current
local validation summary, generated figures, qualitative cross-code
positioning table, and prioritized remaining items.  The machine-readable
metrics are in [`validation_metrics.json`](validation_metrics.json); rebuild
the figures with

```bash
python scripts/make_validation_figures.py --tool-dir /path/to/QE/bin
```

The six data-dependent validators remain directly runnable with completed
run directories; they are not silently treated as passed in a clean checkout.
