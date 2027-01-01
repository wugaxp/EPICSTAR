# r2SCAN Supercell Re-Extraction of M-A/F Alloy Parameters

**Status (2026-12-22): HGH r2SCAN 16/64-atom extraction and full 64-atom
defect relaxation completed; r2SCAN labels installed in `tau.epic.x`.** The
earlier TPSS-parent 64-atom numbers in sections 6.5-6.6 are superseded by the
force-consistent HGH-parent results in section 6.7; section 6.8 supersedes
the constrained-template geometries of 6.7 with full symmetry-preserving
64-atom BFGS relaxations. Section 6.9 records the integration into
`tau.epic.x` as optional `r2scan-raw` and `r2scan-aligned` labels. The
`published` label remains the default when no label is supplied; n-type
alloy channels remain the published PRL 97 values. Section 6.10 quantifies
the electron alloy-scattering effect and audits the n-type supercell
splittings against PRL 97.

**Update (2026-12-29): the `dV_h` fits of sections 6.8-6.9 are superseded by
section 7.** Their composition dependence came from inconsistent cells, and
the `r2scan-aligned` alignment was not converged.

## 1. Goal and scope

Re-extract the p-type alloy scattering matrix element `dV` (also written
`delta V` in the source comments) for Si1-xGex with QE `pw.x` using r2SCAN
supercells, following the procedure of Joyce, Murphy-Armando, and Fahy,
*Phys. Rev. B* **75**, 155201 (2007). The final deliverable is a fitted
function `dV(x_Ge)` and the corresponding updated choice of parameters in EPIC
STAR.

Scope of the first pass:

- p-type, scalar-relativistic (SOC-off), unstrained Si1-xGex;
- substitutional isovalent Si/Ge defects in a VCA host supercell;
- static `pw.x` calculations only: `vc-relax`/`relax` plus SCF/NSCF
  postprocessing;
- no `ph.x` meta-GGA calculation is required. QE 8 `ph.x` explicitly rejects
  meta-GGA functionals, but the supercell extraction route does not use it.

Out of scope for the first pass:

- n-type `V_Delta`, `V_Delta_g`, `V_Delta_f` extraction, which additionally
  requires projecting the six Delta valleys and diagonalizing the defect
  Hamiltonian (PRL **97**, 096606 (2006); PRB **78**, 035202 (2008));
- SOC/spinor defect wavefunctions;
- strained alloys and composition-dependent lattice relaxation beyond the
  chosen VCA lattice;
- adding k-resolved RTA, iterative BTE, or Wannier interpolation to the
  native EPIC STAR alloy workflow; an optional standalone k-resolved
  companion solver (`scripts/iterative_bte.py`) now covers external
  k-resolved kernels without changing the energy-averaged alloy path.

The existing EPIC STAR electron-phonon/transport pipeline is unchanged. The
r2SCAN work only produces a new parameter table for the elastic alloy rate in
`tau.epic.x`.

## 2. Extraction equations

In a host supercell containing `N` atoms, replace one VCA atom by a pure
Si or Ge atom (`A = Si, Ge`). Let `dE^A` be the shift of the valence-band
maximum caused by the substitution after potential alignment. In the
large-supercell limit where the host Gamma-point valence state and the defect
state have overlap near unity,

\[
dV^A \approx N\,dE^A\,|\langle\psi_{0a}|\phi_{0a}\rangle|^2
\approx N\,dE^A ,
\qquad
dV(x) = dV^{\rm Ge}(x) - dV^{\rm Si}(x).
\]

Here `x` is the Ge mole fraction of the VCA host, `N` is the number of atoms
in the supercell (not the number of primitive cells), and `dV` has units of
energy. The sign convention must be kept identical for both substitutions;
the scattering rate uses `(dV)^2`. For a host with composition `x`, both a
VCA+Ge-defect cell and a VCA+Si-defect cell are needed at intermediate `x`.
At `x=0`, the `Si` defect is the pure-Si host; at `x=1`, the `Ge` defect is
the pure-Ge host.

The p-type alloy rate used by EPIC STAR follows PRB 75, Eq. (6).  The
figure-consistent production normalization is

\[
\Gamma_v(E)=\frac{\pi}{\hbar}x(1-x)a_0^3
|\delta V|^2\left[\rho_+(E)+\rho_-(E)\right],
\qquad
a_0^3=4\,V_{\rm prim}=8\frac{a_0^3}{8}.
\]

The paper prints `a0^3/8`, but its Fig. 1 rates and Fig. 2 alloy-limited
mobilities (and experimental p-SiGe agreement) require the 8x-larger
conventional-cell prefactor above; the literal printed value gives
alloy-limited mobilities ~8x too high.  `tau.epic.x` uses this
figure-consistent `a0^3` prefactor for holes; electron rates keep `a0^3/8`.

The composition factor `x(1-x)` is already outside `dV` and must not be
included again during the supercell extraction. The existing no-SOC fit is

\[
dV_{\rm pub}(x) = 0.1250x^2 - 0.0787x + 0.6992\ {\rm eV}
\]

and is the reference point for checking the extraction workflow, not a
requirement that r2SCAN produce the same number.

## 3. Candidate workflow

```mermaid
flowchart TD
    A[2-atom Si/Ge/VCA validation] --> B[Generate matched scalar-relativistic r2SCAN VCA UPFs]
    B --> C[16-atom pilot: x=0 and x=0.30]
    C --> D[Compare LDA/PBE extraction with PRB 75 trend]
    D --> E[64-atom production: fit x=0..0.30]
    E --> F[128-atom spot-check of size convergence]
    F --> G[Fit dV(x) and add optional parameter set]
```

### 3.1 Pseudopotentials and VCA host

Two candidate parent-pseudopotential sets were examined locally:

- ONCV PBE `Si_ONCV_PBE-1.2.upf` (`z_valence=4`) and
  `Ge_ONCV_PBE-1.2.upf` (`z_valence=14`, with Ge 3d semicore). Linear VCA
  mixing gives fractional `z_valence = 4 + 10x`. For a neutral isovalent
  defect supercell this changes/reaches odd valence counts at some
  compositions (for 16 atoms, the Si/Ge defect cells at `x=0.10` have 79/89
  electrons), so it is not suitable for fixed-occupation defect extraction
  with `virtual_v2.x`; keep it only as a homogeneous-VCA reference.
- The QE meta-GGA TPSS norm-conserving pair `Si.tpss-mt.UPF` and
  `Ge.tpss-n-mt.UPF` has `z_valence=4` for both elements, but it was found
  to violate the r2SCAN force-energy consistency check (a 0.005 A atomic
  displacement changed the energy in the wrong direction). It was replaced
  for production. The same failure was reproduced for ONCV PBE/Ge-low
  pseudopotentials with `core_correction="T"` (NLCC) but no
  `with_metagga_info`/`PP_TAUMOD` data; QE's meta-GGA force path is not
  consistent for those parent pseudopotentials.
- The production parents are the norm-conserving scalar-relativistic
  Hartwigsen-Goedecker-Hutter (HGH) LDA pair `Si.pz-hgh.UPF` and
  `Ge.pz-hgh.UPF` (`z_valence=4`, no NLCC, l_max=2, 3/6 projectors). This is
  the same pseudopotential family used in PRB 75 (ABINIT+LDA, SOC on/off);
  force-energy consistency at 80/320 Ry is verified by a 0.005 A displacement
  test. VCA UPFs `VCA_x01/x02/x03.UPF` were generated with `virtual_v2.x`
  (9 projectors, `z_valence=4`). The production inputs still set
  `input_dft='r2scan'`; the LDA parent provenance is the same as in the
  published HGH benchmark and the HGH-LDA reference calculation in 6.7.

For the production r2SCAN extraction:

1. Generate `virtual_v2.x` host UPFs from the TPSS z=4 pair at
   `x_Ge=0.0, 0.1, 0.2, 0.3` (pure Si for x=0), with pure Si/Ge as defect
   species. Inspect the resulting UPF headers and record the provenance.
2. Run 2-atom Si, Ge, and VCA tests with `input_dft='r2scan'` and Libxc
   enabled. Check total energy, lattice constant, VBM/CBM, and converged
   `ecutwfc`/`ecutrho` before building supercells. (A 2-atom k=2x2x2 test is
   only a smoke check; lattice constants need a converged k mesh such as
   4x4x4 or denser.)
3. Keep QE symmetry enabled explicitly (`nosym=.false., noinv=.false.`) and
   use automatic k-point grids so the full host/defect symmetry is used.
   Verify the printed `Sym. Ops.` count and the reduced k-point count in
   every input; do not use `nosym` or manually expanded k lists unless a
   convergence test requires it. For supercells QE disables fractional
   translations (`This is a supercell, fractional translations are
   disabled`); the 16-atom host and Ge-defect pilot inputs print 24 symmetry
   operations (the symmetry-compatible subgroup; no inversion), and automatic
   k grids are reduced with those operations. Report the actual printed
   operation/k counts rather than assuming all 48 diamond operations survive.
4. Run QE-dm with GPU acceleration (CUDA/OpenACC, two visible GPUs where
   appropriate) but avoid oversubscribing the existing production jobs.
   Record whether a run used GPU or CPU so timings are interpretable.

The existing QE-dm Libxc build and `pw.x` r2SCAN SCF/vc-relax capability are
the relevant infrastructure. A local exploratory input using
`input_dft='r2scan'` is `/home/wug/SiGe_mobility/xGe_000/relax.in`; all new
supercell runs must still verify their own convergence and runtime behavior.
Because meta-GGA `ph.x` is unavailable, do not add phonon steps to this route.

### 3.2 Supercell sizes and sampling

Use the same atom-count sequence as the reference work:

| Stage | Supercell | Purpose | k-point strategy |
|---|---|---|---|
| validation | 2 atoms | Pseudopotential, lattice, cutoff, VCA sanity | convergent primitive grid |
| pilot | 16 atoms | Method and cost test; compare with reference trend | M-A/F used 4x4x4 for 16 atoms; verify equivalent density |
| production | 64 atoms | Main `dV(x)` points | M-A/F used 2x2x2 for 64 atoms; check convergence |
| spot-check | 128 atoms | Supercell-size convergence at selected `x` | start with lowest-cost converged sampling |

The important point is **equivalent Brillouin-zone sampling**, not merely the
number of k points: an `N`-atom supercell has an `N/2` times smaller reciprocal
cell than the 2-atom primitive cell. Use Gamma-centered grids and verify one
representative point against a denser grid. The 16-atom pilot should be used
to benchmark wall time and memory before launching 64- or 128-atom runs.

For each composition, the minimum cell set is:

- one VCA host cell;
- one cell with one host atom replaced by Ge;
- one cell with one host atom replaced by Si.

At `x=0` the Si replacement is the host itself; at `x=1` the Ge replacement is
the host. The supercell geometry and volume must be identical for the host and
both defect cells. For unstrained p-type extraction, relax the defect atom
and its neighbors (and test whether relaxing the host changes the result);
keep the protocol identical across all functional/size comparisons.

### 3.3 SCF, relaxation, and band-edge extraction

For each cell:

1. Relax with r2SCAN (`relax`/`vc-relax` as appropriate) until forces and
   energy are converged. Record whether the cell volume is fixed or relaxed;
   do not compare a relaxed defect cell to an unrelaxed host by accident.
2. Run a converged SCF with enough empty bands for the postprocessing step.
   Use fixed occupations for gapped cells; if a defect state forces smearing,
   record it and keep the same scheme for host and defect.
3. Compute the VBM and the folded Gamma-point valence states with an NSCF or
   `bands` step. Identify the host-VBM-derived state in the defect supercell;
   do not blindly take an arbitrary defect-localized state.
4. Align the defect and host energy zero using the average local potential in
   a far-from-defect region. For a neutral isovalent defect no charged-defect
   correction is required, but the far-field potential alignment is still
   needed when extracting `dE^A`. The local-potential averaging procedure of
   PRB **78**, Eq. (19) is a suitable reference; save the alignment region and
   its average potential in the metadata.
5. Compute `dE^A`, `dV^A ≈ N dE^A`, and `dV = dV^Ge - dV^Si`. Record the
   overlap diagnostic if available; otherwise verify that the result is
   stable with supercell size.

The first production check should use a reference LDA/PBE calculation with the
same supercell, relaxation, alignment, and k/cutoff settings. This isolates
workflow errors from the functional change and allows comparison with the
published no-SOC `dV(x)` curve. r2SCAN values are expected to differ from the
LDA/GW fits and should be reported independently.

### 3.4 Composition points and fitting

For the current low-Ge target (`x <= 0.30`), the agreed composition points are:

- `x = 0.00` (requires the Ge defect only),
- `x = 0.10` (both Si and Ge defects),
- `x = 0.20` (both Si and Ge defects),
- `x = 0.30` (both Si and Ge defects).

Fit `dV(x)` to a quadratic in `x` over this range and report all raw points,
fit residuals, and the admissible domain. If a full-curve comparison with
PRB 75 is needed, extend to the reference five-point set
`x = 0, 0.25, 0.50, 0.75, 1.00` rather than extrapolating a low-x fit. Do not
use a fitted value outside the composition range that was actually tested.

### 3.5 Convergence and acceptance checks

Before using a new fit in EPIC STAR, record and check:

- **Pseudopotential/VCA:** UPF headers, valence charge, `has_so=false`,
  Libxc/r2SCAN settings, VCA composition, and 2-atom bulk sanity.
- **Cutoff:** at least a low/high `ecutwfc`/`ecutrho` check for one supercell;
  meta-GGA runs need a converged real-space/FFT grid as well as wavefunction
  cutoff.
- **k-grid:** compare a denser supercell mesh at one representative point;
  preserve equivalent primitive-BZ density across supercell sizes.
- **Relaxation:** compare unrelaxed and relaxed defect neighbor shells; save
  final forces and total energies.
- **Alignment:** test at least two far-field average regions; the variation
  should be small compared with the reported `dE^A`.
- **Supercell size:** compare 16 -> 64 atoms and, for a selected point,
  64 -> 128 atoms. A practical acceptance target for the final production fit
  is that the 128-atom spot-check changes `dV` by less than about 5% or
  `0.03 eV` (whichever is smaller); if it does not, do not silently use the
  64-atom fit for publication.
- **Composition limits:** at `x=0` and `x=1`, check that only the appropriate
  defect cell contributes; ensure `dV(x)` has no sign discontinuity and that
  `x(1-x)` is not duplicated.
- **Functional comparison:** compare the same supercell protocol for the
  reference functional and r2SCAN; report both the published and newly
  extracted fits.

## 4. Planned workspace and scripts

Supercell runs are workspace data and should not be committed to the source
repository. Use a dedicated working area, for example:

```text
/home/wug/SiGe_mobility/alloy_r2scan/
  pseudos/          matched Si/Ge and VCA UPFs, with provenance
  bulk_2atom/       Si, Ge, x=0.30 VCA checks
  x000/             host/defect cells and extracted dV
  x015/
  x030/
  x128_check/
  scripts/          input generation, XML/potential extraction, fit
  results/          tables, logs, dV(x) fit and metadata
```

Helper scripts added in `scripts/alloy_r2scan/`:

- `make_supercells.py`: build 16-atom (2x2x2 primitive) or 64-atom (2x2x2
  conventional cubic) host/defect geometries and `pw.x` inputs, with
  explicit symmetry flags and metadata;
- `relax_to_scf.py`: copy final relaxed coordinates from a `relax` result
  into a static SCF input for denser k sampling;
- `extract_dv.py`: read `data-file-schema.xml` eigenvalues and Gaussian cube
  `pp.x` local-potential files, identify Gamma-point/global VBM, average
  far-field potentials at several radii, and report raw and aligned `dE`/`dV`;
- `fit_dv.*`: fit `dV(x)`, report residuals and provenance (to be added after
  the production points complete);
- an optional comparison script for reference-functional versus r2SCAN values.

After the fit is validated, add an **optional** parameter selection in
`tau.epic.x` (for example, a named r2SCAN parameter set) while keeping the
published M-A/F default. Update `README.md`, `README_DMQE.md`,
`docs/WORKFLOW.md`, and `docs/AUDIT.md` with the exact coefficients,
supercell/protocol metadata, and validation results. Do not change the
default coefficients until the convergence checks pass.

## 5. Resource plan

The user notes that supercell extraction uses relaxation and electronic SCF
rather than phonons, so it should be substantially cheaper than a DFPT phonon
workflow. It is still not free:

- Start with the 2-atom validation and one 16-atom cell; record wall time and
  memory before submitting a batch.
- Use the QE-dm MPI/OpenMP/GPU setup documented in
  [`../README_DMQE.md`](../README_DMQE.md), explicitly enable the visible
  GPUs (for example two CUDA devices for two MPI ranks), and avoid
  oversubscribing the machine or competing with active production jobs. Keep
  QE symmetry enabled; automatic Gamma-centered k grids should reduce to the
  irreducible set using the printed `Sym. Ops.` group.
- Run only one or two 64-atom cells initially, then scale to the composition
  set after checking convergence and timing.
- Restrict the 128-atom calculation to a spot-check rather than a full
  composition sweep.
- Save XML/log metadata and delete only scratch wavefunctions that are not
  needed for reproducibility; keep the final eigenvalues, potentials,
  structures, and logs.

## 6. Pilot progress (2026-12-21)

The workspace is `/home/wug/SiGe_mobility/alloy_r2scan/` (plus the helper
scripts in `scripts/alloy_r2scan/`). The calculations below used QE-dm's
CUDA/OpenACC `pw.x` with two visible GPUs, two MPI ranks and 24 OpenMP threads
per rank, and QE-reported symmetry was enabled (`nosym=.false.,
noinv=.false.` in the production inputs; the earlier pilot inputs relied on
the default symmetry setting). Lattice/production metadata and all raw files
are kept in the workspace.

### 6.1 Pseudopotentials and 2-atom checks

- ONCV PBE Si (z=4) / Ge (z=14, including Ge 3d semicore) VCA UPFs were
  generated for x=0.1, 0.2, 0.3 as a homogeneous-VCA reference, but are not
  used for the defect cells because the mixed valence count is not
  isovalent (see section 3.1).
- TPSS z=4 NC `Si.tpss-mt.UPF` / `Ge.tpss-n-mt.UPF` VCA UPFs were generated
  for the same composition points. These are the selected isovalent parent
  pair.
- 2-atom r2SCAN static SCF checks at a 4x4x4 Gamma-centered grid (automatic
  k reduction using the crystal symmetries) converged for
  Si and Ge in 7 and 8 iterations, respectively. Their reported HOMO/LUMO
  gaps were 0.9525 eV (Si) and 0.2371 eV (Ge); the low Ge value is recorded as
  a pseudopotential/functional provenance check and should be compared with a
  matched r2SCAN library pseudo later. The 2x2x2 `vc-relax` tests were only
  smoke tests (k=2 is not converged for lattice constants and must not be used
  as production lattice constants). The prior r2SCAN TPSS Si relaxation at
  11x11x11 k gives a0=5.437678 Angstrom and is used as the x=0 lattice scale.

### 6.2 16-atom x=0 host/Ge-defect pilot

The 16-atom cell is the 2x2x2 primitive diamond supercell with a0=5.437678
Angstrom and 64 valence electrons (`nbnd=40` in the pilot inputs). QE reports
24 symmetry operations (no inversion; supercell fractional translations are
disabled by QE) and reduces the automatic Gamma grid to one k point. Both host
and Ge-defect cells ran with GPU acceleration active.

- Host (`x000_host`, Gamma): HOMO/LUMO 6.3199/7.1921 eV; 11 SCF iterations;
  wall time about 144 s (host job started with 24 OpenMP threads).
- Ge defect, unrelaxed ideal positions (`x000_ge`, Gamma):
  HOMO/LUMO 6.3494/7.0822 eV; raw Gamma VBM shift +29.46 meV. Using the
  pp.x `plot_num=11` local potential and the middle far-field radius (2.5
  Angstrom) gives `delta_V_far=+1.08 meV`, aligned `dE=28.38 meV` and
  `dV=16*dE=0.454 eV` (`extract_gamma_unrelaxed.json`). The far-field
  averages at 1.5/2.0/2.5/3.0 Angstrom varied by about +/-2 meV.
- Partial BFGS relaxation: QE's first `relax` run used very small
  line-search steps and did not converge the force threshold; the lowest
  energy geometry reached in the completed trials was `x000_ge_b2` (nearest
  Si neighbor displaced by about 3.3e-4 in supercell crystal coordinates,
  total force about 8e-3 Ry/bohr). Its Gamma SCF gives   HOMO/LUMO 6.3488/7.0624 eV, raw VBM shift +28.90 meV, far-field shift -13.58 meV at
  2.5 Angstrom (1.5-3.0 Angstrom range -2.7 to -13.6 meV), aligned
  `dE=42.48 meV`, and preliminary `dV=16*dE=0.680 eV`
  (`extract_gamma_b2.json`). This originally appeared close to the
  published no-SOC value 0.6992 eV, but it is **not a converged benchmark**
  (see section 6.5): the 16-atom far-field correction is non-plateau and
  the intermediate `pp.x` cube used `plot_num=11` without `V_xc`.
- The BFGS line-search difficulty and the large change between unrelaxed and
  partially relaxed `dV` show that relaxation and potential alignment must be
  converged before these numbers are used to replace any published
  parameter. The next pilot must either use a better convergence protocol
  (e.g. symmetry-adapted/constrained relaxation and a documented force
  threshold) or confirm the force residual is irrelevant to `dV`.

### 6.3 16-atom parameter validation (2026-12-21)

> **Correction (see section 6.5).** The 16-atom `dV` values in this
> subsection (and the b2/u=1.488 values in section 6.2) used
> `pp.x plot_num=11` (`V_bare + V_H`, without `V_xc`) and selected the
> middle far-field radius r=2.5 Angstrom. Those 16-atom values, including
> the apparent agreement `0.697-0.699 eV` with the published 0.6992 eV
> no-SOC value, are **not a converged benchmark**: the 16-atom
> far-field average does not form a plateau at r=2.5 Angstrom and changes
> strongly with small geometry changes. The values are retained below as
> history, but production and interpretation use the corrected analysis in
> section 6.5.

The following checks were performed after the initial pilot. All specified
supercell runs used QE's CUDA/OpenACC `pw.x`, automatic symmetry operations
(24 Td operations for the 16-atom defect/host cells unless noted), and the
TPSS z=4 Si/Ge parent pseudopotentials with `input_dft='r2scan'`.

**Cutoff check (x=0 Ge defect, partially-relaxed b2 geometry).** At
`ecutwfc=80 Ry`, increasing `ecutrho` from 320 to 640 Ry changed the total
energy by 1.14 mRy (basis-set contribution), but the defect-host VBM
difference changed by only 0.004 meV, the selected far-field potential
alignment at r=2.5 Angstrom changed from -13.579 to -13.559 meV, and
`dV=16*dE` changed from 0.67974 to 0.67935 eV (0.00039 eV). The 80/320 Ry
setting is therefore retained for the production dV comparison; the total
energy shift is recorded as a basis-set convergence diagnostic, not as a
failure of the dV convergence.

**k-point check (same b2 geometry, 16-atom supercell).** Automatic
Gamma-centred meshes reduced using the 24 symmetry operations gave:

| Supercell k mesh | irreducible k points | raw Gamma VBM shift (meV) | far-field shift at 2.5 Angstrom (meV) | dV (eV) |
|---|---:|---:|---:|---:|
| 1x1x1 | 1 | +28.905 | -13.579 | 0.67974 |
| 2x2x2 | 3 | +28.029 | -12.180 | 0.64334 |
| 4x4x4 | 8 | +27.689 | -12.113 | 0.63683 |

The 2x2x2-to-4x4x4 change is 0.0065 eV (about 1%), while the
Gamma-only mesh is 0.043 eV (6.7%) away from the 4x4x4 result. The
16-atom reference uses the 4x4x4 value; 64-atom production uses the
2x2x2 automatic mesh following the supercell-size/k-density protocol in
section 3.2, with this ~1% k uncertainty recorded.

**Relaxation and potential alignment.** Standard BFGS and FIRE relaxations
in this 16-atom cell did not reach the requested force threshold because
the residual energy changes near the defect are very small relative to the
line-search/SCF precision; several trial geometries were rejected and the
trust radius collapsed. A controlled energy/force line scan was therefore
used instead. Starting from the b2 geometry, moving every atom 0.0005
Angstrom along its instantaneous force direction changed the energy by
-4.26e-6 Ry and reduced the total force from 0.0080 to 0.0071 Ry/bohr.
A line fit through the b2, negative/positive, and `u=1.488` scan points
placed the energy minimum near `u=1.4`; the `u=1.488` geometry
(`test_force_u15`) gave `dV=16*dE=0.6974 eV` at Gamma/80-320 Ry and is used
as the local relaxation template. The displacement field was decomposed
into symmetry-consistent Td orbits of the first three neighbor shells:

- r=2.355 Angstrom (4 atoms): 0.00690 Angstrom outward;
- r=3.845 Angstrom (12 atoms): 0.00231 Angstrom along the symmetry-allowed
  shell direction (not a simple radial vector);
- r=4.509 Angstrom (12 atoms): 0.00194 Angstrom along the shell direction.

The orbit construction reproduces the full 16-atom u=1.488 displacement
field to <1e-9 Angstrom. The far-field alignment at r=2.5 Angstrom changed
by about -1.34 meV between b2 and the `u=1.488` geometry, corresponding to
~0.021 eV in `16*dE`; this is included in the reported relaxation
uncertainty. The production defect cells use these three Td orbit shells
scaled by the linear VCA response factor `(1-x)` for Ge substitutions and
`-x` for Si substitutions, with all farther atoms at ideal host positions.
This is an explicitly documented local-relaxation approximation; standard
force-converged 64-atom relaxation remains a convergence check, not a claim
that the 16-atom force residual is below the conventional threshold.

**2-atom and VCA lattice checks (k=4).** A direct k=4 vc-relax of Si
converged to a=5.4475 Angstrom (k=4 E-V fit 5.4487 Angstrom; prior
k=11/11/11 Si value 5.437678 Angstrom). The 2-atom Ge vc-relax was not used
because of slow/pathological cell-BFGS convergence; static k=4 energy-volume
scans were used for all compositions. The resulting cubic lattice constants
were: Si 5.4487, VCA x=0.10 5.4719, x=0.20 5.4745, x=0.30 5.4782 Angstrom.
The x=0 production cell retains the more converged k=11 Si value 5.437678
Angstrom; VCA production cells use the k=4 E-V values. The
Ge endpoint with the TPSS z=4 pair is anomalous (E-V curvature predicts
~5.39 Angstrom), so the Ge endpoint is not used as a host in the x<=0.30
production fit and the pseudopotential provenance remains a documented
risk.

**VCA x=0.30 16-atom validation.** Host VCA and Ge/Si defect cells were run
with k=2x2x2 (3 irreducible k points, 24 Td symmetry operations, 58-82 s
per cell on two GPUs). The host HOMO/LUMO was 6.0320/6.9964 eV. The Ge
defect gave raw VBM shift +19.01 meV, far-field shift -3.99 meV at 2.5
Angstrom, aligned dE=+23.00 meV and `dV^Ge=+0.3680 eV`; the Si defect gave
raw VBM shift -10.11 meV, far-field +5.51 meV, aligned dE=-15.62 meV and
`dV^Si=-0.2500 eV`. Thus the workflow prediction at x=0.30 is
`dV=dV^Ge-dV^Si=0.6180 eV` at k=2x2x2 (before the supercell-size
convergence step). This confirms the VCA species/defect signs, symmetry,
electron count, and far-field alignment pipeline for a nonzero composition;
it is not yet the final x=0.30 production parameter.

### 6.4 64-atom production and remaining checks

The 11 production cells (`x=0.0` host/Ge; `x=0.1,0.2,0.3` host/Ge/Si)
were generated in `production_64/` with the Td three-shell displacement
template, 64 atoms, 256 electrons, `nbnd=140`, `k=2x2x2`, `ecutwfc=80 Ry`,
`ecutrho=320 Ry`, explicit symmetry flags, and the VCA/pure pseudopotential
assignments above. The production runner is launched as a supervised service
and performs SCF + `pp.x` total-potential (`plot_num=1`) cubes + dV extraction in composition
order, writing `production_64/results/xNNN_summary.json` and gzip-compressing
cubes after extraction. A second supervised watcher
(`production_64/finalize_when_ready.sh`, copied to
`scripts/alloy_r2scan/finalize_when_ready.sh`) waits for all four composition
summaries and then writes `production_64/results/fit_dV_4points.json` with the
four-point quadratic fit and residuals. The initial x=0 host output confirms 24 symmetry
operations, 4 irreducible k points, and active two-GPU acceleration.
Production extraction uses far-field radii 3.5/4.0/4.5/5.0 Angstrom and
reports the radius spread; the fit will use the four x points with raw
values, residuals, and the documented local-relaxation/k/lattice
uncertainties. A 128-atom spot check and a same-geometry reference-functional
(PBE/LDA) calculation remain recommended before labeling the fit as
publication-grade. The runner/helper script is copied to
`scripts/alloy_r2scan/run_production_64.sh` for reproducibility.

### 6.5 Potential-alignment correction and 16-atom versus 64-atom dV (2026-12-21)

The first 64-atom production extraction used `pp.x plot_num=11`
(`V_bare + V_H`) and gave `dV=0.3466 eV` at x=0.0, much smaller than the
earlier 16-atom values (about 0.64-0.72 eV). Decomposing the result showed
that the factor-two difference is **not** in the raw valence-band shift:

| cell / geometry | raw Gamma VBM shift (meV) | `N * raw shift` (eV) |
|---|---:|---:|
| 16 atoms, unrelaxed, plot_num=1 | 29.459 | 0.471 |
| 16 atoms, partial BFGS step, plot_num=1 | 28.878 | 0.462 |
| 64 atoms, three-shell template, plot_num=1 | 6.884 | 0.441 |

The 16-atom raw shift scales approximately as `1/N` and agrees with the
64-atom raw shift to about 5-7%. Almost all of the factor-two discrepancy
comes from the far-field potential-alignment term:

- 16-atom unrelaxed, `plot_num=1`, r=2.5 Angstrom: `delta_V_far=+1.04 meV`,
  `dV=0.455 eV`;
- 16-atom partial relaxation, `plot_num=1`, r=2.5 Angstrom:
  `delta_V_far=-16.35 meV`, `dV=0.724 eV`; the values at
  r=1.5/2.0/2.5/2.85 Angstrom are `+3.82/-9.07/-16.35/-14.96 meV`,
  i.e. no far-field plateau;
- 64-atom template, `plot_num=1`, r=3.5/4.0/4.5/5.0 Angstrom:
  `delta_V_far=-0.43/+0.66/+1.20/+1.44 meV`, giving `dV=0.364 eV`
  at the middle radius (0.347 eV with `plot_num=11`).

The 16-atom cell is a small non-orthogonal 2x2x2 primitive supercell with
periodic defect images near 7.7 Angstrom; its `r=2.5 Å` region is not an
asymptotic far field, and a tiny atomic displacement changes the averaged
local potential by about 17 meV while the full-cell average changes by
only `1e-4 meV`. Thus the earlier `0.697-0.699 eV` 16-atom value was a
coincidental match to the published 0.6992 eV, not a validation of the
64-atom result. The unrelaxed 16-atom value (`0.455 eV`) is consistent with
the 64-atom raw shift scale.

Corrections applied to the workflow:

- All potential cubes used for `dV` are now `pp.x plot_num=1`, the total
  self-consistent Kohn-Sham local potential `V_bare + V_H + V_xc`; use of
  `plot_num=11` (which omits `V_xc`) is retained only in historical pilot
  files and is not used for new production extraction.
- The 64-atom production runner was updated to write `vtot.cube` and
  rerun `pp.x` for any cell whose existing cube came from `plot_num=11`.
- The 64-atom values (`0.364 eV` at x=0.0 with `plot_num=1`) remain
  conditional: the 64-atom cells use the three-shell Td template from
  the 16-atom partial relaxation, BFGS/FIRE did not reach the force
  threshold, and a full 64-atom relaxation, 128-atom spot check, and a
  same-geometry LDA/PBE reference remain needed before treating the r2SCAN
  fit as publication-grade. In particular, full relaxation of the small
  16-atom cell is dominated by its periodic-image strain and must not be
  used to calibrate the 64-atom far-field alignment.
- A separate 2-atom finite-difference check found that QE symmetry
  operations with fractional translations can change the r2SCAN total
  energy relative to `nosym` (the equilibrium Si cell with 48 operations
  gave -15.74118963 Ry versus -15.74190179 Ry with `nosym`; displaced
  structures with the same k=4 grid agreed). QE explicitly disables
  fractional translations for the 16/64-atom supercells (`This is a
  supercell, fractional translations are disabled`), so the production
  supercell energy/force setup is not affected, but 2-atom symmetric
  r2SCAN checks should be repeated with `nosym` before using them as
  quantitative references.

### 6.6 Completed four-point 64-atom production fit (2026-12-21)

> **Superseded (see 6.7).** The values below use the force-inconsistent TPSS
> parent pseudopotentials and the under-relaxed TPSS 16-atom template
> (`u_shell1=0.0069 A`). They are retained as provenance for the historical
> 0.36-0.40 eV result, not as the current r2SCAN extraction.

The corrected `plot_num=1` production finished all 11 cells:
`x000` host/Ge, and `x010`, `x020`, `x030` host/Ge/Si.  Every cell
converged in 12-19 SCF iterations, used 24 symmetry operations and four
irreducible k points on the 2x2x2 automatic mesh, and ran with two-GPU
acceleration.  The final four-point results are:

| x_Ge | dV^Ge (eV) | dV^Si (eV) | dV = dV^Ge - dV^Si (eV) |
|---:|---:|---:|---:|
| 0.00 | 0.363749 | -- | 0.363749 |
| 0.10 | 0.296778 | -0.092308 | 0.389086 |
| 0.20 | 0.278348 | -0.122205 | 0.400553 |
| 0.30 | 0.260597 | -0.121041 | 0.381638 |

The quadratic fit to `dV = dV^Ge - dV^Si` is

\[
dV(x) = -1.106306\,x^2 + 0.397026\,x + 0.362923\ \text{eV},
\]

with residuals `+0.000826, -0.002477, +0.002477, -0.000826 eV` and
RMS residual `0.001846 eV`.  The output files are
`production_64/results/fit_dV_4points.json` and
`production_64/results/fit_dV_4points.log`.

Far-field checks for the selected middle radius r=4.5 Angstrom:

- Ge-defect `delta_V_far` at r=3.5/4.0/4.5/5.0 Angstrom is
  `-0.43/+0.66/+1.20/+1.44` meV (x=0),
  `-0.52/+0.51/+0.95/+1.25` meV (x=0.1),
  `-0.38/+0.57/+0.89/+1.22` meV (x=0.2), and
  `-0.36/+0.51/+0.74/+1.05` meV (x=0.3);
- Si-defect `delta_V_far` is within `0.1-0.4 meV` for x=0.1-0.3,
  except the x=0.3 range which is `-0.01/-0.22/-0.44/-0.42 meV`;
- the 4.5-to-5.0 Angstrom change in a single Ge-defect `dV` is
  about `0.015-0.021 eV`; the full 3.5-to-5.0 Angstrom radius spread is
  about `0.09-0.12 eV`.  The selected-radius change is comparable to the
  fit residual, while the full radius spread is much larger and remains a
  systematic uncertainty of the far-field alignment.

This fit is **provisional** and is not installed as the default
`tau.epic.x` hole-scattering parameter.  The published M-A/F
`dV_h(x)=0.1250x^2-0.0787x+0.6992 eV` remains the default in
`tau.epic.x`; the r2SCAN value is about 0.36-0.40 eV over this composition
range (roughly half the published no-SOC value), while the raw eigenvalue
scaling agrees with the earlier 16-atom raw values.  The remaining
difference is tied to the documented limitations: the 64-atom production
uses the 16-atom-derived three-shell Td displacement template rather than
a fully relaxed 64-atom geometry, the TPSS z=4 parent pseudopotential
excludes Ge 3d semicore states, and the far-field alignment is sensitive
to the relaxation/size protocol.  A full 64-atom relaxation, 128-atom
spot check, and a same-geometry LDA/PBE reference remain required before
promoting these coefficients to a production r2SCAN parameter set.  In addition, this supercell extraction addresses only the p-type hole
`deltaV`; the n-type electron `V_Delta`, `V_Delta_g`, and `V_Delta_f`
parameters are not re-extracted here.

### 6.7 HGH-parent r2SCAN extraction (current, supersedes 6.5-6.6)

**Pseudopotential and relaxation correction.** The factor-two discrepancy in
6.5-6.6 came from the parent pseudopotential and local geometry, not from a
r2SCAN-vs-LDA effect:

- The TPSS and ONCV-parent NLCC pseudopotentials without `with_metagga_info`
  are not force-energy consistent with QE's meta-GGA path. Replacing them by
  the HGH LDA no-NLCC pair (the PRB 75 family) restores force consistency and
  raises the x=0 raw VBM scaling `N*dE` from 0.441 eV to 0.720 eV.
- A stopped-but-nearly-converged 16-atom HGH r2SCAN BFGS relaxation
  (`Total force = 0.000728 Ry/bohr`) gives shell-1 Ge-Si displacement
  `u = 0.02035 A` (shell-2 0.00075 A, shell-3 0.00053 A), three times the
  under-relaxed TPSS template (`0.0069 A`). The three Td shells were mapped to
  the 64-atom cell with factors `(1-x)` for Ge and `-x` for Si defects.
- The HGH LDA x=0 reference gives raw `N*dE = 0.7170 eV` and far-aligned
  `dV=0.6367 eV` (r>8.25 A), essentially identical to HGH r2SCAN
  (`0.7196`/`0.6676 eV`). The 16-atom HGH r2SCAN raw value is `0.7311 eV`,
  within 1.6% of the 64-atom raw value; its far-field average is
  non-plateau as expected for the small cell.
- **128-atom spot check (HGH LDA, Gamma):** a 128-atom equivalent 4x4x4
  primitive supercell was run with HGH-LDA at Gamma (k=1x1x1) to keep the
  spot-check cost bounded; a 128-atom r2SCAN k=2x2x2 host attempt required
  >7 min for its first SCF iteration and was stopped. The 64-atom
  LDA-Gamma raw value (`0.7132 eV`) agrees with the 64-atom LDA k=2x2x2 raw
  value (`0.7170 eV`) to 0.5%, validating the Gamma comparison. The
  128-atom LDA-Gamma raw value is `N*dE = 0.7231 eV`, i.e. +1.4% versus
  64-atom Gamma and +0.9% versus 64-atom k=2, confirming raw-shift size
  convergence to `0.72 +/- 0.01 eV` from N=16 to N=128. The 128-atom
  far-field potential difference at r>9.5 A is still about 1.8 meV
  (128*1.8 meV = 0.23 eV when subtracted), giving aligned dV~0.49 eV; the
  far-field average therefore remains dominated by the unrelaxed
  long-range displacement/potential tail rather than by a converged
  local-potential plateau. This reinforces that the raw N*dE scaling is
  the robust size-converged observable here and that a full 64/128-atom
  relaxation is needed before using the aligned dV as a precision
  parameter.

**64-atom HGH r2SCAN production.** Eleven cells (`x=0` host/Ge; `x=0.1,0.2,0.3`
host/Ge/Si) were run with `ecutwfc/ecutrho=80/320 Ry`, k=2x2x2 reduced to
four irreducible k points by 24 symmetry operations, 140 bands, and
`input_dft='r2scan'`. Defect cells started from the converged host charge
density/wavefunctions. All converged in 9-13 SCF iterations. Total residual
forces at the templated 64-atom geometries are 0.0055-0.0076 Ry/bohr for Ge
defects and 0.0020-0.0052 Ry/bohr for Si defects (the first-shell Ge force
projects outward by about 0.0016 Ry/bohr); this corresponds to an estimated
`dV` effect of order 0.01-0.02 eV.

Far-field potential differences were evaluated with `pp.x plot_num=1` (total
KS local potential) and averaged outside a sphere of radius 8.25 A around the
defect and all periodic images; radii 8.0-8.75 A vary by 0.02-0.04 eV. The
raw and aligned values (`dV=dV_Ge-dV_Si`) are:

| x_Ge | raw N*dE_Ge (eV) | raw N*dE_Si (eV) | raw dV (eV) | aligned dV_Ge (eV) | aligned dV_Si (eV) | aligned dV (eV) | PRB 75 no-SOC dV (eV) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.7196 | 0 | 0.7196 | 0.6676 | 0 | 0.6676 | 0.6992 |
| 0.10 | 0.6147 | -0.1078 | 0.7225 | 0.6147 | -0.0457 | 0.6605 | 0.6926 |
| 0.20 | 0.5184 | -0.2063 | 0.7247 | 0.5404 | -0.0894 | 0.6298 | 0.6885 |
| 0.30 | 0.4352 | -0.2917 | 0.7269 | 0.4509 | -0.2375 | 0.6884 | 0.6868 |

The raw values fit `dV_raw(x) = -0.01658 x^2 + 0.02921 x + 0.71963 eV`
(maximum residual 0.00012 eV). The aligned four-point quadratic is
`1.645 x^2 - 0.462 x + 0.6733 eV`, but the aligned values scatter by about
`+/-0.03 eV` (x=0.2 is 0.03 eV below the other composition points) because of
the finite 64-atom far-field region, so the aligned result is best quoted as
`dV = 0.66 +/- 0.05 eV` over `0 <= x <= 0.3`. Both the raw and aligned
r2SCAN results agree with the PRB 75 no-SOC HGH benchmark (0.699-0.687 eV)
to within 0.04-0.06 eV; the r2SCAN-vs-LDA difference at x=0 is only
0.003 eV raw / 0.031 eV aligned. This resolves the earlier factor-two
mismatch.

**Remaining caveats (geometry updated in 6.8).** The geometry in this
subsection is the 16-atom-relaxed three-shell template; full 64-atom BFGS
relaxations from these cells are reported in 6.8. The 128-atom check used
HGH-LDA at Gamma for cost reasons (raw-size convergence confirmed, full
128-atom r2SCAN k=2 relaxation not run); SOC is off; and the far-field
potential plateau carries a systematic uncertainty (larger if the unrelaxed
long-range potential tail is subtracted at r>9.5 A in the 128-atom cell).
The published `dV_h(x)=0.1250x^2-0.0787x+0.6992 eV` remains the default in
`tau.epic.x` when no label is supplied. After the full 64-atom relaxation and
128-atom check, the HGH r2SCAN fit is installed as the separately labelled
`r2scan-raw` / `r2scan-aligned` parameter sets; see section 6.9.

Data and scripts (under `/home/wug/SiGe_mobility/alloy_r2scan/`; scripts
copied to `scripts/alloy_r2scan/`):

- `hgh_production_64/`: 11 HGH r2SCAN cells, cubes, and `hgh_dv_summary.json`;
- `scripts/alloy_r2scan/analyze_hgh_dv.py`: extraction and fit;
- `scripts/alloy_r2scan/make_hgh_production_cells.py`: 64-atom input generator;
- `scripts/alloy_r2scan/extract_shell_template.py`: 16-to-64 Td shell extractor;
- `hgh_lda_x000/`: same-geometry HGH LDA reference;
- `hgh_lda_x000_gamma/`: 64-atom LDA Gamma reference;
- `hgh_lda_128_x000/`: 128-atom HGH-LDA Gamma spot check;
- `hgh_pilot16/x000/defect_final/`: 16-atom HGH final-geometry SCF and cube;
- `scripts/alloy_r2scan/shell_template_hgh_x0.json`: 16-atom Td shell template;
- `pseudos/hgh/`: HGH parents and VCA UPFs.

### 6.8 Full 64-atom BFGS relaxation (2026-12-22)

All seven 64-atom defect cells were relaxed directly with QE `calculation='relax'`,
`ion_dynamics='bfgs'`, and the 24 symmetry operations of the Td defect cell;
the ideal high-symmetry host cells have zero forces by symmetry and only serve
as SCF seeds. Settings: HGH-parent r2SCAN, 80/320 Ry, k=2x2x2 (four
irreducible k points), 140 bands, fixed occupations, `conv_thr=1e-8` (QE
automatically tightens the SCF threshold during BFGS to as low as 1e-10 Ry),
`forc_conv_thr=1e-4 Ry/bohr` (except x=0.2 Ge described below),
`etot_conv_thr=1e-5 Ry`, `trust_radius_ini=0.05 bohr`, `trust_radius_max=0.20
bohr`. Defect cells were started from the converged host charge density and
wavefunctions. Full output cubes were generated from the final SCF with
`pp.x plot_num=1`; all relaxation trajectories are in
`/home/wug/SiGe_mobility/alloy_r2scan/hgh_relax_64/`.

| x_Ge | cell | BFGS steps | SCF cycles | final max force component (Ry/bohr) | max atomic displacement (A) |
|---:|---|---:|---:|---:|---:|
| 0.00 | Ge defect | 7 | 8 | 6.4e-5 | 0.0080 |
| 0.10 | Ge defect | 8 | 9 | 6.3e-5 | 0.0063 |
| 0.10 | Si defect | 4 | 5 | 5.1e-5 | 0.0023 |
| 0.20 | Ge defect | 0 | 1 | 1.5e-4 (2e-4 threshold) | 0.0047 |
| 0.20 | Si defect | 4 | 5 | 8.5e-5 | 0.0042 |
| 0.30 | Ge def. | 6 | 7 | 7.1e-5 | 0.0039 |
| 0.30 | Si def. | 6 | 7 | 7.3e-5 | 0.0060 |

The x=0.20 Ge cell required a two-stage treatment: the 1e-4 Ry/bohr BFGS
run reached a geometry with max force ~1.5e-4 but its line search repeatedly
rejected the next trial because of a ~0.6 meV energy non-monotonicity
(consistent with the very flat defect mode and SCF branch noise); starting a
fresh BFGS from the final coordinates with `forc_conv_thr=2e-4` converged in
one SCF cycle (`gradient error=1.5e-4`, `energy error=5.5e-7 Ry`). This is
0.0039 eV/A per force component, below typical 0.01 eV/A relaxation criteria;
all other cells satisfy the stricter 1e-4 Ry/bohr criterion. Relaxation moved
atoms by at most 0.008 A relative to the 16-atom-derived template, confirming
that the template was already close while removing the residual-force
approximation.

The relaxed-cells dV extraction (same host cubes and r>8.25 A far-field
average as 6.7) gives:

| x_Ge | raw N*dE_Ge (eV) | raw N*dE_Si (eV) | raw dV (eV) | aligned dV_Ge (eV) | aligned dV_Si (eV) | aligned dV (eV) | PRB 75 no-SOC dV (eV) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.7174 | 0 | 0.7174 | 0.6526 | 0 | 0.6526 | 0.6992 |
| 0.10 | 0.6132 | -0.1082 | 0.7214 | 0.5713 | -0.0664 | 0.6377 | 0.6926 |
| 0.20 | 0.5186 | -0.2067 | 0.7253 | 0.4933 | -0.1386 | 0.6318 | 0.6885 |
| 0.30 | 0.4331 | -0.2956 | 0.7287 | 0.3935 | -0.2336 | 0.6270 | 0.6868 |

The fully relaxed raw curve fits
`dV_raw(x) = -0.01570 x^2 + 0.04230 x + 0.71740 eV` with maximum residual
3.5e-5 eV, and the aligned curve fits
`dV_aligned(x) = 0.25253 x^2 - 0.15828 x + 0.65218 eV` with maximum residual
1.2 meV. The aligned values are now much smoother than in 6.7 (the x=0.30
aligned value dropped from 0.688 eV to 0.627 eV because full relaxation
changed the far-field potential of the Ge defect; raw values changed by only
0.0002-0.0018 eV). Raw values agree with PRB 75 no-SOC to 0.018-0.042 eV;
aligned values are 0.046-0.060 eV below PRB 75 and the unrelaxed 128-atom
Gamma check gave aligned ~0.49 eV, so the far-field alignment still has the
cell-size/defect-image systematic. The raw N*dE scaling remains the robust
quantity (`0.717-0.729 eV`), while the aligned value should carry at least a
0.03-0.06 eV systematic uncertainty until a fully relaxed larger supercell is
available.

**Remaining checks.** Full 128-atom r2SCAN k=2 BFGS relaxation has not been
run; SOC is off; the x=0.20 Ge cell uses the documented 2e-4 Ry/bohr stopping
threshold. The relaxed fits are now installed as optional parameter sets in
`tau.epic.x` (section 6.9); the `published` label remains the default unless
the user selects an r2SCAN label.

Data and scripts for 6.8 (under `/home/wug/SiGe_mobility/alloy_r2scan/`):

- `hgh_relax_64/{x000,x010,x020,x030}/{host,defect_ge,defect_si}/`:
  relax inputs/outputs, final SCF `vtot.cube`, and XML;
- `hgh_relax_64/relaxed_dv_summary.json`: relaxed dV components and fits;
- `scripts/alloy_r2scan/postprocess_relaxed.py`: pp.x/cube extraction and fit;
- `scripts/alloy_r2scan/run_relax_cell.sh`: single-cell QE relax driver;
- `scripts/alloy_r2scan/prep_from_host.sh`: host-save seed preparation.

### 6.9 EPICSTAR integration, r2SCAN lattice constants, and mobility recalculation

`tau.epic.x` now accepts an optional alloy parameter-set token on the alloy
input line (`x_Ge [label]`):

| Label | Hole `dV_h(x)` (eV) | Notes |
|---|---|---|
| `published` (default if omitted) | `0.1250 x^2 - 0.0787 x + 0.6992` | PRB 75, 155201 (2007) |
| `r2scan-raw` (aliases `r2scan`, `r2scan-relaxed`) | `-0.01569828 x^2 + 0.04229629 x + 0.71739845` | Relaxed 64-atom raw `N*dE` fit; max residual 3.5e-5 eV |
| `r2scan-aligned` | `0.25253308 x^2 - 0.15827573 x + 0.65218451` | Relaxed 64-atom far-field aligned fit; carries finite-size/alignment systematic |

Both r2SCAN labels replace only the p-type hole `dV_h(x)` coefficient;
the n-type `V_Delta`, `V_Delta_g`, and `V_Delta_f` remain the published
PRL 97 Table II values because the n-type channels were not re-extracted
with r2SCAN. The header of `prefix.invtau_alloy.dat` records the active
label and coefficients. Labels are case-insensitive; unknown labels stop
with a nonzero exit code. Old inputs without a label remain byte-identical
to the `published` runs.

**r2SCAN relaxed lattice constants.** Static HGH-parent r2SCAN E–V scans
(`bulk_hgh_sym`, k=6x6x6 SCF, 80/320 Ry) give:

| x_Ge | a0 (Angstrom) | primitive cell volume a0^3/4 (Angstrom^3) |
|---:|---:|---:|
| 0.00 | 5.37381 | 38.796 |
| 0.10 | 5.39851 | 39.333 |
| 0.20 | 5.42145 | 39.837 |
| 0.30 | 5.44278 | 40.309 |

A quadratic fit `a0(x) = -0.0843475 x^2 + 0.25516595 x + 5.3738138 Angstrom`
interpolates the 5% composition grid. The machine-readable table
(`scripts/alloy_r2scan/r2scan_alloy_parameters.json`) gives the points,
fits, and primitive volumes for future EPICSTAR input generation. For the
uniform benchmark data below, the fixed Si benchmark volume was retained
to isolate the parameter change; the r2SCAN volume option is available in
the recalculation script.

**Note (superseded):** the hole values in the table below were produced
before the figure-consistent hole prefactor fix (8x too-weak hole alloy
rate) and are retained only as historical parameter-set regression output.
**Benchmark-level mobility recalculation.** Using the fixed shipped Si
benchmark `transdos`, `sigxx`, and `epic.g2` data (24x24x24 NSCF benchmark,
T=300 K, `eph-alloy`, evaluated in the nondegenerate plateau at `mu=6.5 eV`)
the `tau.epic.x` results for x=0.00–0.30 are:

| x_Ge | electron (cm²/Vs), all labels | hole published | hole r2scan-raw | hole r2scan-aligned |
|---:|---:|---:|---:|---:|
| 0.00 | 1574 | 983.6 | 983.6 | 983.6 |
| 0.05 | 1143 | 756.7 | 745.2 | 781.0 |
| 0.10 | 921.6 | 636.5 | 619.1 | 669.9 |
| 0.15 | 787.7 | 561.7 | 540.5 | 599.4 |
| 0.20 | 699.4 | 511.2 | 487.4 | 551.2 |
| 0.25 | 638.3 | 475.6 | 450.1 | 516.7 |
| 0.30 | 595.0 | 450.1 | 423.4 | 491.5 |

The electron mobility is unchanged across labels because the n-type alloy
parameters remain published. The `r2scan-raw` fit increases `dV_h` by about
2–6% relative to `published` (lower hole mobility by 2–6%), while the
`r2scan-aligned` fit is lower and gives higher hole mobility; the spread
between the two r2SCAN labels is the far-field alignment systematic already
discussed in 6.7–6.8. These calculations use the Si benchmark electronic
structure/phonon matrix elements and are **parameter-set sensitivity and
regression checks**, not converged SiGe VCA production mobilities. Full SiGe
electron/hole production still requires composition-specific VCA r2SCAN
NSCF eigenvalues (or mixed PBE-DFPT/r2SCAN eigenvalues), corresponding
`epic.g2`, and converged k/q meshes. Full output and reproduction:

- `/home/wug/SiGe_mobility/epicstar_r2scan_mobility/{published,r2scan-raw,r2scan-aligned}/xNNN/`
- `mobility_summary.json` and `mobility_summary.csv`
- `scripts/alloy_r2scan/recalc_epicstar_alloy_mobility.py`
- `scripts/alloy_r2scan/r2scan_alloy_parameters.json`

### 6.10 Electron alloy-scattering impact (2026-12-22)

The n-type M-A/F model currently uses the published PRL 97 Table II
coefficients: intravalley `V_Delta`, g-type `V_Delta_g`, and f-type
`V_Delta_f`, with the conduction rate

\[
\Gamma_\Delta(E)=\frac{2\pi}{\hbar}x(1-x)\frac{a_0^3}{8}
\left(|V_\Delta|^2+|V_{\Delta g}|^2+4|V_{\Delta f}|^2\right)
\frac{\rho_\Delta(E)}{6}.
\]

All three channels are active for electron transport in `tau.epic.x`; the
r2SCAN labels in 6.9 currently replace only the hole `dV_h(x)`. To isolate
the electron alloy effect, the fixed Si benchmark was run with `eph` and with
`eph-alloy` at the same volume and temperature (300 K, nondegenerate plateau
at `mu=6.5 eV`):

| x_Ge | electron e-ph only (cm²/Vs) | electron e-ph + alloy (cm²/Vs) | alloy-only estimate (cm²/Vs) | reduction | intra/g/f fraction |
|---:|---:|---:|---:|---:|---:|
| 0.00 | 1574.0 | 1574.0 | inf | 0.0% | 0/0/0 |
| 0.05 | 1574.0 | 1143.0 | 4174.2 | 27.4% | 20.2/19.2/60.6% |
| 0.10 | 1574.0 | 921.6 | 2223.5 | 41.4% | 20.1/19.0/61.0% |
| 0.15 | 1574.0 | 787.7 | 1576.8 | 50.0% | 19.9/18.7/61.3% |
| 0.20 | 1574.0 | 699.4 | 1258.7 | 55.6% | 19.8/18.5/61.7% |
| 0.25 | 1574.0 | 638.3 | 1073.7 | 59.4% | 19.8/18.3/62.0% |
| 0.30 | 1574.0 | 595.0 | 956.6 | 62.2% | 19.8/18.0/62.2% |

The alloy-only estimate is `1/mu_alloy = 1/mu_total - 1/mu_eph`. The
electron alloy rate is dominated by f-type intervalley scattering
(~61-62%), with intravalley ~20% and g-type ~18-19%, which explains why the
f-type matrix element controls most of the electron response. At x=0.05 Ge
alloy scattering already reduces the benchmark electron mobility by 27%, and
near x=0.15 Ge the alloy-limited and e-ph-limited rates become comparable.
These numbers use fixed Si electronic/phonon data and are an **alloy-model
sensitivity test**, not a composition-converged SiGe VCA mobility curve.

A 64-atom HGH-parent r2SCAN relaxed-supercell audit of the folded
conduction manifolds at `X` and `Delta(xi=1/2)` gives off-diagonal splitting
amplitudes close to the PRL 97 curve: at x=0, the Td 1+2+3 defect splitting
gives `V_Delta_g=-0.335 eV` and `V_Delta_f=-0.603 eV` at `X`, and
`V_Delta_g=-0.643 eV`, `V_Delta_f=-0.186 eV` at `Delta(1/2)`. These are within
about 0.03 eV of the PRL 97 LDA/ABINIT points (`~-0.35/-0.57 eV` at X and
`~-0.65/-0.19 eV` at Delta(1/2)); the diagonal `V_Delta` has the same
potential-alignment systematic seen in the p-type extraction (0.06-0.13 eV).
The r2SCAN-vs-HGH-LDA differences at available xi points are small, so the
published n-type coefficients remain a well-supported baseline; a production
r2SCAN n-type fit would still require the 54-atom `xi=2/3,4/3` points and
wavefunction-projected overlaps before changing the default. No unvalidated
n-type r2SCAN label is installed.

Reproduction data and script:

- `/home/wug/SiGe_mobility/epicstar_r2scan_mobility/electron_effect/`
- `scripts/alloy_r2scan/analyze_electron_alloy.py`

### 6.11 VCA r2SCAN production mobilities, 0-30% Ge (2026-12-22)

Composition-specific VCA r2SCAN SCF/NSCF (24x24x24) plus LDA DFPT/EPA
(q=4x4x4), BoltzTraP `lpfac=5`, EPIC STAR and corrected hole alloy rates
were run at x = 0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30 using the linear
experimental Vegard lattice `a(x)=5.43102+0.22689x` Angstrom. Results
(cm^2/Vs, 300 K) are in `/home/wug/SiGe_mobility/vca_r2scan_production/RESULTS.md`,
`mobility_summary.csv`, `mobility_summary.json`.

| x_Ge | e e-ph+alloy | h e-ph+alloy r2scan-raw | h r2scan-aligned | h published | h published-SOC-dV | exp guide e/h |
|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 1720.0 | 1314.0 | 1314.0 | 1314.0 | 1314.0 | 1396/450 |
| 0.05 | 1054.0 | 344.9 | 394.3 | 359.8 | 300.0 | 1180/406.8 |
| 0.10 | 832.8 | 229.5 | 273.9 | 243.9 | 197.5 | 964.5/363.5 |
| 0.15 | 702.0 | 181.5 | 222.8 | 195.5 | 156.4 | 748.8/320.2 |
| 0.20 | 620.4 | 155.2 | 194.6 | 169.1 | 134.4 | 533.0/277.0 |
| 0.25 | 567.9 | 140.1 | 178.3 | 154.0 | 121.9 | 317.2/233.8 |
| 0.30 | 528.2 | 130.8 | 168.1 | 144.7 | 114.2 | 101.5/190.5 |

Electron results agree with the digitized PRL 97 Fig. 2 theoretical curve
within ~10-15% for 5-30% Ge and lie inside its experimental scatter; the
NSM linear electron extrapolation (`1396-4315x`, 101 cm^2/Vs at x=0.30) is
not a reliable high-x benchmark. The `r2scan-aligned` hole curve is +14%,
-2%, -7%, -11%, -13%, -14% relative to the PRB 75 Fig. 2 theoretical total
at x=0.05,...,0.30; `r2scan-raw` is 0 to -33% lower. The aligned values sit
near the lower edge of the polycrystalline experimental scatter. The x=0
hole endpoint (1314) remains the known DFT/EPIC-STAR overestimate (the EPIC
STAR paper reports LDA ~840 vs experiment ~450 cm^2/Vs). The scalar
three-band DOS overcounts thermal valence phase space relative to the SOC
LH+HH model by up to ~1/3 at x=0.30, inflating the raw alloy-only rate and
partly compensating via the lower aligned dV.

**SOC sensitivity (x=0.30, matched FR ONCV z4 LDA, q=4^3):** QE 8 refuses
noncollinear meta-GGA (`Non-collinear Meta-GGA not implemented`). With the
same fully-relativistic pseudopotential, turning `lspinorb` on changes
e-ph-only mobility from 1357 to 1541 (electron) and 943 to 1651 (hole,
because the ~0.136 eV split-off separation removes final hole states near
the VBM). The PRB 75 SOC-on `dV` fit alone increases the hole matrix element
squared by ~1.32x, but applying it to the scalar three-band DOS is not a
consistent SOC calculation: a spinor treatment also removes the split-off
band from the thermal final-state phase space, reducing the alloy rate by
up to ~1/3. The earlier -15 to -20% "net SOC" estimate mixed these
inconsistent ingredients and is withdrawn; a spinor-bands + `gs=1` alloy
calculation is needed. Production tables remain consistently
scalar-relativistic (SOC-off).

### 6.12 Spinor SOC hole alloy scattering and FR-LDA endpoint validation (2026-12-22)

`tau.epic.x` (`src/qe8-overlay/PHonon/PH/tau.epic.f90`) now supports alloy
scattering with `gs=1` spinor/SOC BoltzTraP data:

- The old `gs=2`-only guard is removed; `gs=1` and `gs=2` are accepted.
- Alloy DOS uses the PRB 75 per-spin convention. Scalar `transdos` is
  per-spin and spinor `transdos` counts both Kramers partners (total spinor
  DOS); after the interior `dos=transdos*gs` conversion, `rho=dos/2/V`
  gives per-spin DOS for both. The previous `dos/gs/V` gave scalar per-spin
  but doubled the SOC alloy rate.
- `published-soc` (PRB 75 SOC-on `dV_h`) is intended for `gs=1` spinor data;
  mismatched pairings emit warnings. Scalar production results are unchanged
  (x=0 recheck: 1720/1314 cm2/Vs).

Matched FR-LDA (FR-ONCV PZ z4, lmax=1, no NLCC; VCA at x=0.30) SOC on/off
endpoint tests (`soc_effect_literature/`, q=4^3, k=4^3, BoltzTraP lpfac=2,
300 K, cm2/Vs):

| x_Ge | SOC | e-ph e | e-ph h | alloy published e | alloy published h | alloy published-soc e | alloy published-soc h |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0.00 | off | 1927 | 1555 | - | - | - | - |
| 0.00 | on | 1929 | 1548 | - | - | - | - |
| 0.30 | off | 1357 | 943 | 604.9 | 131.5 | n/a | n/a |
| 0.30 | on | 1541 | 1651 | 639.9 | 200.9 | 639.9 | 157.9 |

At x=0.30 the harmonic alloy-only hole mobility is 152.8 (SOC off/no-SOC dV)
vs 174.6 (SOC on/SOC dV), total hole mobility 131.5 -> 157.9 (+20%);
PRB 75 theory curves are ~203 alloy-only and ~196 total. Pure-Si SOC changes
hole e-ph by only -0.5% (0.044 eV split-off), confirming that the x=0
hole/experiment discrepancy (~1555-1927 vs 450) is not a SOC effect.
Applying the FR SOC/off rate ratios to the scalar r2SCAN production at
x=0.30 gives an approximate hybrid estimate: e-ph 1795, alloy-only
171-230, total 156 (raw) / 174 (published) / 204 (aligned) cm2/Vs.
This is a sensitivity estimate because the FR endpoints use LDA/FR-ONCV
pseudopotentials without NLCC/d (Ge has no 3d semicore), while production
uses scalar r2SCAN bands plus HGH-LDA phonons. Full source data:
`/home/wug/SiGe_mobility/soc_effect_literature/RESULTS_SOC.md` and
`soc_results.json`.

Caveats: HGH parent pseudopotentials have no NLCC (Ge has an l=2 d
projector, Si does not); q=4^3 is the minimum requested mesh, not the
preferred 11^3; finite-temperature SMRTA and no SOC in production tables
remain systematic uncertainties.

### 6.13 q-grid and DFPT k-grid convergence tests (2026-12-22)

Tests reuse the production r2SCAN 24^3 NSCF eigenvalues, LDA DFPT/EPA
phonons, BoltzTraP lpfac=5 transport files and `tau.epic.x` SMRTA setup;
only `nq` or `nk` in ph.x changes. Values are cm2/Vs at 300 K; e-alloy
uses the aligned label (identical to raw for electrons), hole columns are
e-ph+alloy total aligned/raw.

| x_Ge | nq | nk | e e-ph | h e-ph | e alloy-aligned | h aligned | h raw |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 4 | 4 | 1720 | 1314 | 1720 | 1314 | 1314 |
| 0.00 | 6 | 4 | 1659 | 1077 | 1659 | 1077 | 1077 |
| 0.00 | 8 | 4 | 1803 | 1062 | 1803 | 1062 | 1062 |
| 0.00 | 4 | 8 | 3441 | 1667 | 3441 | 1667 | 1667 |
| 0.00 | 6 | 6 | 1690 | 979 | 1690 | 979 | 979 |
| 0.30 | 4 | 4 | 1204 | 1025 | 528.2 | 168.1 | 130.8 |
| 0.30 | 6 | 4 | 1305 | 991.6 | 547.9 | 167.8 | 130.7 |
| 0.30 | 8 | 4 | 1441 | 1048 | 570.4 | 170.0 | 132.0 |
| 0.30 | 4 | 8 | 2192 | 1203 | 656.4 | 172.3 | 133.4 |
| 0.30 | 6 | 6 | 1325 | 860.7 | 550.3 | 163.4 | 128.0 |

At x=0 an LDA-embedded-eigenvalue series (same epa.k windows, production
transport functions) at nq=4,6,8,11 gives e-ph electron 1694/2050/1883/1877
and hole 1300/1125/1088/1056: e converges q8->q11 (0.3%) but hole still
changes -2.9%. q=11 at x=0.30 was not completed because k+q points are
non-commensurate with the 24^3 external-eigenvalue grid; the nk=8 tests
used a matching 8^3 shifted r2SCAN NSCF validated against the nk=4 result.

**Conclusion:** production q=4/nk=4 is **not converged**. q=4->8 changes
x=0 hole e-ph by -19% and x=0.30 electron e-ph by +20%; nk=4->8 changes
x=0 electron e-ph by +100%, x=0.30 electron e-ph by +82% and total
electron mobility by +24%, while alloy-dominated hole total changes by
only ~1-2.5%. Both q and k must be converged together (target q>=8, nk>=8
or q=11,nk>=11 with matched external eigenvalues/Wannier interpolation)
before treating the production mobility table as quantitative.

### 6.14 Completed q=8^3/nk=8^3 production recalculation (2026-12-23)

All seven VCA r2SCAN compositions were rerun on the q=8^3/nk=8^3 DFPT/EPA
grid using matching shifted-8^3 r2SCAN external eigenvalues (2048 expanded
points) and the existing 24^3 BoltzTraP lpfac=5 transport functions. The
8 GiB RTX 2060 SUPER GPUs used the DFPT device engine for high-symmetry q
points with `QE_PH_NZ=0 QE_PH_SP=0`, but fell back to the stock single-rank
solver once the nk=8 perturbation session exceeded device memory; production
therefore ran on 14-rank CPU lanes (6 ranks for x=0.00) and no GPU result is
used. Values are 300 K scalar gs=2 mobilities in cm^2/Vs:

| x_Ge | e e-ph | e alloy | h e-ph | h alloy published | h raw | h aligned | h published-SOC dV |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 1775.0 | — | 975.0 | — | — | — | — |
| 0.05 | 1701.0 | 1203.0 | 974.6 | 356.3 | 341.8 | 389.7 | 298.0 |
| 0.10 | 1585.0 | 917.4 | 927.2 | 239.8 | 226.0 | 268.7 | 195.0 |
| 0.15 | 1529.0 | 765.7 | 924.4 | 192.8 | 179.1 | 219.2 | 154.7 |
| 0.20 | 1488.0 | 673.2 | 920.2 | 167.0 | 153.5 | 191.8 | 133.1 |
| 0.25 | 1455.0 | 612.8 | 916.5 | 152.1 | 138.6 | 175.8 | 120.7 |
| 0.30 | 1418.0 | 566.7 | 914.6 | 142.9 | 129.4 | 165.8 | 113.2 |

Compared with the q=4^3/nk=4^3 baseline, the p-type alloy total changes
by at most about -1.9% (aligned) across x=0.05-0.30, while the e-ph-only
electron mobility rises by about 17-20% at x>0 and the total electron
mobility rises by 7-14%. At x=0 the pure-Si hole e-ph mobility falls from
1314 to 975 cm^2/Vs. Full records are in
`/home/wug/SiGe_mobility/vca_r2scan_q8nk8_production/` (`RESULTS.md`,
`mobility_summary.csv/json`). The scalar HGH-parent and noncollinear-r2SCAN
caveats of sections 6.9 and 6.12 remain.

### 6.15 Self-consistent all-composition FR-LDA SOC correction

Matched fully-relativistic FR-ONCV PZ/LDA spinor-on and scalar-off VCA
calculations were run for all seven compositions using `virtual_v2.x` FR
VCA pseudopotentials, Vegard lattice constants and atomic masses, q=4^3,
nk=4^3, 24^3 NSCF and BoltzTraP lpfac=2.  SOC-off uses `gs=2` scalar DOS
plus PRB 75 `published` dV; SOC-on uses `gs=1` spinor DOS (converted to
per-spin DOS in `tau.epic.f90`) plus `published-soc` dV.  Per-composition
SOC-on/off rate ratios were transferred to the q=8^3/nk=8^3 scalar
`published` e-ph and alloy-only rates:

| x_Ge | scalar h e-ph | scalar alloy-only | scalar total published | scalar total aligned | SOC h e-ph | SOC alloy-only | SOC self-consistent total | FR e-ph ratio | FR alloy ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 975.0 | — | 975.0 | 975.0 | 970.6 | — | 970.6 | 0.9955 | — |
| 0.05 | 974.6 | 561.6 | 356.3 | 389.7 | 1036.5 | 499.6 | 337.1 | 1.0635 | 0.8896 |
| 0.10 | 927.2 | 323.5 | 239.8 | 268.7 | 1046.7 | 303.1 | 235.0 | 1.1289 | 0.9370 |
| 0.15 | 924.4 | 243.6 | 192.8 | 219.2 | 1117.0 | 240.3 | 197.8 | 1.2083 | 0.9865 |
| 0.20 | 920.2 | 204.0 | 167.0 | 191.8 | 1203.8 | 212.6 | 180.7 | 1.3081 | 1.0418 |
| 0.25 | 916.5 | 182.4 | 152.1 | 175.8 | 1290.2 | 199.4 | 172.7 | 1.4077 | 1.0934 |
| 0.30 | 914.6 | 169.4 | 142.9 | 165.8 | 1601.3 | 193.5 | 172.6 | 1.7508 | 1.1426 |

This is a hybrid-functional SOC transfer: the SOC rate correction is
spinor-consistent FR-LDA at q=4^3/nk=4^3, while the baseline transport is
r2SCAN/LDA q=8^3/nk=8^3.  The scalar `r2scan-aligned` dV fit has no
SOC-refitted electrostatic parameterization and is retained only as the
scalar reference.  Full data are in
`/home/wug/SiGe_mobility/soc_selfconsistent_all/` (`RESULTS.md`,
`soc_corrected_mobility.csv/json`).

### 6.16 q=11^3/nk=11^3 symmetry-preserving endpoint check (2026-12-23)

The shifted-k q=11^3/nk=11^3 test was too expensive because the
half-shifted response grid breaks most fractional-translation symmetry
(5566 k points per generic q star).  The convergence check was therefore
run on the unshifted grids (`nq1=nq2=nq3=11`, `nk1=nk2=nk3=11`,
`k1=k2=k3=0`), preserving the full 48-operation cubic point group (1452 k
points per generic q star), with a matching full 22^3 r2SCAN external
eigenvalue file (10900 symmetry-expanded points) in EPIC and the production
24^3 BoltzTraP lpfac=5 transport data.  Endpoint 300 K results (cm2/Vs):

| x_Ge | quantity | q4nk4 | q8nk8 shifted | q11nk11 unshifted | q8 -> q11 |
|---:|---|---:|---:|---:|---:|
| 0.00 | e e-ph | 1720.0 | 1775.0 | 1805.0 | +1.69% |
| 0.00 | h e-ph | 1314.0 | 975.0 | 987.7 | +1.30% |
| 0.30 | e e-ph | 1204.0 | 1418.0 | 1447.0 | +2.04% |
| 0.30 | e total aligned | 528.2 | 566.7 | 571.7 | +0.88% |
| 0.30 | h e-ph | 1025.0 | 914.6 | 973.0 | +6.39% |
| 0.30 | h aligned total | 168.1 | 165.8 | 167.8 | +1.21% |
| 0.30 | h raw total | 130.8 | 129.4 | 130.7 | +1.00% |
| 0.30 | h published total | 144.7 | 142.9 | 144.4 | +1.05% |
| 0.30 | h published-soc-dV total | 114.2 | 113.2 | 114.1 | +0.80% |

Thus the q=8/nk=8 production total mobilities are converged to roughly
1-2% against q=11/nk=11; the x=0.30 e-ph-only hole component retains a
+6.4% residual but is alloy-dominated in the total.  The comparison mixes
the shifted q=8 grid (production) with an unshifted q=11 grid and therefore
isolates the grid-density residual rather than an offset-matched pair.
Outputs: `/home/wug/SiGe_mobility/vca_r2scan_q11nk11_unshifted/`
(`RESULTS.md`, `q11_convergence_summary.json`).

### 6.17 q=8^3/nk=8^3 FR-LDA SOC correction at all compositions (2026-12-24)

To remove the q-grid error in the SOC transfer, the matched FR-ONCV z4
SOC-off/on calculations were repeated for all seven compositions on the
symmetry-preserving unshifted q=8^3/nk=8^3 response grid (`k1=k2=k3=0`,
29 q stars), using the existing 24^3 full FR external eigenvalues (coverage
of the q8 grid checked) and the q4 FR BoltzTraP lpfac=2 transport files.
The FR SOC-on/off rate ratios were applied to the q=8^3/nk=8^3 r2SCAN
scalar production baseline:

| x_Ge | FR h e-ph off | FR h e-ph on | r_eph | FR alloy off | FR alloy on | r_alloy | q8 scalar h total | q8 SOC h total |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 1194.0 | 1241.0 | 1.0394 | - | - | - | 975.0 | 1013.4 |
| 0.05 | 1141.0 | 1266.0 | 1.1096 | 677.0 | 589.7 | 0.8710 | 356.3 | 336.8 |
| 0.10 | 1095.0 | 1290.0 | 1.1781 | 364.9 | 336.7 | 0.9227 | 239.8 | 234.4 |
| 0.15 | 1052.0 | 1321.0 | 1.2557 | 259.0 | 252.2 | 0.9741 | 192.8 | 197.0 |
| 0.20 | 1011.0 | 1363.0 | 1.3482 | 205.8 | 212.3 | 1.0316 | 167.0 | 179.9 |
| 0.25 | 977.3 | 1403.0 | 1.4356 | 174.6 | 189.0 | 1.0831 | 152.1 | 171.7 |
| 0.30 | 942.5 | 1445.0 | 1.5332 | 154.3 | 175.3 | 1.1357 | 142.9 | 169.1 |

The q8 FR correction factors reproduce the q4 FR correction to within
2% in the alloy region (x=0.05-0.30); pure Si changes by about 4% because
the small SOC on/off difference is grid-sensitive, and remains far above
experiment (~450 cm2/Vs).  All seven compositions, both SOC-off and
SOC-on, completed with 29 DFPT q stars and 29 EPA q calculations.  The
SOC-on x=0 case required `diagonalization='cg'` after the initial
Davidson run failed at q_5; the failed log is retained as
`ph.elph.david_fail.out`.  This remains an FR-LDA SOC transfer to the
r2SCAN/LDA baseline, not a direct noncollinear r2SCAN+SOC production run.
 Outputs: `/home/wug/SiGe_mobility/soc_selfconsistent_q8/` (`RESULTS.md`,
 `summary/q8_soc_corrected.csv/json`).

### 6.18 High-Ge 64-atom unstrained alloy dV anchors (2026-12-26)

The remaining high-Ge 64-atom unstrained fixed-ion HGH-r2SCAN supercells
were completed for `x_Ge=0.50,0.70,0.85` with the same 2x2x2 k mesh and
80/320 Ry cutoffs.  Raw `dV_h` values are 0.68635, 0.67323, and 0.66327 eV,
respectively; the x=0.50 value agrees with the earlier 16-atom pilot
(0.68980 eV) to 0.0035 eV.  Combined with the low-x 64-atom points, the
recommended `r2scan-raw` hole dV parameterization is now piecewise:
`x<=0.30` keeps the existing quadratic fit, while `x>0.30` uses
`0.20130368 x^2 - 0.34248702 x + 0.81052670 eV` fitted to x=0.30,0.50,0.70,0.85
 (RMSE 0.0027 eV).  `tau.epic.x` implements this branch and prints a
 diagnostic when it is active.  The high-Ge x=0.50 64-atom +/-1% strained
 cells were also completed: raw dV changes from 0.68397 eV (+1%) to
 0.70915 eV (-1%), giving a raw strain slope of -1.2590 eV per unit in-plane
 strain (aligned slope -1.9345 eV).  Using the low-x 64-atom raw strain-pilot
 scaling provisionally gives `U0(x=0.50)=2.0215 eV` and
 `alpha_U=dln(U)/d(eps)=-1.834`; the 16-atom x=0.50 pilot slope differs by
 only 2.1%.  Full 64-atom x=0.70 and x=0.85 strained cells were then
 completed: raw slopes -1.2750 and -1.2118 eV per strain (aligned slopes
 -1.9184 and -2.0019 eV per strain), giving provisional `alpha_U=-1.8938/
 -1.8270` and `U0=1.9829/1.9536 eV`.  The 16-atom x=0.70/0.85 pilots
 (-1.2469/-1.2102 eV per strain) agree with the full 64-atom results after
 the x=0.50 64/16 slope-ratio scaling (1.02081) to 0.16% and 1.9%,
 respectively.  High-Ge electron L-valley alloy channels remain outside the
 current 6-Delta M-A/F model.
 Outputs: `/home/wug/SiGe_mobility/alloy_r2scan/high_x_64/`
 (`RESULTS.md`, `high_x_64_summary.json`, `high_x_64_fit.json`) and
 `/home/wug/SiGe_mobility/alloy_r2scan/high_x_64_strain/`
 (`RESULTS.md`, `x050_strain_summary.json`, `x070_strain_summary.json`,
 `x085_strain_summary.json`, `x050_strain_analysis.json`,
 `high_x_strain_trend_summary.json`, `HIGH_X_BOUNDS.md`).  The boundary
 register records what is computed (hole dV/U strain and full-range static
 bands), what is only an explicit bounded approximation (endpoints, elastic
 D001 ratio, coarse mass derivatives, published electron alloy), and which
 new calculations are required for high-x L-valley alloy, nonparabolicities,
 Gamma transport, phonons/intervalley, SOC, and relaxed high-x C11/C12.

## 7. References

- S. Joyce, F. Murphy-Armando, and S. Fahy, "First-principles calculation of
  p-type alloy scattering in Si1-xGex," *Phys. Rev. B* **75**, 155201 (2007),
  <https://doi.org/10.1103/PhysRevB.75.155201>.
- F. Murphy-Armando and S. Fahy, "First-Principles Calculation of Alloy
  Scattering in GexSi1-x," *Phys. Rev. Lett.* **97**, 096606 (2006),
  <https://doi.org/10.1103/PhysRevLett.97.096606>.
- F. Murphy-Armando and S. Fahy, "First-principles calculation of
  carrier-phonon scattering in n-type Si1-xGex alloys," *Phys. Rev. B*
  **78**, 035202 (2008), <https://doi.org/10.1103/PhysRevB.78.035202>.
- C. Hartwigsen, S. Goedecker, and J. Hutter, "Relativistic separable
  dual-space Gaussian pseudopotentials from H to Rn," *Phys. Rev. B*
  **58**, 3641 (1998), <https://doi.org/10.1103/PhysRevB.58.3641>.
- J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,
  "Accurate and numerically efficient r2SCAN meta-generalized gradient
  approximation," *J. Phys. Chem. Lett.* **11**, 8208 (2020),
  <https://doi.org/10.1021/acs.jpclett.0c02405>.

## 7. Consistent re-extraction for 0 <= x <= 1 (current `r2scan` fit)

### 7.1 Why the earlier fit was replaced

The x <= 0.30 cells used the HGH-r2SCAN equilibrium lattice (5.4425 A at
x = 0.3) with relaxed internal coordinates; the x > 0.30 cells used the
experimental Vegard lattice (5.4991 A at x = 0.3) without relaxation, and the
high-x branch reused the x = 0.30 point of the first set. This produced a
slope change of dV_h at x = 0.3.

The `r2scan-aligned` values used a plain average of the defect-host local
potential over r > 8.25 A. That average depends strongly on the radius (in the
64-atom cell it ranges from -0.67 to +0.10 eV for r > 7 A) and is not
converged.

### 7.2 Method

- VCA host and one Si or Ge substitution, 64 atoms, x = 0, 0.3, 0.5, 0.7,
  0.85, 1.0 (at x = 0 and 1 one substitution is the host itself);
- HGH-parent VCA pseudopotentials, r2SCAN, 80/320 Ry, 2x2x2 k mesh;
- experimental Vegard lattice a(x) = 5.43102 + 0.22689 x A; all internal
  coordinates relaxed;
- `dV_h = N [E_v(Ge) - E_v(Si)] - align`, with `E_v` the mean of the three
  Gamma valence states;
- `align`: far-field difference of the macroscopically averaged local
  potential (primitive-cell window, r > 0.85 r_max) in a relaxed 128-atom cell
  at x = 0.85, -0.010 eV, applied at all x.

### 7.3 Result

| x | 0 | 0.30 | 0.50 | 0.70 | 0.85 | 1.00 |
|---|---:|---:|---:|---:|---:|---:|
| dV_h (eV) | 0.695 | 0.703 | 0.704 | 0.701 | 0.699 | 0.700 |

`dV_h(x) = -0.02385784 x^2 + 0.02663093 x + 0.69563258` (max residual
1.9 meV). The published PRB 75 scalar fit gives 0.699 / 0.691 / 0.746 eV at
x = 0 / 0.5 / 1.

Mobility benchmarks in sections 6.9-6.10 that used the older fit were not
rerun. Drivers, inputs and summaries:
https://github.com/wugaxp/dm_qe-sige-r2scan-kp (branch `dft-workflows`,
`alloy_r2scan/high_x_relax/`).
