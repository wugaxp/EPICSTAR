# EPIC STAR on dm-qe (QE 8.0dev, GPU/Libxc)

This branch ports EPIC STAR from the upstream QE 6.3 patch to the current
`dm_qe` tree (QE 8.0dev with CUDA/OpenACC, NVIDIA MPI, MKL, and Libxc).
The upstream `src/qe-6.3-EPIC.patch` is kept for reference only; do not apply
it to QE 8. For the complete step-by-step workflow see
[`docs/WORKFLOW.md`](docs/WORKFLOW.md). For the audit findings, bug fixes,
validation evidence, and remaining performance bottlenecks see
[`docs/AUDIT.md`](docs/AUDIT.md). The completed r2SCAN supercell
re-extraction of the p-type M-A/F `dV` parameter, its integration into
`tau.epic.x` (`r2scan-raw`/`r2scan-aligned` labels), benchmark mobility
recalculation, and the fixed-benchmark electron `eph`/`eph-alloy` decomposition
are documented in
[`docs/ALLOY_R2SCAN_SUPERCELL.md`](docs/ALLOY_R2SCAN_SUPERCELL.md) section 6.10.

## Files added by the port

- `src/qe8-overlay/PHonon/PH/epic.f90`
- `src/qe8-overlay/PHonon/PH/epic_gpu_sparse.cu`
- `src/qe8-overlay/PHonon/PH/frohlich.f90`
- `src/qe8-overlay/PHonon/PH/q2d_keldysh_mod.f90` (Fortran periodic-k/q Q2D Keldysh kernel; linked into epic.x and tau.epic.x)
- `src/qe8-overlay/PHonon/PH/q2d_wfc_mod.f90` (Fortran QE wavefunction FFT + M/S Q2D table builder; linked into epic.x)
- `src/qe8-overlay/PHonon/PH/tau.epic.f90`
- `src/qe8-overlay/PHonon/PH/Makefile.patch`
- `src/qe8-overlay/PHonon/PH/phq_readin.patch`
- `src/qe8-overlay/install/makedeps.patch`
- `src/boltztrap-1.2.5-modern.patch`
- `src/qe2boltz-epic.py` (kept byte-identical to `examples/script/`)

The QE overlay adds `epic.x`, `tau.epic.x`, and `frohlich.x` targets to
`PHonon/PH`, allows `electron_phonon='epa'` with fixed occupations in
`phq_readin.f90`, and carries the CUDA dependency/makedeps fixes needed by
the CUDA/NVFortran build. The sparse GPU contraction helper
`epic_gpu_sparse.cu` is compiled only when `DFLAGS` contains `-D__CUDA`;
CPU builds do not link it.

## Apply overlay and build

Apply the overlay to a dm-qe checkout (the helper detects already-applied
patches):

```bash
cd /path/to/EPICSTAR-fork
./scripts/apply_to_dmqe.sh /path/to/dm_qe
```

Or manually from the fork root:

```bash
cp src/qe8-overlay/PHonon/PH/{epic.f90,epic_gpu_sparse.cu,frohlich.f90,tau.epic.f90} /path/to/dm_qe/PHonon/PH/
patch -p1 -d /path/to/dm_qe < src/qe8-overlay/PHonon/PH/Makefile.patch
patch -p1 -d /path/to/dm_qe < src/qe8-overlay/PHonon/PH/phq_readin.patch
patch -p1 -d /path/to/dm_qe < src/qe8-overlay/install/makedeps.patch
```

Build the QE 8 GPU binaries with the existing NVFortran environment. With
CUDA 13.4, regenerate dependencies after updating `install/makedeps.sh`:

```bash
export PATH="/opt/nvidia/hpc_sdk/Linux_x86_64/26.11/comm_libs/mpi/bin:/opt/nvidia/hpc_sdk/Linux_x86_64/26.11/compilers/bin:$PATH"
export MKLROOT=/opt/intel/oneapi/mkl/latest
export LD_LIBRARY_PATH="/home/wug/libxc-nvhpc/lib:/opt/intel/oneapi/mkl/latest/lib:/opt/nvidia/hpc_sdk/Linux_x86_64/26.11/compilers/lib:/opt/nvidia/hpc_sdk/Linux_x86_64/26.11/cuda/lib64:${LD_LIBRARY_PATH}"

cd /path/to/dm_qe
make depend
make -C PHonon/PH epic.x tau.epic.x frohlich.x ph.x
```

For `-D__CUDA` builds the Makefile invokes `nvcc --gpu-architecture=sm_$(CUDA_ARCH)` and links the C++ runtime for `epic_gpu_sparse.cu`; ensure `nvcc` is on `PATH`. CPU-only builds skip that object automatically.

`dm_qe`'s normal `make install` or copying `epic.x`, `tau.epic.x`,
`frohlich.x`, and the rebuilt `ph.x` into `$PREFIX/bin` installs them
alongside `pw.x` and `ph.x`.

### BoltzTraP 1.2.5

Build BoltzTraP with the upstream EPIC patch and the modern-compatibility
patch in this fork:

```bash
tar -jxvf boltztrap-1.2.5.tar.bz2
cd boltztrap-1.2.5
patch -p1 < /path/to/EPICSTAR-fork/src/boltztrap-1.2.5-EPIC.patch
patch -p1 < /path/to/EPICSTAR-fork/src/boltztrap-1.2.5-modern.patch
make -C src FC=gfortran \
  FOPT="-O3 -march=native -std=legacy -fallow-argument-mismatch" \
  LIBS="-L/opt/intel/oneapi/mkl/latest/lib -lmkl_intel_lp64 -lmkl_sequential -lmkl_core"
```

The second patch stops passing the unassociated `lifetbs%engre` pointer to
`dos`/`phonondrag` when no lifetime file is read (invalid Fortran that
modern compilers reject); when a lifetime file is supplied (`tauinput`) the
lifetime coefficients are still passed. Use the MKL libraries or system
LAPACK/BLAS to match your environment.

## Calculation workflow

All original EPIC STAR stages are preserved. The complete commands, input
tables, and convergence guidance are in [`docs/WORKFLOW.md`](docs/WORKFLOW.md);
the condensed sequence is:

1. **SCF:** `pw.x` with fixed occupations (`occupations='fixed'`) for the
   polar/Frohlich workflow.
2. **DFPT dV_scf:** `ph.x`; optional `frohlich.x` for polar materials.
3. **SCF with empty bands:** rerun `pw.x` with enough conduction bands.
4. **EPA matrix elements:** `ph.x` with
   `electron_phonon='epa', trans=.false.` to write `prefix.epa.k`.
   The overlay's `phq_readin.f90` guard permits this with fixed occupations.
5. **Dense NSCF:** run `pw.x` with `calculation='nscf'` and
   `verbosity='high'`. Convert it with:

   ```bash
   python qe2boltz-epic.py PREFIX nscf.out --epa-eig
   ```

   The converter detects QE 8 scalar, LSDA, noncollinear, and spin-orbit
   outputs, preserves fractional `number of electrons` (VCA), and refuses
   LSDA external-eigenvalue output.
6. **BoltzTraP:** run `BoltzTraP BoltzTraP.def` in the generated directory to
   obtain `prefix.transdos`, `prefix.sigxx`, and `prefix.curv`.
7. **`epic.x`:** use the normal input. Add the external eigenvalue filename
   as the optional 7th line to override `epa.k` eigenvalues:

   ```text
   prefix.epa.eig
   ```

   The file header is `nk nb`; each record is `kx ky kz e1 ... enbnd`, with k
   in crystal coordinates and energies in eV. The converter writes all bands
   (so `epic.in` band indices continue to match `epa.k`), expands the QE
   irreducible NSCF k list over the spatial point group, and by default also
   over time-reversed images. Magnetic runs are detected from QE's
   per-operation `Time Reversal` flags (`t_rev=1` maps k -> -S k, no global
   -k images). The dense NSCF grid must contain every `ph.x` k and k+q point:
   each N_i must be a multiple of nq_i and of nk_i (unshifted) or 2*nk_i
   (shifted, k_i=1). Leave line 7 blank to use `epa.k` eigenvalues directly.

   The optional 8th line selects the electronic k-space double-delta
   integration method: leave it blank (or omit line 8) for the default
   Gaussian broadening, or put `tetrahedron` (alias `tetra`) for linear
   tetrahedron integration (`tetrahedron-optimized` selects QE's 20-point
   optimized stencil).  When no external eigenvalue file is used,
   keep a blank line 7 before `tetrahedron`.  Tetrahedron mode uses QE's
   `opt_tetra_init` on the uniform k mesh with the q-specific little group;
   it requires the regular `epa.k` grid/shift, rejects non-collinear
   magnetic blocks with `nkstot /= 2*nksqtot`, keeps the Gaussian width
   from line 6 for the phonon-frequency q sum, and ignores the electron
   Gaussian width.  Linear tetrahedron integration of a gapped band can
   miss `alpha^2F` between an unsampled band edge and the nearest grid
   energy (the original EPIC STAR paper therefore kept Gaussian as its
   production default; see its Supplementary Note 4).  Compare both
   methods during convergence tests; the tetrahedron branch is
   OpenMP-parallel over tetrahedra with thread-local buffers.
   An optional **9th line** of `epic.in` may name the
   `prefix.dyn1.froh.qdir` file produced by `frohlich.x`; when present,
   `epic.x` performs the direction-resolved long-range subtraction and
   writes `prefix.epic.qdir`.  Without line 9 the legacy spherical
   `epic.invq2` path is unchanged.
   An optional **10th line** of `epic.in` names a Q2D table
   (`prefix.dyn1.froh.q2d`) produced by `frohlich.x` in `lfroh_2d=.true.`
   mode.  `epic.x` adds the q→0 Q2D term to `g2`; `tau.epic.x` then skips
   the analytic 3D Fröhlich rate.
   An optional **11th line** names a legacy wavefunction M/S -> `|g(k,q)|^2`
   table produced by `q2d_dipolar.py --export-ms`.  An optional **12th line**
   names a direct Q2D configuration file (`save_dir`, `dyn_file`, `q_mesh`,
   `bands`, `gmax`, `temperature`, `sigma_eV`).  With line 12, Fortran
   `q2d_wfc_mod.f90` reads QE save wavefunctions, performs the FFT/M/S
   extraction and Q2D vertex sum, and `q2d_keldysh_mod.f90` performs the
   periodic-k/q Keldysh sum, writing `prefix.epic.q2d`; `tau.epic.x` adds
   that rate to `invtau`.  Direct line 12 takes precedence over lines 10/11
   to avoid double counting.  See `docs/VALIDATION_AND_ROADMAP.md` §5 and
   `docs/Q2D_MOS2_COMPARISON.md` for the local MoS2 validation.
8. **`tau.epic.x`:** use the normal input. Line 2 is the spin degeneracy
   (`2` scalar; `1` LSDA or noncollinear/SOC). Line 5 is `nmu [n_carrier]`
   where the optional carrier density is signed (positive n-type, negative
   p-type). Line 6 is `crta`, `eph`, `tf-eph`, or `imp`; append `-alloy`
   (`eph-alloy`, `tf-eph-alloy`, `imp-alloy`) to add elastic
   Murphy-Armando/Fahy alloy scattering and/or `-neutral`
   (`imp-neutral`, `imp-alloy-neutral`) for opt-in Erginsoy neutral-impurity scattering. For `-alloy` modes add one line
   containing `x_Ge` in `[0,1]`, optionally followed by a parameter-set label
   (`published` default, `published-soc`, `r2scan-raw`/`r2scan`/`r2scan-relaxed`,
   or `r2scan-aligned`), or generic `table FILE [strain]` / `constant U
   [volume_scale] [alloy_weight]`, immediately after line 8 (`eph-alloy`) or
   after line 9 (`tf-eph-alloy`/`imp-alloy`); alloy modes accept `gs=1` (spinor/SOC
   BoltzTraP DOS) or `gs=2` (scalar). The r2SCAN
   labels change only the p-type `dV_h(x)` fit; n-type alloy channels remain
   the published PRL 97 parameterization. Hole rates use the
   figure-consistent conventional-cell `a0^3 = 4*volume` prefactor (8x the
   literal PRB 75 printed `a0^3/8`) that reproduces PRB 75 Figs. 1-2 and
   experiment; electron rates keep `a0^3/8`.
   Line 8 is the optional `.froh` filename. If the matching
   `prefix.dyn1.froh.qdir` and `prefix.epic.qdir` files exist, the
   direction-resolved Fröhlich rate is selected automatically. Line 9 provides `n_imp eps_r [n_neutral]`
   for `tf-eph`, `imp`, and `-neutral`; the optional third number is the
   neutral-impurity density. When a `.froh` file supplies `eps_r`, a
   `0.0 0.0` placeholder is accepted. The energy step in `epic.in` must
   equal the BoltzTraP step `0.0002*rytoev` in eV (negative valence,
   positive conduction); `tau.epic` checks this. Alloy rates are written to
   `prefix.invtau_alloy.dat` (intravalley, Delta-g, Delta-f, total) and
   added to the total SMRTA rate before solving transport.

## Functional/VCA/SOC notes

- **r2SCAN:** QE 8's `ph.x` still stops for meta-GGA functionals (the phonon
  derivative of the meta-GGA potential is not implemented in this tree). The
  supported r2SCAN transport workflow is the mixed one: PBE DFPT/`epa.k` +
  r2SCAN dense band eigenvalues via `qe2boltz-epic.py --epa-eig` and line 7
  of `epic.x`. Treat the resulting mobility as mixed-functional, not pure
  r2SCAN DFPT. Static/relaxation `pw.x` r2SCAN supercells do not use `ph.x`;
  the completed p-type alloy `dV` re-extraction is documented in
  [`docs/ALLOY_R2SCAN_SUPERCELL.md`](docs/ALLOY_R2SCAN_SUPERCELL.md) and is
  installed as the optional `r2scan` label in `tau.epic.x`.
- **VCA:** generate the VCA UPF with `virtual_v2.x` from two pseudopotentials
  with compatible valence/projector structure. `qe2boltz-epic.py` reads the
  fractional `number of electrons` as a real BoltzTraP `nval`; BoltzTraP's
  `bandana` uses `INT(nval/spinorbit)` for its band-edge logic. Verify the
  virtual pseudo's valence and band structure before production.
- **SOC:** use fully relativistic pseudopotentials with
  `noncolin=.true., lspinorb=.true.` in QE inputs. The converter writes
  `prefix.energyso` and the external eigenvalue file; set `tau.in` spin
  degeneracy (`gs`) to `1`. `--soc` forces spinor handling if the marker is
  absent. `tau.epic.x` now supports alloy scattering with `gs=1` spinor DOS:
  BoltzTraP spinor `transdos` counts both Kramers partners, so the alloy
  routine divides it by two to recover the PRB 75 per-spin convention. Pair
  `gs=1` with the PRB 75 SOC-on `published-soc` hole fit; scalar-relativistic
  `r2scan-*` fits are meant for `gs=2`. Mismatched pairings emit a warning.
  Because QE 8 rejects noncollinear meta-GGA, SOC validation uses matched
  fully-relativistic LDA/PBE endpoints; see
  [`docs/ALLOY_R2SCAN_SUPERCELL.md`](docs/ALLOY_R2SCAN_SUPERCELL.md).
  The converter now runs a Kramers/`nelec`/`nbnd` diagnostic for every
  spinor/SOC input, and `tau.epic.x` warns when `energyso` is present with
  `gs != 1` (or scalar `energy` with `gs=1`).  Use
  `scripts/validate_soc.py --nscf-out ... --epa-eig ... --energyso ...
  --tau-input ...` before production.  The optional direct Onsager route
  rejects spinor/SOC inputs by default; `--onsager-allow-spinor` is an
  experimental opt-in because Fourier interpolation of degenerate spinor
  bands is not yet production-validated (use BoltzTraP/TETRA for SOC).

## Optional k-resolved iterative BTE / MRTA

EPIC STAR's native `tau.epic.x` path remains SMRTA (or CRTA) with energy-averaged
Eliashberg functions.  The optional `scripts/iterative_bte.py` reads a
k-resolved symmetric linearized collision kernel (`W_ij` in s^-1) plus
energies, velocities, BZ weights, occupations and volume, and solves RTA,
MRTA and iterative BTE locally.  It is a boundary-preserving companion tool:
the native `epic.g2` does not contain angular information, so no silent
energy-space approximation is injected into production `tau.epic.x` runs.
See `docs/WORKFLOW.md` §10 and `docs/AUDIT.md` §1.10; validate with
`python scripts/validate_iterative_bte.py`.

## GPU acceleration and performance

- `pw.x` and `ph.x` use the `dm_qe` CUDA/OpenACC build; the `ph.x` EPA stage
  prints `GPU acceleration is ACTIVE` and runs DFPT/EPA device kernels on
  visible GPUs. For multi-GPU runs, map one MPI rank per GPU consistently
  with `CUDA_VISIBLE_DEVICES` and your MPI binding options.
- `epic.f90` keeps OpenACC regions for the electronic Gaussian table and
  `el_ph_abs` table builds when compiled with `-acc`. The dominant Gaussian
  scattering reduction now runs with a memory-bounded k/jj-blocked kernel:
  `EPIC_MAX_MEM_MB` (default 1024 MB, workspace estimate for the chunk table,
  accumulated pair matrices, and per-thread BLAS weights; `EPIC_VERBOSE=1`
  logs the chosen chunk sizes) bounds the host workspace. The default
  (`EPIC_USE_BLAS=0`) uses the direct sparse update, which skips Gaussian
  weights that are zero and is faster on production SiGe grids;
  `EPIC_USE_BLAS=1` selects the dense host BLAS `zgemv` contraction.
  OpenMP parallelizes the independent energy rows/pairs; on the small Si
  smoke grid the OpenACC table build gives no speedup because of setup/copy
  overhead. For the 29-q-block q8 x=0 production input with 48 host threads,
  direct sparse contraction took 1.13 s (wall 4.66 s), versus 6.87 s
  contraction (wall 11.0 s) for `EPIC_USE_BLAS=1`; x=0.30 gave 1.05 s versus
  6.34 s. Both paths produced byte-identical `.epic.g2`, `.epic.F`, and
  `.epic.invq2` files on these inputs.
- `epic.x` also supports MPI over the irreducible q blocks when built with
  the normal dm-qe MPI (`-D__MPI`) tree. Rank 0 reads the namelist/input
  lines from standard input and broadcasts them; each rank processes its
  assigned q blocks (non-owners skip the large payload records) and
  `gavg`, `gavg_lr`, `v1`, and `F` are summed with `MPI_ALLREDUCE` before
  rank 0 writes the output files. Launch it with
  `mpirun -np N epic.x < epic.in` (same working directory on all ranks).
  MPI and OpenMP can be combined: set `OMP_NUM_THREADS` per rank and
  `OPENBLAS_NUM_THREADS=1` or `MKL_NUM_THREADS=1` to avoid nested BLAS
  oversubscription. MPI reduction or BLAS summation order can change the
  last printed digits relative to a serial direct run; the direct sparse
  mode (`EPIC_USE_BLAS=0`, now the default) with one thread remains the
  bitwise reference.
- Tetrahedron mode keeps its full-grid `el_ph_abs` table because tetrahedra
  address arbitrary vertices; it is OpenMP-parallel over tetrahedra and
  needs substantial per-thread `sum_q` memory at large `ne`/`ndemax` (see
  [`docs/AUDIT.md`](docs/AUDIT.md)).
- `frohlich.x` now parallelizes the angular-sample diagonalizations and the
  Frohlich vertex/Simpson-weight pass with OpenMP (`OMP_NUM_THREADS`); the
  eigenvector-matching pass remains serial because it carries the previous
  direction. It remains a single-process tool (do not launch it under MPI).
- `tau.epic.x` parallelizes its independent chemical-potential loops
  (Fermi/Bose, carrier/screening densities, inverse scattering rates,
  Frohlich/impurity contributions, tau, transport distribution, and
  conductivity moments) with OpenMP. File I/O and the final small matrix
  operations remain serial; it is not MPI/GPU parallelized. See
  [`docs/AUDIT.md`](docs/AUDIT.md) for synthetic validation/performance
  measurements and remaining I/O and memory-layout bottlenecks.

### Local follow-up (2026-12-26 working tree)

- External `.epa.eig` matching now builds a wrapped-crystal-coordinate hash
  once per rank (`build_ext_eig_hash`/`find_ext_eig`) with the original
  first-duplicate and wrapped-distance semantics; the old linear scan is kept
  only as a boundary fallback. This removes the O(nq*nk*nk_ext) scan.
- The Gaussian OpenACC path copies the active-window slice `el_ph_win`
  once per q/window (`!$acc data copyin ... create(el_ph_abs_chunk)`) and
  reuses the chunk device buffer with `update host`; the full matrix is no
  longer transferred for every k-chunk/jj-block, and only the active band
  window is copied (see the 2026-12-27 follow-up below).
- MPI q assignment uses deterministic online greedy scheduling by
  `nksqtot`: all ranks read the same q header and agree on the least-loaded
  owner before reading payload. For the real x=0 q8 production case
  (`vca000.epa.k`, 143 MB, 29 q blocks, sum `nkstot=45,700`) measured at
  `OMP_NUM_THREADS=1`, `EPIC_USE_BLAS=1`:
  - round-robin MPI4: 95.06 s;
  - greedy MPI4: 85.08 s (~10.5% faster);
  - OpenMP4 single rank: 56.30 s;
  - OpenMP4 single rank with `EPIC_VERBOSE=1` breakdown: external hash
    0.0001 s, external match 0.0077 s, Gaussian build 0.1300 s, host
    contraction 54.9429 s, symmetry block 1.0349 s (total 59.05 s).
- `EPIC_VERBOSE=1` now also prints the external-match, Gaussian-build,
  host-contraction, and symmetry-block timings; all measured output files
  matched the pre-change q8 production baseline exactly.
- `tau.epic.x` `r2scan` hole dV (aliases `r2scan-raw`, `r2scan-relaxed`,
  `r2scan-aligned`) is one fit for `0 <= x <= 1`,
  `dV_h(x)=-0.02385784 x^2 + 0.02663093 x + 0.69563258 eV`
  (`docs/ALLOY_R2SCAN_SUPERCELL.md` section 7). It replaces the earlier low-x
  fit and the high-x piecewise branch.

### Local follow-up (2026-12-27 working tree)

- **Packed active-band transfer.** `epic.f90` packs only the current window's
  `nsubbnd^2 * nksqtot * nmodes` band slice into `el_ph_win` before OpenACC
  copies in both Gaussian and tetrahedron builds. For the 8-band q8 Si test
  (windows 1-4 and 5-8) this reduces the device transfer by 4x versus copying
  the full `el_ph_mat` twice; smoke and q8 outputs are bitwise identical to
  the previous host path.
- **Host-path and I/O optimizations.** `epa.k` is indexed through its
  stream record markers once; the first pass reads only w2 records and
  non-owner MPI ranks skip payloads without reading them. The host
  Gaussian table is built directly with OpenMP in the narrow support around
  each band energy unless GPU contraction is selected; `el_ph_win` packing
  and `el_ph_abs_chunk` assembly are OpenMP-parallel. `symdyn_munu_fast`
  handles `3*nat <= 24` (2-atom SiGe) with automatic arrays and explicit
  loops instead of QE's per-pair heap allocation plus two `zgemm` calls.
  Production q8/q11 wall times on feat2 (gfortran/OpenBLAS, T96) are
  2.13/5.01 s versus 5.51/11.31 s before the fast-symmetry path.
- **Sparse FP64 GPU contraction (replaces dense cuBLAS).**
  `EPIC_USE_GPU_CONTRACT=1` builds `epic_gpu_sparse.cu` and runs one CUDA
  block per active pair with a deterministic compacted shared-memory
  nonzero list per 256-column tile; no dense weight matrix or reduction
  scan is created. The 2026-12-27 update keeps the Gaussian table on the
  device instead of copying it back and forth per window, caches k-dependent
  Gaussian factors within each `(ikc,isub)` group, and fuses the long-range
  scalar accumulation into the tile scan with a warp/block reduction. L40S
  q8/q11 contraction is now 0.059/0.331 s versus feat2 host 0.147/0.908 s
  at T96; the q8/q11 output files are bitwise identical to the host path.
  End-to-end q11 is 4.67 s on GPU versus 5.17 s on CPU (T96), while q8 is
  slower on GPU (2.93 s versus 2.20 s) because per-window OpenACC setup,
  q-block I/O, and host symmetry dominate after contraction drops below
  0.06 s. Two-rank/two-GPU MPI on feat1 gives 0.166 s contraction per rank
  and 5.07 s total q11 wall time (startup dominates); for independent q11
  calculations run two single-rank jobs on the two GPUs instead. Output
  matches the host path bitwise. The helper is compiled only for `-D__CUDA`
  builds (`nvcc`, `sm_$(CUDA_ARCH)`, `-lstdc++`). On consumer RTX 2060
  SUPER (1:32 FP64:FP32) the host path still wins. The Gaussian table is now
  allocated once per GPU job at the maximum `(nsub, nkstot, nemax+ndemax)` shape
  and reused across all q/window calls; the CUDA kernel receives explicit
  `(nsub_stride, nkstot_stride)` strides so active slices remain padded-safe.
  On the local RTX 2060 SUPER q8 benchmark (`fr00`, T2, 29 q) this cut the
  window total from 3.81 to 3.44 s with byte-identical `g2`, `F`, and
  `invq2`; host-path outputs are also byte-identical to the previous binary.
  The pair accumulators (`sum_dev`, `vtmp1_dev`, `lr_dev`) and active pair
  lists are also allocated once per run and kept device-resident across all
  windows; local q8 output is still byte-identical. Remaining GPU overhead
  is host symmetry, the per-window `el_ph_abs_chunk` allocation, and serial
  q-block I/O.
- **MPI/I/O hardening:** rank 0 now broadcasts the `epa.k` record index to
  all MPI ranks once (no duplicate full-file metadata scan), and
  `tau.epic.x` reads `epic.g2`/`epic.invq2` body records through a
  fixed-format fast path with automatic legacy fallback.  The latter also
  fixes a multi-block `m_eff_b` allocation leak that affected `nmu > 64`
  with impurity/Frohlich modes; local Si `nmu=200` now completes and matches
  the `nmu=2` endpoints.  See `docs/AUDIT.md` §3.5.
- **`tau.epic.x` memory reduction.** The transport distribution is fused
  into the conductivity/Seebeck/thermal moment loop; the full
  `tdf(3,3,nlines,nmu)` array is no longer allocated or read back. The
  duplicate `gavg_lr_v/gavg_lr_c` tables are removed by streaming
  `epic.invq2` subtraction directly into `gavg_v/gavg_c`; `invq2` is read
  only when the Frohlich correction is active. Chemical-potential samples
  are processed in blocks of at most 64, so `fe`, `feminusone`, `neg_dfde`,
  `tau`, `invtau`, and `invtau_imp` stay bounded at `O(nlines*64)` rather
  than `O(nlines*nmu)`. On the Si `nmu=800` check peak RSS dropped from
  567 MB to 69 MB with identical wall time and bitwise identical mobility
  and tau outputs; `eph`, `crta`, `eph-alloy`, and Frohlich checks remain
  identical. Serial formatted I/O is the remaining documented boundary
  (see `docs/AUDIT.md` section 3.4).

## Validation and limitations

- The official Si benchmark was used to validate converter symmetry/energy
  conversion, `epic.x` external-eigenvalue matching (including symmetry-star
  expansion), and `tau.epic.x`; GaAs was used to validate non-centrosymmetric
  time-reversal star expansion and the `frohlich.x`/`.froh` path.
- Tetrahedron mode was validated against an independent reference
  implementation on a synthetic QE 8 `epa.k` (all nonzero rows agree to the
  printed precision), against QE's nested double-delta formulas, and on the
  Si smoke input; OpenMP runs with different thread counts agree to
  `~7e-13` absolute in `gavg`.
- The corrected `tau.epic.x` reports positive `n_e`/`n_h`, positive hole
  mobility, paper-Eq. (14) Seebeck signs, and total carrier density
  `n_e+n_h`; updated `n_h`/mobility/Seebeck signs differ from the historical
  upstream benchmark archives, as documented in [`docs/AUDIT.md`](docs/AUDIT.md).
- QE 8 meta-GGA DFPT (`ph.x` + r2SCAN) is not implemented and remains an
  explicit error in QE.
- `epic.x` external eigenvalues require the NSCF k list to cover all
  `epa.k` k/q points after symmetry/time-reversal expansion; use
  `calculation='nscf'` (`verbosity='high'`).
- `tau.epic.x` CRTA mode requires the `.epic.g2` header for band edges and
  does not emit `tau.dat`/`invtau.dat`; its sigma, mobility, PF and kappa are
  per unit relaxation time (the file headers say so). Full spinor SOC
  alloy + e-ph endpoint tests (x=0 and x=0.30, FR-LDA) are documented in
  `docs/ALLOY_R2SCAN_SUPERCELL.md` section 6.12; the scalar q=8^3/nk=8^3
  production recalculation is in section 6.14 and the all-composition
  self-consistent FR-LDA SOC rate correction transferred to it is in
  section 6.15; the q=11^3/nk=11^3 symmetry-preserving endpoint convergence
  check (totals converged to ~1-2%) is in section 6.16, and the completed
  q=8^3/nk=8^3 all-composition FR-LDA SOC correction is in section 6.17.
  Direct r2SCAN+SOC
  still needs a noncollinear meta-GGA implementation and matched NLCC/d
  fully-relativistic pseudopotentials.
 - Alloy scattering uses selectable M-A/F parameter sets. `published`
  (default) uses PRL 97, 096606 (2006) electron coefficients and PRB 75,
  155201 (2007) scalar-relativistic no-SOC hole `dV`; `published-soc` uses
  the PRB 75 SOC-on fit (pair with `gs=1` spinor DOS); `r2scan-raw` and `r2scan-aligned` use the fully
  relaxed 64-atom HGH-parent r2SCAN hole fits documented in
  [`docs/ALLOY_R2SCAN_SUPERCELL.md`](docs/ALLOY_R2SCAN_SUPERCELL.md) section
  6.9. Electron V_Delta/V_Delta_g/V_Delta_f remain the published PRL 97
  values for all labels because n-type channels have not been re-extracted
  with r2SCAN. Electron rates include Delta intravalley and Delta-g/f
  intervalley channels with the 6-valley-weighted BoltzTraP DOS for Si-rich
  `x_Ge <= 0.30`; Delta-L/L channels and strain-induced valley splitting are
  not included. Hole rates use the chosen fit and the total LH+HH DOS from
  `transdos`, with the figure-consistent conventional-cell prefactor
  `a0^3 = 4*volume` (8x literal printed `a0^3/8`). The model accepts `gs=1`
  (spinor/SOC BoltzTraP DOS, converted to PRB 75 per-spin DOS by `/2`) or
  `gs=2` (scalar per-spin transdos), and
 `crta-alloy` is rejected. The new r2SCAN fits carry the documented
 supercell/far-field caveats; benchmark-level mobility recalculation is
 recorded in `docs/ALLOY_R2SCAN_SUPERCELL.md` and is not a converged SiGe
 production mobility.

### Direct Onsager spectra (optional)

`qe2boltz-epic.py --onsager --epic-g2 PREFIX.epic.g2` writes
`PREFIX.onsager.{transdos,sigxx,m_eff}` directly from the dense NSCF star
(periodic Fourier zero-padding, no Wannier/BoltzTraP call).  `tau.epic.x`
auto-detects these files and uses the direct spectral route; otherwise the
patched BoltzTraP files remain the default.  The Si benchmark fixed-doping
mobility agrees with BoltzTraP to -5.7 % (0.1481 vs 0.1571 m^2/Vs), while
fixed-mu carrier density near the band edge is more interpolation-sensitive
(+62 % at 6.5 eV).  The direct path is scalar-input only by default; spinor/SOC
inputs require the experimental `--onsager-allow-spinor` option and are not
validated for production.  See `docs/WORKFLOW.md` Step 9 and `docs/AUDIT.md` §1.6.

Generic alloy input is documented in `docs/WORKFLOW.md` and `docs/AUDIT.md`
§1.9: `x_Ge table FILE [strain]` reads arbitrary valley species and channel
`S_eV2` tables, while `x_Ge constant U_eV [volume_scale] [alloy_weight]`
provides a material-agnostic constant scattering potential using total
`transdos` DOS. `scripts/export_multivalley_alloy_table.py` writes the SiGe
Stage-E table and `scripts/validate_alloy_table.py` cross-checks it.

### Optional analytical high-throughput mode

`scripts/analytical_transport.py` is an explicitly approximate, AMSET-style
parabolic-band RTA mode for rapid screening.  It accepts a JSON config with
effective masses, band degeneracies/offsets and optional ADP/POP/IMP/neutral/
constant-alloy parameters (including an optional isotropic scalar piezoelectric channel),
plus temperature and carrier-density arrays.  It
does not read `epic.g2` and rejects `dfpt_epa=true` configs; use it instead of
the DFPT EPA workflow, never as an additional default channel. The optional
`piezo` channel uses an isotropic scalar coupling and high-frequency
screening approximation; it is not a full tensor PIE implementation.  See
`docs/WORKFLOW.md` section 11 and `scripts/validate_analytical_transport.py`.

### Cross-code validation and regression suite

`scripts/cross_code_benchmark.py` probes optional external codes/packages and
compares EPIC STAR mobility values with EPW/Perturbo/Phoebe/AMSET/experimental
references using explicit JSON manifests (`EPICSTAR_CROSS_CODE_V1`).
`scripts/run_validation_suite.py` runs the self-contained validators,
cross-code self-test and optional manifest; unavailable external tools are
reported as skipped rather than failing.  On the local machine the probe finds
`epic.x`, `tau.epic.x`, `frohlich.x`, `pw.x`, `ph.x`, and `epw.x` under
`/home/wug/QE-dm/bin`, while `amset`, `phoebe`, and `perturbo` are not
installed.  See `docs/WORKFLOW.md` section 12.

### Consolidated validation and roadmap

Local validation evidence, generated figures, qualitative cross-code
comparison, and the prioritized remaining improvement list are in
[`docs/VALIDATION_AND_ROADMAP.md`](VALIDATION_AND_ROADMAP.md).  Rebuild the
figures and metrics with `python scripts/make_validation_figures.py --tool-dir /path/to/QE/bin`.
