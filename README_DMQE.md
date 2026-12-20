# EPIC STAR on dm-qe (QE 8.0dev, GPU/Libxc)

This branch ports EPIC STAR from the upstream QE 6.3 patch to the current
`dm_qe` tree (QE 8.0dev with CUDA/OpenACC, NVIDIA MPI, MKL, and Libxc).
The upstream `src/qe-6.3-EPIC.patch` is kept for reference only; do not apply
it to QE 8.

## Files added by the port

- `src/qe8-overlay/PHonon/PH/epic.f90`
- `src/qe8-overlay/PHonon/PH/frohlich.f90`
- `src/qe8-overlay/PHonon/PH/tau.epic.f90`
- `src/qe8-overlay/PHonon/PH/Makefile.patch`
- `src/qe8-overlay/PHonon/PH/phq_readin.patch`
- `src/qe8-overlay/install/makedeps.patch`
- `src/boltztrap-1.2.5-modern.patch`
- `src/qe2boltz-epic.py` (and the copy in `examples/script/`)

The QE overlay adds `epic.x`, `tau.epic.x`, and `frohlich.x` targets to
`PHonon/PH`, allows `electron_phonon='epa'` with fixed occupations in
`phq_readin.f90`, and carries the `cublas_v2` dependency fix needed by the
CUDA 13.4/NVFortran build.

## Apply overlay and build

Apply the overlay to a dm-qe checkout (the helper detects already-applied
patches):

```bash
cd /path/to/EPICSTAR-fork
./scripts/apply_to_dmqe.sh /path/to/dm_qe
```

Or manually from the fork root:

```bash
cp src/qe8-overlay/PHonon/PH/{epic.f90,frohlich.f90,tau.epic.f90} /path/to/dm_qe/PHonon/PH/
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

`dm_qe`'s normal `make install` or copying the three new binaries into
`$PREFIX/bin` installs them alongside `pw.x` and `ph.x`.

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

The second patch removes uninitialised `lifetbs%engre` references that break
newer Fortran builds. Use the MKL libraries or system LAPACK/BLAS to match
your environment.

## Calculation workflow

All original EPIC STAR input files remain valid. The QE 8 port adds the
external-eigenvalue path needed for mixed-functional (e.g. PBE DFPT + r2SCAN
bands) and VCA/SOC runs.

1. **SCF:** `pw.x` with fixed occupations (`occupations='fixed'`) for the
   polar/Frohlich workflow. Use the GPU build and your chosen functional.
2. **DFPT dV_scf:** `ph.x` (`lfroh`/dielectric step if needed). Optional
   `frohlich.x` is only needed for polar materials.
3. **SCF with empty bands:** rerun `pw.x` with enough conduction bands.
4. **EPA matrix elements:** `ph.x` with
   `electron_phonon='epa', trans=.false.` to write `prefix.epa.k`.
   The overlay's `phq_readin.f90` guard permits this with fixed occupations.
5. **Dense NSCF:** run `pw.x` on the dense k-grid. Convert it with:

   ```bash
   python qe2boltz-epic.py PREFIX nscf.out --epa-eig
   ```

   This writes the BoltzTraP directory and `PREFIX.epa.eig`. The converter
   detects QE 8 scalar, LSDA, noncollinear, and spin-orbit output, preserves
   fractional `number of electrons` (VCA), and refuses LSDA external-eigenvalue
   output.
6. **BoltzTraP:** run `BoltzTraP BoltzTraP.def` in the generated directory to
   obtain `prefix.transdos`, `prefix.sigxx`, and `prefix.curv`.
7. **`epic.x`:** use the normal input. To override `epa.k` eigenvalues with
   the dense NSCF energies, add the external eigenvalue filename as the
   **optional 7th line** of the `epic.x` input:

   ```text
   Si.epa.eig
   ```

   The first line of that text file is `nk nb`; each following line contains
   `kx ky kz e1 e2 ...`, with k in **crystal coordinates** and energies in
   **eV**. `nk`/`nb` may exceed the `epa.k` dimensions; the first `nbnd` bands
   are used and every `epa.k` k-point (including k+q points) must occur in
   the file within 1e-5 in crystal coordinates. Leave the 7th line blank to
   use `epa.k` energies directly.
8. **`tau.epic.x`:** use the normal input. Line 2 is the spin degeneracy:
   `2` for scalar calculations, `1` for LSDA or noncollinear/SOC spinor
   calculations. The `imp`/`tf-eph` scattering choice is unchanged.

## Functional/VCA/SOC notes

- **r2SCAN:** QE 8's `ph.x` still stops for meta-GGA functionals (the phonon
  derivative of the meta-GGA potential is not implemented in this tree).
  The supported r2SCAN workflow here is therefore a **mixed** one:
  PBE DFPT/`epa.k` + r2SCAN dense-band eigenvalues via `qe2boltz-epic.py
  --epa-eig` and the optional 7th line of `epic.x`. Treat the resulting
  mobility as mixed-functional, not pure r2SCAN DFPT. A pure r2SCAN DFPT port
  would require implementing meta-GGA phonon derivatives in QE itself.
- **VCA:** generate the VCA UPF with `virtual_v2.x` from two pseudopotentials
  with compatible valence/projector structure. `qe2boltz-epic.py` reads the
  fractional `number of electrons` from the QE output and writes it as the
  real-valued BoltzTraP `nval`; `epic.x` only needs the consistent DFT/DFPT
  data and `epa.k`. (BoltzTraP's `bandana` uses `INT(nval/spinorbit)` for its
  band-edge logic, so noninteger electron counts are supported.)
- **SOC:** use fully relativistic pseudopotentials with
  `noncolin=.true., lspinorb=.true.` in the QE inputs. The converter writes
  `prefix.energyso` and `epic.x` reads `nspin=4` with spinor band weights;
  set `tau.in` spin degeneracy (`gs`) to `1`. `--soc` forces spinor handling
  if a QE output lacks the usual `with spin-orbit` line. The noncollinearity
  path was smoke-tested without SOC using a scalar pseudopotential; a full
  SOC production run requires a fully relativistic UPF and is not included
  in the smoke test.

## GPU acceleration

- `pw.x` and `ph.x` use the `dm_qe` CUDA/OpenACC build; the `ph.x` EPA stage
  prints `GPU acceleration is ACTIVE` and runs the DFPT/EPA device kernels on
  the visible GPUs. For multi-GPU runs, restrict each MPI rank to one GPU
  according to your MPI/GPU launch setup.
- `epic.f90` includes OpenACC offload regions for the two heavy table-build
  loops (Gaussian energy tables and the `el_ph_abs` matrix tables). They are
  active when compiled with `-acc` (the dm_qe build uses `-acc`) and fall back
  to host execution when OpenACC is not available.
- `tau.epic.x` is a lightweight serial post-processing program and was not
  offloaded; run it after the GPU-heavy PW/PH/EPA stages.

## Limitations and verified smoke checks

- QE 8 meta-GGA DFPT (`ph.x` + r2SCAN) is not implemented and remains an
  explicit error in QE.
- `frohlich.x` is built from the upstream source; a full polar/Frohlich
  regression is not part of the Si smoke test.
- `epic.x` external eigenvalues match k-points by crystal-coordinate modulo
  reciprocal lattice vectors; generate `PREFIX.epa.eig` from an NSCF grid
  containing all k/q points present in `PREFIX.epa.k`.
- Verified during this port: dm_qe compiled with Libxc/r2SCAN; `ph.x`
  `electron_phonon='epa'` smoke on Si with GPU active; `epic.x` external
  eigenvalue path; `tau.epic.x` end-to-end smoke; `qe2boltz-epic.py` on QE 8
  scalar, r2SCAN NSCF, noncollinear-without-SOC, and fractional-nelectron
  outputs; OpenACC `epic.x` build and smoke run with `-acc`.
