!-----------------------------------------------------------------------
! EPIC STAR generalized Eliashberg calculation (epic.x)
!
! Purpose
!   Read the electron-phonon matrix elements (prefix.epa.k) produced by
!   ph.x with electron_phonon='epa', accumulate the short-range and
!   long-range generalized Eliashberg functions on the valence/conduction
!   energy grids, and write prefix.epic.g2, prefix.epic.F and
!   (when available) prefix.epic.invq2 for tau.epic.x.
!
! Input (standard input, one group per line):
!   1. epa-file name (unformatted prefix.epa.k)
!   2. output prefix
!   3. job type (currently 'epic')
!   4. VBM, dE_v, N_v, nbnd_min_v, nbnd_max_v
!   5. CBM, dE_c, N_c, nbnd_min_c, nbnd_max_c
!   6. electron Gaussian width and phonon Gaussian width (eV)
!   7. optional external eigenvalue filename; blank or EOF uses the
!      eigenvalues stored in the epa.k file.
!   8. optional Brillouin-zone integration method for the electronic
!      double-delta: 'gaussian' (default, backward compatible) or
!      'tetrahedron' (linear tetrahedron integration on the uniform k mesh).
!      The phonon-frequency integration over q keeps the Gaussian width from
!      line 6; in tetrahedron mode the electron Gaussian width is unused.
!   9. optional Frohlich qdir table (prefix.dyn1.froh.qdir).  When present,
!      the long-range subtraction uses the direction-dependent vertex and
!      writes prefix.epic.qdir; otherwise the legacy spherical invq2 path is
!      used.  The line may be omitted or blank.
!  10. optional Q2D table (prefix.dyn1.froh.q2d, format 'EPIC STAR frohlich
!      q2d v1').  When present, the q=0 long-wavelength Q2D dipolar
!      contribution is added to g2 using the existing band-overlap weights;
!      Gaussian mode only.  The .froh companion is expected to have zero 3D
!      coupling (frohlich.x lfroh_2d=.true.).
!  11. optional wavefunction M/S -> |g(k,q)|^2 table (legacy sidecar path).
!  12. optional Fortran direct Q2D configuration file.  When nonblank, epic.x
!      reads prefix.save wavefunctions and a QE dyn1.xml itself, performs the
!      FFT/M/S overlap and Q2D vertex extraction in q2d_wfc_mod, writes a
!      temporary M/S table and then evaluates the q-grid Keldysh rate into
!      prefix.epic.q2d.  Lines 11 and 12 are mutually exclusive in practice
!      (line 12 takes precedence; line 11 may be blank).
!
! External eigenvalue file format (used for mixed-functional workflows such
! as PBE DFPT + r2SCAN bands):
!   line 1: nk nbnd
!   lines 2..nk+1: kx ky kz e1 ... enbnd
! k is in crystal coordinates (modulo reciprocal lattice vectors) and
! energies are in eV.  qe2boltz-epic.py --epa-eig writes this file and
! expands the QE symmetry-reduced NSCF list over the full point-group star
! (plus time-reversed images for non-magnetic runs) so that every k and k+q
! point in epa.k can be matched; --no-time-reversal disables the latter in
! magnetically ordered calculations.
!
! Conventions
!   * Energies in the input and the epa.k file are in Ry internally; the
!     electronic grids and the Gaussian widths are specified in eV and
!     converted with rytoev.
!   * et is stored on the QE/EPA k-point order; for each q, xk is in crystal
!     coordinates and is converted to Cartesian before the matrix-element
!     calculation.  The legacy "average phonon frequency" record in the
!     .epic.g2/.epic.invq2 headers is written in cm^-1 as the q-point
!     average of sqrt(w2) per branch.
!   * OpenACC directives (compiled by dm-qe with -acc) offload the packed
!     active-window band slice (el_ph_win), the electronic Gaussian table
!     and the el_ph_abs build only on the optional EPIC_USE_GPU_CONTRACT=1
!     path.  That path calls the compact sparse FP64 CUDA kernel in
!     epic_gpu_sparse.cu (no dense weight matrix or cuBLAS GEMM); it is
!     opt-in and hardware dependent (L40S gains on q11, consumer 1:32
!     FP64 cards favor the host).  Host paths build the Gaussian table and
!     contract with OpenMP; symdyn_munu_fast handles small cells
!     (3*nat <= 24) while larger cells call the upstream symdyn_munu_new.
!     epa.k is indexed through its stream record markers so only owned q
!     payloads are read.  See README_DMQE.md / AUDIT.md for measurements.
!   * Gaussian mode uses a memory-bounded k/jj-blocked reduction.  The
!     temporary el_ph_abs chunk, accumulated pair matrices, and per-thread
!     weight vectors are sized from EPIC_MAX_MEM_MB (default 1024 MB,
!     workspace estimate); set EPIC_VERBOSE=1 to log the chosen chunk
!     sizes.  The default (EPIC_USE_BLAS=0) applies only nonzero Gaussian
!     weights directly to the output matrix; EPIC_USE_BLAS=1 selects the
!     dense host BLAS zgemv contraction.
!   * Compiling with MPI (dm-qe's standard -D__MPI build) distributes the
!     irreducible q blocks with deterministic greedy scheduling by nksqtot;
!     rank 0 reads and broadcasts the standard-input control values,
!     non-owners skip the large q payload records, and gavg/gavg_lr/v1/F
!     are summed with MPI_ALLREDUCE before rank 0 writes the output files.
!     All ranks must be launched with the same working directory and input.
!   * OpenMP threads and MPI ranks may be combined; set
!     OPENBLAS_NUM_THREADS=1 (or MKL_NUM_THREADS=1) when using host BLAS
!     from inside the OpenMP loop to avoid oversubscription.
!   * Optional input line 8 selects the electronic k-space double-delta
!     integration method: 'gaussian' (default; backward compatible with
!     7-line inputs), 'tetrahedron' (linear tetrahedron method on the
!     uniform k mesh built with QE opt_tetra_init and the q-specific little
!     group), or 'tetrahedron-optimized' (QE optimized tetrahedron stencil:
!     20 surrounding k points and the wlsm weights smooth each tetrahedron's
!     vertex energies and matrix elements; useful for sharper band-edge
!     features on the same mesh).  The phonon-frequency q sum still uses the
!     Gaussian width from line 6; the electron width is ignored in tetrahedron
!     modes.  Both Gaussian and tetrahedron scattering reductions are
!     OpenMP-parallel
!     (set OMP_NUM_THREADS); tetrahedron mode accumulates tetrahedra into
!     thread-local buffers and reduces them, so its last digits can depend on
!     the thread count.
!   * Tetrahedron mode requires a regular full k mesh compatible with the
!     q-specific little group and at least one non-degenerate energy gradient
!     (e.g. vertical same-band finite-frequency q=0 transitions have zero
!     exact double-delta weight).  As noted in the original EPIC STAR
!     supplementary note 4, linear tetrahedron integration of a gapped band
!     can give zero alpha^2F between a band edge not sampled by the k mesh
!     and the nearest sampled energy; the optimized mode reduces this by
!     extending the stencil to neighbouring cells, but is not a substitute
!     for a converged k mesh.  Keep Gaussian broadening as the default for
!     production convergence studies and compare methods on the same mesh.
!
! Original EPIC STAR implementation by Deng Tianqi (2020), adapted to the
! dm-qe/QE 8 build in this repository.
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
! Tetrahedron helpers for the linear double-delta k-integration.
!
! For one tetrahedron with vertex energies e(4) (initial band) and f(4)
! (final band) and target energies E0, E1, the integral over the simplex
! of
!     delta(E0 - sum_a lambda_a e_a) delta(E1 - sum_a lambda_a f_a)
!     * M(lambda)
! with linearly interpolated M is reduced analytically: the two planes
! intersect in a line segment inside the simplex, and the weights are
! obtained by integrating the barycentric coordinates over that segment.
! The factor 6 (the standard simplex volume factor) cancels between the
! numerator and denominator in epic.f90, but is retained so these weights
! can be compared with QE elph_tetra_mod conventions.
!
! Both energy orientations are returned: the second term in the scattering
! formula exchanges the initial/final target energies without exchanging
! the bands or the matrix element.
!-----------------------------------------------------------------------
module epic_tetra_mod
  use kinds, only : dp
  implicit none
  private
  public :: tetra_double_delta_weights, energy_grid_range
contains

  pure subroutine tetra_double_delta_weights(e, f, E0, E1, w)
    real(dp), intent(in) :: e(4), f(4), E0, E1
    real(dp), intent(out) :: w(4)
    real(dp) :: a(3), b(3), d(3), dhat(3), bxd(3), dax(3), xp(3)
    real(dp) :: lam0(4), lamd(4), lam_a(4), lam_b(4)
    real(dp) :: c1, c2, an2, bn2, dn, dn_abs, smin, smax, t
    real(dp) :: tol_l, tol_s
    integer :: i, iorient
    logical :: ok

    w = 0.d0
    a = e(1:3) - e(4)
    b = f(1:3) - f(4)
    an2 = dot_product(a, a)
    bn2 = dot_product(b, b)
    if (an2 <= 1.d-30 .or. bn2 <= 1.d-30) return

    d(1) = a(2)*b(3) - a(3)*b(2)
    d(2) = a(3)*b(1) - a(1)*b(3)
    d(3) = a(1)*b(2) - a(2)*b(1)
    dn = sqrt(dot_product(d, d))
    ! Parallel energy gradients make the two level planes coincide or
    ! disjoint; the exact linear-tetrahedron double delta is singular then.
    ! Such cases are zero here (e.g. vertical intra-band q=0 transitions).
    if (dn <= 1.d-12 * sqrt(an2 * bn2)) return

    dn_abs = dn
    dhat = d / dn_abs
    ! b x dhat and dhat x a give the minimum-norm solution of the two
    ! plane equations.
    bxd(1) = b(2)*dhat(3) - b(3)*dhat(2)
    bxd(2) = b(3)*dhat(1) - b(1)*dhat(3)
    bxd(3) = b(1)*dhat(2) - b(2)*dhat(1)
    dax(1) = dhat(2)*a(3) - dhat(3)*a(2)
    dax(2) = dhat(3)*a(1) - dhat(1)*a(3)
    dax(3) = dhat(1)*a(2) - dhat(2)*a(1)

    tol_l = 1.d-11
    tol_s = 1.d-13

    do iorient = 1, 2
      if (iorient == 1) then
        c1 = E0 - e(4)
        c2 = E1 - f(4)
      else
        c1 = E1 - e(4)
        c2 = E0 - f(4)
      end if
      xp = (c1 * bxd + c2 * dax) / dn_abs
      lam0(1:3) = xp
      lam0(4) = 1.d0 - xp(1) - xp(2) - xp(3)
      lamd(1:3) = dhat
      lamd(4) = -dot_product(dhat, (/ 1.d0, 1.d0, 1.d0 /))

      smin = -huge(1.d0)
      smax =  huge(1.d0)
      ok = .true.
      do i = 1, 4
        if (abs(lamd(i)) < 1.d-13) then
          if (lam0(i) < -tol_l) then
            ok = .false.
            exit
          end if
        else
          t = -lam0(i) / lamd(i)
          if (lamd(i) > 0.d0) then
            smin = max(smin, t)
          else
            smax = min(smax, t)
          end if
        end if
      end do
      if (.not. ok) cycle
      if (smax <= smin + tol_s * max(1.d0, abs(smin), abs(smax))) cycle

      lam_a = lam0 + smin * lamd
      lam_b = lam0 + smax * lamd
      do i = 1, 4
        w(i) = w(i) + 3.d0 * (smax - smin) / dn_abs * (lam_a(i) + lam_b(i))
      end do
    end do
  end subroutine tetra_double_delta_weights

  pure subroutine energy_grid_range(ee, de, nmax, emin, emax, jlo, jhi)
    real(dp), intent(in) :: ee, de, emin, emax
    integer, intent(in) :: nmax
    integer, intent(out) :: jlo, jhi
    real(dp) :: tol, dabs

    jlo = 1
    jhi = 0
    if (nmax <= 0 .or. de == 0.d0) return
    tol = 1.d-10 * max(1.d0, abs(emin), abs(emax), abs(ee))
    if (de > 0.d0) then
      jlo = max(1, ceiling((emin - tol - ee) / de) + 1)
      jhi = min(nmax, floor((emax + tol - ee) / de) + 1)
    else
      dabs = -de
      jlo = max(1, ceiling((ee - emax - tol) / dabs) + 1)
      jhi = min(nmax, floor((ee - emin + tol) / dabs) + 1)
    end if
  end subroutine energy_grid_range

end module epic_tetra_mod

module epic_blas_mod
  use kinds, only : dp
  implicit none
  interface
    subroutine zgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
      import :: dp
      character(len=1), intent(in) :: trans
      integer, intent(in) :: m, n, lda, incx, incy
      complex(dp), intent(in) :: alpha, beta
      complex(dp), intent(in) :: a(*), x(*)
      complex(dp), intent(inout) :: y(*)
    end subroutine zgemv
  end interface
end module epic_blas_mod

module epic_profile_mod
  use kinds, only : dp
  implicit none
  real(dp), save :: prof_sym_time = 0.0_dp
  real(dp), save :: prof_build_time = 0.0_dp
  real(dp), save :: prof_contract_time = 0.0_dp
contains
  function wall_time() result(t)
    real(dp) :: t
    integer(8) :: count, rate
    call system_clock(count, rate)
    if (rate > 0) then
      t = dble(count) / dble(rate)
    else
      t = 0.0_dp
    end if
  end function wall_time
end module epic_profile_mod

module epic_stream_mod
  use kinds, only : dp
  implicit none
  private
  public :: index_unformatted_stream
contains
  ! index_unformatted_stream: scan the 4-byte record markers of a Fortran
  ! unformatted sequential file connected for stream access and return the
  ! byte position of every record marker and payload length.  The real
  ! epa.k records are far below 2 GB, so the standard 4-byte record markers
  ! written by gfortran/nvfortran/pgfortran are used.  This lets EPIC skip
  ! non-owner q payloads and read only the records it needs instead of
  ! transferring every payload twice.
  subroutine index_unformatted_stream(unit, rec_pos, rec_len, nrec, ierr)
    integer, intent(in) :: unit
    integer(kind=8), allocatable, intent(out) :: rec_pos(:), rec_len(:)
    integer, intent(out) :: nrec, ierr
    integer(kind=8) :: fsize, pos, lrec
    integer(kind=4) :: len4, tail4
    integer :: i

    ierr = 0
    nrec = 0
    inquire(unit=unit, size=fsize, iostat=ierr)
    if (ierr /= 0 .or. fsize <= 0_8) then
      if (ierr == 0) ierr = 1
      return
    end if
    ! First pass: count records and validate the stream ends on a record
    ! boundary.  Only marker bytes are read, not payloads.
    pos = 1_8
    do while (pos <= fsize)
      read(unit, pos=pos, iostat=ierr) len4
      if (ierr /= 0 .or. len4 < 0) then
        ierr = 1
        return
      end if
      lrec = int(len4, 8)
      if (pos + 8_8 + lrec - 1_8 > fsize) then
        ierr = 2
        return
      end if
      pos = pos + 8_8 + lrec
      nrec = nrec + 1
    end do
    allocate(rec_pos(nrec), rec_len(nrec))
    ! Second pass: store marker positions and lengths, checking the trailing
    ! marker of each record against its leading marker.
    pos = 1_8
    do i = 1, nrec
      read(unit, pos=pos, iostat=ierr) len4
      if (ierr /= 0 .or. len4 < 0) then
        ierr = 1
        return
      end if
      rec_pos(i) = pos
      rec_len(i) = int(len4, 8)
      read(unit, pos=pos + 4_8 + rec_len(i), iostat=ierr) tail4
      if (ierr /= 0 .or. tail4 /= len4) then
        ierr = 1
        return
      end if
      pos = pos + 8_8 + rec_len(i)
    end do
  end subroutine index_unformatted_stream
end module epic_stream_mod

#ifdef __CUDA
module epic_gpu_bind_mod
  use iso_c_binding
  implicit none
  interface
    ! Sparse FP64 CUDA contraction in epic_gpu_sparse.cu.  Array dummies are
    ! passed through !$acc host_data use_device so the C entry point receives
    ! the OpenACC device addresses of the current chunk.
    integer(c_int) function epic_gpu_sparse_contract( &
        el_ph_abs, gauss_ee, wk, ikks, ikqs, pair_jj_list, pair_kk_list, &
        sum_dev, vtmp1_dev, lr_dev, mmat, nmodes, nsub, nsub_stride, &
        nkstot, nkstot_stride, jjmax, nk0, nkchunk, jj0, ndemax, &
        npairs_active, weight0) bind(c, name="epic_gpu_sparse_contract")
      import :: c_int, c_double, c_double_complex
      complex(c_double_complex), intent(in) :: el_ph_abs(*)
      real(c_double), intent(in) :: gauss_ee(*), wk(*)
      integer(c_int), intent(in) :: ikks(*), ikqs(*), pair_jj_list(*), pair_kk_list(*)
      complex(c_double_complex), intent(inout) :: sum_dev(*)
      real(c_double), intent(inout) :: vtmp1_dev(*), lr_dev(*)
      integer(c_int), value :: mmat, nmodes, nsub, nsub_stride
      integer(c_int), value :: nkstot, nkstot_stride, jjmax
      integer(c_int), value :: nk0, nkchunk, jj0, ndemax, npairs_active
      real(c_double), value :: weight0
    end function epic_gpu_sparse_contract
  end interface
end module epic_gpu_bind_mod
#endif

program epic
  use kinds, only : dp
  use constants, only : ry_to_cmm1, rytoev, degspin, eps8, eps12, tpi, bohr_radius_angs
  use symm_base, only : t_rev_sym => t_rev
  use epic_tetra_mod, only : tetra_double_delta_weights, energy_grid_range
  use epic_blas_mod, only : zgemv
  use epic_profile_mod, only : wall_time, prof_sym_time, prof_build_time, prof_contract_time
  use epic_stream_mod, only : index_unformatted_stream
  use q2d_keldysh_mod, only : q2d_compute_energy_rates
  use q2d_wfc_mod, only : q2d_build_ms_table_direct
#ifdef __CUDA
  use epic_gpu_bind_mod, only : epic_gpu_sparse_contract
#endif
#ifdef _OPENMP
  use omp_lib, only : omp_get_max_threads
#endif
  USE ktetra, only : tetra_type, tetra, ntetra, nntetra, wlsm, opt_tetra_init
#ifdef __MPI
  use mpi
#endif
  implicit none

  integer, parameter :: nwin = 2
  integer, parameter :: uni = 101
  integer, parameter :: uno = 102
  integer, parameter :: uno2 = 103
  real(dp), parameter :: epsw2 = (10_dp / ry_to_cmm1)**2

  logical :: minus_q, time_reversal, ltmp, use_tetra
  logical, allocatable :: lgamma_iq(:)
  integer, allocatable :: pair_of_full(:)
  character(len=64) :: integ_method
  integer :: kunit
  integer :: nmodes, nqs, nspin, nbnd, nkstot, nksqtot, &
      nat, nsymq, irotmq, iq, ik, ikk, ikq, ibnd, jbnd, isub, jsub, &
      nu, mu, vu, ipert, jpert, ii, jj, kk, ll, mm, nn, ijob, nt, v, &
      nev, bvmin, bvmax, nec, bcmin, bcmax, ndist, nepmax, &
      nemin, nemax, ndemax, nde(nwin), ne(nwin), nepair(nwin), bpair(2, nwin), &
      s(3, 3, 48), invs(48), t_rev(48), nsubbnd(nwin), nsym, nq, isq(48), imq, dq, &
      nq1, nq2, nq3, nk1, nk2, nk3, k1, k2, k3, tfst, tlst, elph_nbnd_min, elph_nbnd_max,nbnd_fs
  real(dp) :: weight, factor, gbuf,&
      ev, dev, ec, dec, wspin, &
      ee(nwin), de(nwin), invde(nwin), xq(3), at(3, 3), bg(3, 3), sxq(3,48)
  real(dp) :: weight0, weight1, weight2, wmnkq, gtmp1,&
      gtmp2, sigma2, sigmap2, alat, volume, tpiba, invq2, el_ph_lr, tmp, dEmax,&
      sigmap_sqrttpi_m1, vtmp1
  integer :: nwin_old, nmodes_old, kkmin, kkmax
  logical :: overhw, use_ext_eig, use_qdir, use_q2d
  integer :: ios, nk_ext, nbnd_ext, ik_ext
  integer :: ext_nbucket
  integer, allocatable :: ext_head(:), ext_next(:)
  character(len=256) :: fni, prefix, job, fmt, eigfile, qdirfile, q2dfile, dummyc
  character(len=256) :: q2d_ms_file, q2d_direct_file
  logical :: use_q2d_full, use_q2d_direct
  integer :: q2d_ierr, q2d_nmodes_e, q2d_nE, q2d_ii, q2d_jj, q2d_nu, q2d_unit, q2d_nrows
  real(dp), allocatable :: q2d_egrid_w(:), q2d_rate_w(:,:)
  character(len=32) :: s1, s2, s3, s4, s5
  character(len=64) :: env_buf
  real(dp) :: dx
  integer :: epic_max_mem_mb, epic_use_blas_int, epic_threads
  integer :: env_status, env_ios
  logical :: epic_use_blas, epic_verbose
  logical :: gpu_contract
  logical :: gauss_ee_gpu_persistent
  integer :: max_nsub, max_nkstot
  integer :: mpi_rank, mpi_size, mpi_ierr, nreduce
  real(dp) :: prof_t0, prof_t1, prof_hash_total, prof_match_total
  real(dp) :: prof_qread, prof_win, prof_write, prof_tmp0
  real(dp) :: prof_pack, prof_ep, prof_call, prof_sub0
  integer(kind=8), allocatable :: rec_pos(:), rec_len(:)
  integer :: nrec_file, qrec_base
  real(dp) :: eb_g, half_g
  integer :: jlo_g, jhi_g
  integer :: nqdir, nmodes_qdir, nmodes_q2d, iqdir, idir_q
  real(dp) :: qdir_qx, qdir_qy, qdir_qz, qdir_ww, qdir_tt, qdir_pp, qdir_fr, qdir_cc
  real(dp) :: qhat_q(3), normq, qdot, best_qdot
  real(dp) :: q2d_area_ang2, q2d_c_ang, q2d_freq, q2d_alpha(3,3)
  real(dp), allocatable :: q2d_c2_in(:), q2d_c2_out(:), q2d_s2(:), q2d_weight(:)
  integer :: gpu_status
  integer :: ws_max_pairs
  logical :: ws_gpu_created
  complex(dp), allocatable :: ws_sum_dev(:,:)
  real(dp), allocatable :: ws_vtmp1_dev(:), ws_lr_dev(:)
  integer, allocatable :: ws_pair_jj(:), ws_pair_kk(:)

  real(dp), allocatable :: gavg(:,:,:,:)
  real(dp), allocatable :: qdir_qhat(:,:), qdir_c2(:,:), qdir_w(:), lr_q_weight(:)
  real(dp), allocatable :: gavg_lr(:,:,:,:)
  real(dp), allocatable :: gavg_q2d(:,:,:,:)
  real(dp), allocatable :: F(:,:)
  real(dp), allocatable :: degrid(:,:,:)
  real(dp), allocatable :: v1(:,:,:,:)
  real(dp), allocatable :: egrid(:,:,:)
  real(dp), allocatable :: x_q(:,:)
  real(dp), allocatable :: wq(:)
  real(dp), allocatable :: w2(:)
  real(dp), allocatable :: wavg(:)
  real(dp), allocatable :: invw2(:)
  real(dp), allocatable :: invw(:)
  real(dp), allocatable :: omega(:)
  complex(dp), allocatable :: dyn(:,:)
  real(dp), allocatable :: xk(:,:)
  real(dp), allocatable :: wk(:)
  real(dp), allocatable :: et(:,:)
  real(dp), allocatable :: xk_ext(:,:)
  real(dp), allocatable :: et_ext(:,:)
  real(dp), allocatable :: et_col(:,:)
  real(dp), allocatable :: gauss_ee(:,:,:)
  real(dp), allocatable :: gauss_ep(:,:,:,:,:)
  real(dp), allocatable :: wght(:,:,:,:)
  integer, allocatable :: ikks(:)
  integer, allocatable :: ikqs(:)
  integer, allocatable :: irt(:,:)
  real(dp), allocatable :: rtau(:,:,:)
  complex(dp), pointer :: u(:,:)
  complex(dp), allocatable :: el_ph_mat(:,:,:,:)
  complex(dp), allocatable :: el_ph_win(:,:,:,:)
  complex(dp), allocatable :: el_ph_abs(:,:,:,:,:)
  complex(dp), allocatable :: el_ph_sum(:,:)
  integer(8), allocatable :: q_load(:)
  integer :: q_owner
  integer(8) :: q_cost

#ifdef __MPI
  call MPI_INIT(mpi_ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, mpi_rank, mpi_ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, mpi_size, mpi_ierr)
#else
  mpi_rank = 0
  mpi_size = 1
#endif
  prof_hash_total = 0.0_dp
  prof_match_total = 0.0_dp
  epic_max_mem_mb = 1024
  epic_use_blas = .false.
  epic_verbose = .false.
  gpu_contract = .false.
  ws_gpu_created = .false.
  call get_environment_variable('EPIC_MAX_MEM_MB', env_buf, status=env_status)
  if (env_status == 0) then
    read(env_buf, *, iostat=env_ios) epic_use_blas_int
    if (env_ios == 0 .and. epic_use_blas_int > 0) epic_max_mem_mb = epic_use_blas_int
  end if
  call get_environment_variable('EPIC_USE_BLAS', env_buf, status=env_status)
  if (env_status == 0) then
    read(env_buf, *, iostat=env_ios) epic_use_blas_int
    if (env_ios == 0) epic_use_blas = (epic_use_blas_int /= 0)
  end if
  call get_environment_variable('EPIC_VERBOSE', env_buf, status=env_status)
  if (env_status == 0) then
    read(env_buf, *, iostat=env_ios) epic_use_blas_int
    if (env_ios == 0) epic_verbose = (epic_use_blas_int /= 0)
  end if
#ifdef __CUDA
  ! Sparse FP64 CUDA contraction is opt-in with EPIC_USE_GPU_CONTRACT=1.
  ! It builds only the nonzero Gaussian weights in shared memory and keeps
  ! the host summation order; the default remains host direct-sparse.
  gpu_contract = .false.
  ws_gpu_created = .false.
  call get_environment_variable('EPIC_USE_GPU_CONTRACT', env_buf, status=env_status)
  if (env_status == 0) then
    read(env_buf, *, iostat=env_ios) epic_use_blas_int
    if (env_ios == 0) gpu_contract = (epic_use_blas_int /= 0)
  end if
#endif
#ifdef _OPENMP
  epic_threads = max(1, omp_get_max_threads())
#else
  epic_threads = 1
#endif
  eigfile = ' '
  integ_method = 'gaussian'
  if (mpi_rank == 0) then
    write(6, '("Reading standard input")')
    read(5, '(a)') fni
    read(5, '(a)') prefix
    read(5, '(a)') job
    read(5, *) ev, dev, nev, bvmin, bvmax
    read(5, *) ec, dec, nec, bcmin, bcmax
    read(5, *) gtmp1, gtmp2
    read(5, '(a)', iostat=ios) eigfile
    read(5, '(a)', iostat=ios) integ_method
    if (ios /= 0) integ_method = 'gaussian'
    qdirfile = ' '
    read(5, '(a)', iostat=ios) qdirfile
    if (ios /= 0) qdirfile = ' '
    q2dfile = ' '
    read(5, '(a)', iostat=ios) q2dfile
    if (ios /= 0) q2dfile = ' '
    q2d_ms_file = ' '
    read(5, '(a)', iostat=ios) q2d_ms_file
    if (ios /= 0) q2d_ms_file = ' '
    q2d_direct_file = ' '
    read(5, '(a)', iostat=ios) q2d_direct_file
    if (ios /= 0) q2d_direct_file = ' '
  end if
#ifdef __MPI
  if (mpi_size > 1) then
    call MPI_BCAST(fni, len(fni), MPI_CHARACTER, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(prefix, len(prefix), MPI_CHARACTER, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(job, len(job), MPI_CHARACTER, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(ev, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(dev, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(nev, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(bvmin, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(bvmax, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(ec, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(dec, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(nec, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(bcmin, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(bcmax, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(gtmp1, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(gtmp2, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(eigfile, len(eigfile), MPI_CHARACTER, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(integ_method, len(integ_method), MPI_CHARACTER, 0, &
        MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(qdirfile, len(qdirfile), MPI_CHARACTER, 0, &
        MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(q2dfile, len(q2dfile), MPI_CHARACTER, 0, &
        MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(q2d_ms_file, len(q2d_ms_file), MPI_CHARACTER, 0, &
        MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(q2d_direct_file, len(q2d_direct_file), MPI_CHARACTER, 0, &
        MPI_COMM_WORLD, mpi_ierr)
  end if
#endif
  if (nev <= 0 .or. nec <= 0 .or. dev == 0.d0 .or. dec == 0.d0) then
    write(0, '("invalid energy-grid parameters for valence/conduction windows")')
    stop 1
  endif
  if (gtmp1 <= 0.d0 .or. gtmp2 <= 0.d0) then
    write(0, '("electron and phonon Gaussian widths must be positive")')
    stop 1
  endif
  use_ext_eig = (len_trim(eigfile) > 0)
  ! Optional line 8 selects the electronic k-space double-delta integration
  ! method.  Older seven-line inputs (including blank line 7) default to the
  ! Gaussian broadening.
  integ_method = adjustl(integ_method)
  do ii = 1, len_trim(integ_method)
    if (integ_method(ii:ii) >= 'A' .and. integ_method(ii:ii) <= 'Z') then
      integ_method(ii:ii) = achar(iachar(integ_method(ii:ii)) + 32)
    end if
  end do
  if (len_trim(integ_method) == 0) integ_method = 'gaussian'
  select case (trim(integ_method))
  case ('gaussian', 'gauss')
    use_tetra = .false.
    integ_method = 'gaussian'
  case ('tetrahedron', 'tetra')
    use_tetra = .true.
    tetra_type = 1
    integ_method = 'tetrahedron'
  case ('tetrahedron-optimized', 'tetrahedron_opt', 'optimized-tetrahedron', &
        'opt-tetra', 'tetra-opt')
    use_tetra = .true.
    tetra_type = 2
    integ_method = 'tetrahedron-optimized'
  case default
    write(0, '("unsupported integration method: ", a)') trim(integ_method)
    stop 1
  end select
  if (mpi_rank == 0) then
    write(6, '("    integration method: ", a)') trim(integ_method)
  end if
  ! job type, other terms are reserved for testing
  if (trim(job) .eq. 'epic') then
    ijob = 5
  else
    write(0, '("Error: wrong job type")')
    stop 1
  endif
  ! Index the unformatted epa.k once through its stream record markers.
  ! The first pass only needs the branch frequencies w2 (record 29 within
  ! each 32-record q block); the q loop then seeks directly to owned q
  ! blocks instead of walking every payload record twice.
  open(uni, file = fni, form = 'unformatted', access = 'stream', &
      status = 'old', action = 'read')
  if (mpi_size > 1) then
    ! Rank 0 scans the record markers once and broadcasts the index.  All
    ! ranks still open their own stream handle below for owned-q payload
    ! reads, but they no longer repeat the full-file metadata scan.
    if (mpi_rank == 0) call index_unformatted_stream(uni, rec_pos, rec_len, nrec_file, ios)
    call MPI_BCAST(ios, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_ierr)
    if (ios == 0) call MPI_BCAST(nrec_file, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_ierr)
    if (mpi_ierr /= MPI_SUCCESS) then
      write(0, '("MPI_BCAST failed for epa.k index with code ",i0)') mpi_ierr
      stop 1
    end if
    if (ios /= 0 .or. nrec_file < 2) then
      write(0, '("failed to index unformatted epa.k: ", a, " on rank 0")') trim(fni)
      stop 1
    end if
    if (mpi_rank /= 0) allocate(rec_pos(nrec_file), rec_len(nrec_file))
    call MPI_BCAST(rec_pos, nrec_file, MPI_INTEGER8, 0, MPI_COMM_WORLD, mpi_ierr)
    call MPI_BCAST(rec_len, nrec_file, MPI_INTEGER8, 0, MPI_COMM_WORLD, mpi_ierr)
    if (mpi_ierr /= MPI_SUCCESS) then
      write(0, '("MPI_BCAST failed for epa.k offsets with code ",i0)') mpi_ierr
      stop 1
    end if
  else
    call index_unformatted_stream(uni, rec_pos, rec_len, nrec_file, ios)
    if (ios /= 0 .or. nrec_file < 2) then
      write(0, '("failed to index unformatted epa.k: ", a)') trim(fni)
      stop 1
    end if
  end if
  read(uni, pos = rec_pos(2) + 4_8) ii, nat, ii, ii, nsym, ii, ii, &
      ii, nspin, nbnd, nmodes, nqs
  if (nrec_file < 16 + 32*nqs) then
    write(0, '("epa.k record count inconsistent with header: nrec=", i0, &
        & ", expected at least ", i0)') nrec_file, 16 + 32*nqs
    stop 1
  end if
  allocate( w2(nmodes))
  allocate( wavg(nmodes))
  wavg = 0.d0
  dEmax = 0.d0
  do iq = 1, nqs
    qrec_base = 17 + 32*(iq - 1)
    read(uni, pos = rec_pos(qrec_base + 29) + 4_8) (w2(ll), ll = 1, nmodes)
    do ll = 1, nmodes
      if (w2(ll) > 0.d0) then
        if (sqrt(w2(ll)) > dEmax) then
          dEmax = sqrt(w2(ll))
        end if
        wavg(ll) = wavg(ll) + sqrt(w2(ll))
      end if
    end do
  end do
  ! Legacy header field expected by tau.epic (average phonon frequency in
  ! cm^-1); compute the branch-averaged value over the irreducible q points
  ! instead of writing a placeholder zero.
  if (nqs > 0) wavg = wavg / dble(nqs) * ry_to_cmm1
  dEmax = dEmax + 5.d0 * gtmp2 / rytoev
  allocate(lgamma_iq(nqs))

  if (mpi_rank == 0) write(6, '("Reading file ", a)') trim(fni)
  read(uni, pos = rec_pos(1) + 4_8) s1, s2, s3
  if (mpi_rank == 0) then
    write(6, '("    title: ", a, ", date: ", a, ", time: ", a)') &
        trim(s1), trim(s2), trim(s3)
  end if
  read(uni, pos = rec_pos(2) + 4_8) ii, nat, ii, ii, ii, ii, ii, &
      ii, nspin, nbnd, nmodes, nqs
  write(s1, '(i8)') nqs
  write(s2, '(i8)') nbnd
  write(s3, '(i8)') nspin
  write(s4, '(i8)') nmodes
  if (ijob .eq. 4 .and. nmodes .ne. nmodes_old) then
    write(0,'("wrong nmodes in input")')
    stop 1
  endif
  if (mpi_rank == 0) then
    write(6, '("    nqs = ", a, " nbnd = ", a, " nspin = ", a, &
        " nmodes = ", a)') trim(adjustl(s1)), trim(adjustl(s2)), &
        trim(adjustl(s3)), trim(adjustl(s4))
  end if
  use_qdir = .false.
  allocate(lr_q_weight(nmodes))
  lr_q_weight = 1.0_dp
  if (len_trim(qdirfile) > 0) then
    open(104, file=trim(qdirfile), status='old', form='formatted', iostat=ios)
    if (ios /= 0) then
      write(0, '("cannot open qdir Frohlich table: ", a)') trim(qdirfile)
      stop 1
    end if
    read(104, '(a)') dummyc
    read(104, *, iostat=ios) nqdir, nmodes_qdir
    if (ios /= 0 .or. nqdir < 1 .or. nmodes_qdir /= nmodes) then
      write(0, '("invalid qdir Frohlich table header: nmodes = ", i0)') nmodes_qdir
      stop 1
    end if
    allocate(qdir_qhat(3, nqdir), qdir_c2(nmodes, nqdir), qdir_w(nqdir))
    do iqdir = 1, nqdir
      read(104, *) qdir_qx, qdir_qy, qdir_qz, qdir_ww, qdir_tt, qdir_pp
      qdir_qhat(:, iqdir) = (/ qdir_qx, qdir_qy, qdir_qz /)
      qdir_w(iqdir) = qdir_ww
      do nu = 1, nmodes
        read(104, *) qdir_fr, qdir_cc
        qdir_c2(nu, iqdir) = qdir_cc
      end do
    end do
    close(104)
    use_qdir = .true.
    if (mpi_rank == 0) then
      write(6, '("    qdir Frohlich table: ", a, ", nqdir = ", i0)') &
          trim(qdirfile), nqdir
    end if
  end if
  use_q2d = .false.
  if (len_trim(q2dfile) > 0) then
    open(105, file=trim(q2dfile), status='old', form='formatted', iostat=ios)
    if (ios /= 0) then
      write(0, '("cannot open q2d Frohlich table: ", a)') trim(q2dfile)
      stop 1
    end if
    read(105, '(a)') dummyc
    read(105, *, iostat=ios) nmodes_q2d, q2d_area_ang2, q2d_c_ang
    if (ios /= 0 .or. nmodes_q2d /= nmodes .or. q2d_area_ang2 <= 0.0_dp) then
      write(0, '("invalid q2d Frohlich table: nmodes = ",i0," area = ",es12.4)') &
          nmodes_q2d, q2d_area_ang2
      stop 1
    end if
    do ii = 1, 3
      read(105, *) q2d_alpha(ii, 1:3)
    end do
    allocate(q2d_c2_in(nmodes), q2d_c2_out(nmodes), q2d_s2(nmodes), &
             q2d_weight(nmodes))
    do nu = 1, nmodes
      read(105, *) q2d_freq, q2d_c2_in(nu), q2d_c2_out(nu), q2d_s2(nu)
    end do
    close(105)
    use_q2d = .true.
    q2d_weight = 0.0_dp
    if (use_tetra) then
      write(0, '("q2d Frohlich correction is currently implemented only in Gaussian mode")')
      stop 1
    end if
    if (mpi_rank == 0) then
      write(6, '("    q2d Frohlich table: ", a, ", area = ", f12.6, " Ang^2")') &
          trim(q2dfile), q2d_area_ang2
    end if
  end if
  use_q2d_direct = (len_trim(q2d_direct_file) > 0)
  if (use_q2d_direct) then
    use_q2d_full = .true.
    if (mpi_rank == 0) write(6, '("q2d direct Fortran wavefunction table requested: ",a)') &
        trim(q2d_direct_file)
    if (len_trim(q2d_ms_file) > 0 .and. mpi_rank == 0) then
      write(6, '("q2d direct mode overrides external ms table: ",a)') trim(q2d_ms_file)
    end if
    q2d_ms_file = trim(prefix)//'.epic.q2d.ms'
  else
    use_q2d_full = (len_trim(q2d_ms_file) > 0)
  end if
  if (use_q2d_full) then
    if (use_q2d) then
      if (mpi_rank == 0) write(6, '("q2d keldysh table supplied; ignoring q->0 q2d table")')
      use_q2d = .false.
    end if
  end if
  if (use_ext_eig) then
    call read_external_eig(trim(eigfile), xk_ext, et_ext, nk_ext, nbnd_ext)
    if (nbnd_ext < nbnd) then
      write(0, '("external eigenvalue file has fewer bands than epa.k")')
      stop 1
    endif
    if (mpi_rank == 0) then
      write(6, '("    external eigenvalues: ", a, " nk = ", i8, " nbnd = ", i8)') &
          trim(eigfile), nk_ext, nbnd_ext
    end if
    ! Build a wrapped-crystal-coordinate hash once per rank; the matching
    ! below is called for every irreducible q block and k point.
    prof_t0 = wall_time()
    call build_ext_eig_hash(xk_ext, nk_ext, ext_head, ext_next, ext_nbucket)
    prof_t1 = wall_time()
    prof_hash_total = prof_t1 - prof_t0
  endif
  prof_match_total = 0.0_dp

  if (nspin .eq. 1) then
    wspin = 1.0d0 / degspin
  else
    wspin = 1.0d0
  endif

  ee = (/ev, ec/)
  de = (/dev, dec/)
  invde = (/ 1.d0/dev, 1.d0/dec/)
  ne = (/nev, nec/)
  nemin = minval(ne)
  nemax = maxval(ne)
  bpair = reshape((/bvmin, bvmax, bcmin, bcmax/), shape(bpair))
  do ii = 1, nwin
    if (bpair(1, ii) .lt. 1 .or. bpair(1, ii) .gt. nbnd) bpair(1, ii) = 1
    if (bpair(2, ii) .lt. 1 .or. bpair(2, ii) .gt. nbnd) bpair(2, ii) = nbnd
    nsubbnd(ii) = bpair(2, ii) - bpair(1, ii) + 1
  enddo
  do ii = 1, nwin
    ! Number of grid steps needed to span the largest phonon energy.  Use
    ! |de| so the (negative-step) valence window gets the same margin as
    ! the conduction window; the sign is not used downstream.
    nde(ii)= int(dEmax * rytoev / abs(de(ii))) + 1
  end do
  ndemax = maxval(abs(nde))
  if (mpi_rank == 0) write(6, '("    ndemax = ",i8)') ndemax
  allocate( gavg(nmodes, 2*ndemax-1, nemax, nwin))
  allocate(   v1(nmodes, 2*ndemax-1, nemax, nwin))
  allocate(gavg_lr(nmodes,2*ndemax-1, nemax, nwin))
  if (use_q2d) allocate(gavg_q2d(nmodes,2*ndemax-1, nemax, nwin))
  allocate(    F(2*ndemax-1, nwin))
  allocate( egrid(nemax+ndemax, nwin,1))
  allocate(degrid(2*ndemax-1, nwin,1))
  do ii = 1, nwin
    do jj = 1, nemax+ndemax
      egrid(jj, ii, 1) = ee(ii) + de(ii) * (jj - 1)
    enddo
    do jj = 1, 2*ndemax-1
      degrid(jj, ii, 1) = de(ii) * (jj  - ndemax)
    enddo
  enddo
  egrid(:,:,:) = egrid(:,:,:) / rytoev
  degrid(:,:,:) = degrid(:,:,:) / rytoev

  if (use_q2d_full) then
    if (mpi_rank == 0) then
      if (use_q2d_direct) then
        call q2d_build_ms_table_direct(trim(q2d_direct_file), &
            trim(q2d_ms_file), q2d_ierr)
        if (q2d_ierr /= 0) then
          write(0, '("Fortran q2d wavefunction M/S build failed, ierr=",i0)') q2d_ierr
          stop 1
        end if
      end if
      q2d_nrows = nwin * (nemax + ndemax)
      open(newunit=q2d_unit, file=trim(prefix)//'.epic.q2d', &
          status='replace', form='formatted', iostat=q2d_ierr)
      if (q2d_ierr /= 0) then
        write(0, '("cannot write q2d energy table: ",a)') trim(prefix)//'.epic.q2d'
        stop 1
      end if
      write(q2d_unit, '(a)') '# EPIC STAR q2d keldysh energy v1'
      write(q2d_unit, '(2i10)') q2d_nrows, nmodes
      do q2d_ii = 1, nwin
        allocate(q2d_egrid_w(nemax + ndemax))
        do q2d_jj = 1, nemax + ndemax
          q2d_egrid_w(q2d_jj) = egrid(q2d_jj, q2d_ii, 1) * rytoev
        end do
        call q2d_compute_energy_rates(trim(q2d_ms_file), nemax + ndemax, &
            q2d_egrid_w, q2d_nmodes_e, q2d_rate_w, q2d_ierr)
        if (q2d_ierr /= 0) then
          write(0, '("q2d ms table read/Keldysh failed, ierr=",i0)') q2d_ierr
          stop 1
        end if
        if (q2d_nmodes_e /= nmodes) then
          write(0, '("q2d ms table mode count mismatch: ",2i0)') q2d_nmodes_e, nmodes
          stop 1
        end if
        do q2d_jj = 1, nemax + ndemax
          write(q2d_unit, '(*(es18.8,1x))') q2d_egrid_w(q2d_jj), &
              (q2d_rate_w(q2d_nu, q2d_jj), q2d_nu = 1, nmodes)
        end do
        deallocate(q2d_egrid_w, q2d_rate_w)
      end do
      close(q2d_unit)
      if (use_q2d_direct) then
        open(newunit=q2d_unit, file=trim(q2d_ms_file), status='old', &
            form='formatted', iostat=q2d_ierr)
        if (q2d_ierr == 0) close(q2d_unit, status='delete')
      end if
      write(6, '("Q2D Keldysh q-grid energy table written: ",a)') &
          trim(prefix)//'.epic.q2d'
    end if
  end if

  allocate(x_q(3, nqs))
  allocate(q_load(mpi_size))
  q_load = 0
  allocate(wq(nqs))
  if (.not. allocated(w2)) allocate(w2(nmodes))
  if (.not. allocated(invw2)) allocate(invw2(nmodes))
  if (.not. allocated(invw)) allocate(invw(nmodes))
  allocate(omega(nmodes))
  allocate(dyn(nmodes, nmodes))
  allocate(irt(48, nat))
  allocate(rtau(3, 48, nat))
  allocate(u(nmodes, nmodes))
  allocate(el_ph_sum(nmodes, nmodes))
  read(uni, pos = rec_pos(3) + 4_8) nq1, nq2, nq3, nk1, nk2, nk3, k1, k2, k3
  read(uni, pos = rec_pos(4) + 4_8) time_reversal, ltmp, ltmp, ltmp, ltmp, ltmp, ltmp
  read(uni, pos = rec_pos(5) + 4_8) alat, volume, tpiba, tmp, tmp, tmp
  read(uni, pos = rec_pos(9) + 4_8) ((at(ii, jj), ii = 1, 3), jj = 1, 3)
  read(uni, pos = rec_pos(10) + 4_8) ((bg(ii, jj), ii = 1, 3), jj = 1, 3)
  read(uni, pos = rec_pos(14) + 4_8) ((x_q(ii, jj), ii = 1, 3), jj = 1, nqs)
  read(uni, pos = rec_pos(15) + 4_8) (wq(ii), ii = 1, nqs)
  read(uni, pos = rec_pos(16) + 4_8) (lgamma_iq(ii), ii = 1, nqs)
  call cryst_to_cart(nqs, x_q, bg, 1)

  gtmp1 = rytoev/ gtmp1 ! here gtmp1 means the Gaussian parameter for electron
  sigma2 = - 0.5d0 * (gtmp1**2)
  gtmp2 = rytoev / gtmp2 ! here gtmp1 means the Gaussian parameter for phonon
  sigmap2 = - 0.5d0 * (gtmp2**2)
  sigmap_sqrttpi_m1 = 1.d0 * gtmp2 / sqrt(tpi)
  gavg = 0.0d0
  gavg_lr = 0.0d0
  if (use_q2d) gavg_q2d = 0.0d0
  F = 0.0d0
  ! evaluate g^2 distribution
  v1 = 0.d0
  prof_qread = 0.0_dp
  prof_win = 0.0_dp
  prof_write = 0.0_dp
  prof_pack = 0.0_dp
  prof_ep = 0.0_dp
  prof_call = 0.0_dp
  gauss_ee_gpu_persistent = .false.
  max_nsub = maxval(nsubbnd)
  max_nkstot = 0
#ifdef __CUDA
  ! Reuse one max-shape Gaussian table in device memory across all q/window
  ! calls.  The active slice is rewritten on every call; only the allocation
  ! and OpenACC create/delete are hoisted out of the q loop.
  if (ijob == 5 .and. gpu_contract .and. .not. use_tetra) then
    do iq = 1, nqs
      qrec_base = 17 + 32*(iq - 1)
      read(uni, pos = rec_pos(qrec_base) + 4_8) nsymq, irotmq, ii, ii, nkstot, nksqtot
      max_nkstot = max(max_nkstot, nkstot)
    end do
    if (max_nkstot > 0) then
      allocate(gauss_ee(max_nsub, max_nkstot, nemax+ndemax))
      !$acc enter data create(gauss_ee)
      gauss_ee_gpu_persistent = .true.
    end if
  end if
#endif
  do iq = 1, nqs
    xq(:) = x_q(:, iq)
    invq2 = tpiba*tpiba*(xq(1)*xq(1)+xq(2)*xq(2)+xq(3)*xq(3))
    if (invq2 > eps8) invq2 = bohr_radius_angs*bohr_radius_angs / invq2
    if (use_q2d) then
      q2d_weight = 0.0_dp
      if (sqrt(dot_product(xq,xq)) <= 1.0d-8) then
        do nu = 1, nmodes
          q2d_weight(nu) = q2d_c2_in(nu) + q2d_s2(nu) * q2d_c2_out(nu)
        end do
      end if
    end if
    if (use_qdir) then
      lr_q_weight = 1.0_dp
      normq = sqrt(dot_product(xq, xq))
      if (normq > 1.0d-8) then
        qhat_q = xq / normq
        best_qdot = -1.0_dp
        idir_q = 1
        do iqdir = 1, nqdir
          if (qdir_w(iqdir) <= 0.0_dp) cycle
          qdot = abs(dot_product(qhat_q, qdir_qhat(:, iqdir)))
          if (qdot > best_qdot) then
            best_qdot = qdot
            idir_q = iqdir
          end if
        end do
        lr_q_weight(:) = qdir_c2(:, idir_q)
      end if
    end if
    qrec_base = 17 + 32*(iq - 1)
    read(uni, pos = rec_pos(qrec_base) + 4_8) nsymq, irotmq, ii, ii, nkstot, nksqtot
    ! Distribute the q blocks over MPI ranks using deterministic online
    ! greedy scheduling.  All ranks read only the 24-byte q header and use
    ! the stream record index to seek directly to owned payloads; non-owners
    ! do not touch any of the remaining 31 records.
    q_cost = int(nksqtot, 8)
    q_owner = int(minloc(q_load, dim=1)) - 1
    q_load(q_owner + 1) = q_load(q_owner + 1) + q_cost
    if (q_owner /= mpi_rank) cycle
    prof_tmp0 = wall_time()
    if (mpi_rank == 0) then
      write(s1, '(i8)') iq
      write(s2, '(i8)') nkstot
      write(s3, '(i8)') nksqtot
      write(6, '("    iq = ", a, " nkstot = ", a, " nksqtot = ", a)') &
          trim(adjustl(s1)), trim(adjustl(s2)), trim(adjustl(s3))
    end if
    allocate(xk(3,nkstot))
    allocate(wk(nkstot))
    allocate(et(nbnd, nkstot))
    if (ijob .eq. 4) allocate(gauss_ee(nbnd, nkstot,nemax))
   !if (ijob .eq. 4 .and. overhw) allocate(gauss_ep(nbnd, nkstot,nemax,nmodes,2))
    if (ijob .eq. 5 .or. ijob .eq. 6) allocate(gauss_ep(nmodes, 2*ndemax-1, 1, 1, 1))
    allocate(ikks(nksqtot))
    allocate(ikqs(nksqtot))
    allocate(el_ph_mat(nbnd, nbnd, nksqtot, nmodes))
    read(uni, pos = rec_pos(qrec_base + 1) + 4_8) minus_q
    read(uni, pos = rec_pos(qrec_base + 4) + 4_8) &
        (((rtau(ii, jj, kk), ii = 1, 3), jj = 1, 48), kk = 1, nat)
    read(uni, pos = rec_pos(qrec_base + 7) + 4_8) &
        ((u(ii, jj), ii = 1, nmodes), jj = 1, nmodes)
    read(uni, pos = rec_pos(qrec_base + 12) + 4_8) &
        (((s(ii, jj, kk), ii = 1, 3), jj = 1, 3), kk = 1, 48)
    read(uni, pos = rec_pos(qrec_base + 13) + 4_8) (invs(ii), ii = 1, 48)
    read(uni, pos = rec_pos(qrec_base + 18) + 4_8) (t_rev(ii), ii = 1, 48)
    ! symdynph_gq_new reads time-reversal flags from symm_base, not from
    ! its argument list; propagate the values stored by ph.x so magnetic
    ! (t_rev=1) operations are symmetrized correctly.
    t_rev_sym(1:48) = t_rev(1:48)
    read(uni, pos = rec_pos(qrec_base + 19) + 4_8) &
        ((irt(ii, jj), ii = 1, 48), jj = 1, nat)
    read(uni, pos = rec_pos(qrec_base + 20) + 4_8) &
        ((xk(ii, jj), ii = 1, 3), jj = 1, nkstot)
    read(uni, pos = rec_pos(qrec_base + 21) + 4_8) (wk(ii), ii = 1, nkstot)
    read(uni, pos = rec_pos(qrec_base + 22) + 4_8) &
        ((et(ii, jj), ii = 1, nbnd), jj = 1, nkstot)
    if (use_ext_eig) then
      ! Replace EPA eigenvalues with the dense-NSCF values.  The converter
      ! writes all symmetry-star equivalents (and all bands) so that the
      ! exact k and k+q points below are present even when symmetry was used
      ! in the NSCF run.  Comparison is modulo reciprocal lattice vectors.
      prof_t0 = wall_time()
      do ik = 1, nkstot
        call find_ext_eig(xk(:, ik), xk_ext, nk_ext, ext_head, &
            ext_next, ext_nbucket, ik_ext)
        if (ik_ext == 0) then
          write(0, '("external eigenvalue file does not contain k point ", 3f12.6)') &
              xk(:, ik)
          stop 1
        endif
        et(1:nbnd, ik) = et_ext(1:nbnd, ik_ext) / rytoev
      enddo
      prof_t1 = wall_time()
      prof_match_total = prof_match_total + prof_t1 - prof_t0
    endif
    read(uni, pos = rec_pos(qrec_base + 26) + 4_8) (ikks(ii), ii = 1, nksqtot)
    read(uni, pos = rec_pos(qrec_base + 27) + 4_8) (ikqs(ii), ii = 1, nksqtot)
    read(uni, pos = rec_pos(qrec_base + 29) + 4_8) (w2(ii), ii = 1, nmodes)
    read(uni, pos = rec_pos(qrec_base + 30) + 4_8) &
        ((dyn(ii, jj), ii = 1, nmodes), jj = 1, nmodes)
    read(uni, pos = rec_pos(qrec_base + 31) + 4_8) &
        ((((el_ph_mat(ii, jj, kk, ll), ii = 1, nbnd), &
        jj = 1, nbnd), kk = 1, nksqtot), ll = 1, nmodes)
    CALL cryst_to_cart (nkstot,xk,bg, 1)
    if (ijob .eq. 5 .and. use_tetra) then
      ! QE's linear tetrahedron setup uses the full k list with kstep=1 for
      ! gamma and kstep=2 for non-gamma q (the k/q pairs are interleaved in
      ! epa.k).  The q-specific little group (first nsymq operations) maps
      ! every full-grid vertex to an irreducible representative.
      if (lgamma_iq(iq)) then
        kunit = 1
        if (nkstot /= nksqtot) then
          write(0, '("tetrahedron mode: gamma q block has nkstot /= nksqtot")')
          stop 1
        end if
      else
        kunit = 2
        if (nkstot /= 2 * nksqtot) then
          write(0, '("tetrahedron mode: non-gamma q block has nkstot /= 2*nksqtot")')
          stop 1
        end if
      end if
      if (trim(integ_method) == 'tetrahedron-optimized') then
        tetra_type = 2
      else
        tetra_type = 1
      end if
      if (allocated(tetra)) deallocate(tetra)
      if (allocated(wlsm)) deallocate(wlsm)
      call opt_tetra_init(nsymq, s, time_reversal .and. minus_q, t_rev, &
           at, bg, nkstot, k1, k2, k3, nk1, nk2, nk3, nkstot, xk, kunit)
      if (mpi_rank == 0) then
        if (nntetra == 4) then
          write(6, '("    tetrahedron mode: ntetra = ", i8, " (linear)")') ntetra
        else
          write(6, '("    tetrahedron mode: ntetra = ", i8, " (optimized, nntetra = ", i0, ")")') ntetra, nntetra
        end if
      end if
      allocate(pair_of_full(nkstot))
      pair_of_full = 0
      do ik = 1, nksqtot
        if (ikks(ik) < 1 .or. ikks(ik) > nkstot) then
          write(0, '("invalid ikks entry in tetrahedron mode")')
          stop 1
        end if
        pair_of_full(ikks(ik)) = ik
      end do
      do nt = 1, ntetra
        do v = 1, nntetra
          if (tetra(v, nt) < 1 .or. tetra(v, nt) > nkstot) then
            write(0, '("invalid tetrahedron vertex index")')
            stop 1
          end if
          if (pair_of_full(tetra(v, nt)) <= 0) then
            write(0, '("tetrahedron vertex is not an initial k representative")')
            stop 1
          end if
        end do
      end do
    end if
    do ll = 1, nmodes
      if (w2(ll) > epsw2) then
        omega(ll) = sqrt(w2(ll))
        invw2(ll) = 1.d0/w2(ll)
        invw (ll) = 1.d0/omega(ll)/rytoev/rytoev
      else
        omega(ll) = 0.d0
        invw2(ll) = 0.d0
        invw (ll) = 0.d0
      end if
    end do
   !call star_q (xq, at, bg, nsym, s, invs, nq, sxq, isq, imq, .TRUE. )
    prof_qread = prof_qread + (wall_time() - prof_tmp0)
    if (ijob .eq. 5) then
      prof_tmp0 = wall_time()
      weight0 = wq(iq) * wspin
      do ii = 1, nwin
        if (.not. use_tetra) then
          ! prepare look-up table for gaussian
          if (.not. gauss_ee_gpu_persistent) then
            allocate(gauss_ee(nsubbnd(ii), nkstot,nemax+ndemax))
          end if
          ! On CUDA builds the optional GPU-contraction mode keeps the
          ! Gaussian table on device; every host-contraction mode builds it
          ! directly with OpenMP, avoiding a device round trip.
          half_g = 10.0_dp / gtmp1
#ifdef __CUDA
          if (gpu_contract) then
            ! Keep the Gaussian table on the device between construction and
            ! the sparse contraction.  The previous copyout/copyin round trip
            ! transferred one full (nband,nk,nemax) table per q/window.
            if (.not. gauss_ee_gpu_persistent) then
              !$acc enter data create(gauss_ee)
            end if
            !$acc data copyin(et,egrid,bpair,de,nsubbnd) present(gauss_ee)
            !$acc parallel loop collapse(2) present(et,egrid,gauss_ee) private(ibnd)
            do jj = 1, nemax+ndemax
              do ik = 1, nkstot ! including both k and k+q
                !$acc loop seq
                do isub = 1, nsubbnd(ii)
                  gauss_ee(isub,ik,jj) = 0.d0
                  ibnd = isub + bpair(1,ii) - 1
                  if (abs((et(ibnd, ik) - egrid(jj, ii, 1))*gtmp1) < 10.d0 &
                      & .and. (et(ibnd, ik) - egrid(1,ii,1))*de(ii) >= 0.d0) then
                    gauss_ee(isub,ik,jj) = exp(sigma2 * (et(ibnd, ik) - egrid(jj, ii, 1))**2)
                  end if
                end do
              end do
            end do
            !$acc end data
          else
#endif
            ! Host path: initialize the full table once, then fill only the
            ! narrow Gaussian support around each eigenvalue.  The GPU path
            ! initializes every element in its device kernel and skips this
            ! host write entirely.
            gauss_ee = 0.d0
            !$omp parallel do collapse(2) &
            !$omp   private(ibnd, eb_g, jlo_g, jhi_g, jj)
            do ik = 1, nkstot ! including both k and k+q
              do isub = 1, nsubbnd(ii)
                ibnd = isub + bpair(1,ii) - 1
                eb_g = et(ibnd, ik)
                if ((eb_g - egrid(1,ii,1))*de(ii) < 0.d0) cycle
                call energy_grid_range(egrid(1,ii,1), de(ii)/rytoev, nemax+ndemax, &
                    eb_g - half_g, eb_g + half_g, jlo_g, jhi_g)
                do jj = jlo_g, jhi_g
                  if (abs((eb_g - egrid(jj, ii, 1))*gtmp1) < 10.0_dp) then
                    gauss_ee(isub,ik,jj) = exp(sigma2 * (eb_g - egrid(jj, ii, 1))**2)
                  end if
                end do
              end do
            end do
            !$omp end parallel do
#ifdef __CUDA
          end if
#endif
        end if
        prof_sub0 = wall_time()
        gauss_ep = 0.d0
        do kk = 1, 2*ndemax-1
          do ll = 1, nmodes
            if (abs((degrid(kk, ii, 1)- omega(ll))*gtmp2) < 10.d0 .or. abs((degrid(kk, ii, 1)+ omega(ll))*gtmp2) < 10.d0) then
              gauss_ep(ll,kk,1,1,1) = sigmap_sqrttpi_m1*(exp(sigmap2 * (degrid(kk, ii, 1)- omega(ll))**2) &
                                                        +exp(sigmap2 * (degrid(kk, ii, 1)+ omega(ll))**2))
            end if
            F(kk,ii) = F(kk,ii) + gauss_ep(ll,kk,1,1,1)*wq(iq)
          end do
        end do
        prof_ep = prof_ep + (wall_time() - prof_sub0)
        ! Pack only the active band window into a contiguous host slice
        ! before any OpenACC copy.  The full el_ph_mat still has all bands
        ! required by other windows, but only nsub^2*nk*nmodes elements are
        ! transferred to the device for this window.
        prof_sub0 = wall_time()
        allocate(el_ph_win(nsubbnd(ii), nsubbnd(ii), nksqtot, nmodes))
        !$omp parallel do collapse(2) private(isub, jsub, ibnd, jbnd)
        do ll = 1, nmodes
          do ik = 1, nksqtot
            do isub = 1, nsubbnd(ii)
              ibnd = isub + bpair(1,ii) - 1
              do jsub = 1, nsubbnd(ii)
                jbnd = jsub + bpair(1,ii) - 1
                el_ph_win(jsub, isub, ik, ll) = el_ph_mat(jbnd, ibnd, ik, ll)
              enddo
            enddo
          enddo
        enddo
        !$omp end parallel do
        prof_pack = prof_pack + (wall_time() - prof_sub0)
        prof_sub0 = wall_time()
        ! Gaussian mode uses a memory-bounded, BLAS-based helper; the
        ! tetrahedron path keeps the full k table because tetrahedra
        ! address arbitrary vertices.  Both paths are OpenMP-safe.
        if (use_tetra) then
          allocate(el_ph_abs(nmodes, nmodes, nsubbnd(ii), nsubbnd(ii), nksqtot))
          !$acc data copyin(el_ph_win) copyout(el_ph_abs)
          !$acc parallel loop collapse(3) present(el_ph_win,el_ph_abs) private(ibnd,jbnd)
          do jpert = 1, nmodes
            do ipert = 1, nmodes
              do ik = 1, nksqtot
                !$acc loop seq
                do isub = 1, nsubbnd(ii)
                  !$acc loop seq
                  do jsub = 1, nsubbnd(ii)
                    el_ph_abs(ipert, jpert, jsub, isub, ik) =  &
                          conjg(el_ph_win(jsub, isub, ik, ipert)) &
                        * el_ph_win(jsub, isub, ik, jpert)
                  enddo
                enddo
              enddo
            enddo
          enddo
          !$acc end data
          call tetra_scatter_window(ii, iq, el_ph_abs)
          deallocate(el_ph_abs)
        else
#ifdef __CUDA
          if (gpu_contract) then
            ! gauss_ee was created above and must be present on the device
            ! for the sparse contraction; the data region is exited below.
            !$acc data present(gauss_ee)
            call gaussian_scatter_window(ii, iq)
            !$acc end data
          else
#endif
            call gaussian_scatter_window(ii, iq)
#ifdef __CUDA
          end if
#endif
        end if
        prof_call = prof_call + (wall_time() - prof_sub0)
        deallocate(el_ph_win)
        if (allocated(gauss_ee)) then
#ifdef __CUDA
          if (gpu_contract .and. .not. gauss_ee_gpu_persistent) then
            !$acc exit data delete(gauss_ee)
          end if
#endif
          if (.not. gauss_ee_gpu_persistent) deallocate(gauss_ee)
        end if
      enddo ! nwin
      prof_win = prof_win + (wall_time() - prof_tmp0)
    endif

    deallocate(xk)
    deallocate(wk)
    deallocate(et)
    if (ijob .eq. 5 .and. allocated(gauss_ee) .and. .not. gauss_ee_gpu_persistent) &
        deallocate(gauss_ee)
    if (ijob .eq. 5 .and. allocated(gauss_ep)) deallocate(gauss_ep)
    deallocate(ikks)
    deallocate(ikqs)
    deallocate(el_ph_mat)
    if (allocated(pair_of_full)) deallocate(pair_of_full)
  enddo
#ifdef __CUDA
  if (gauss_ee_gpu_persistent .and. allocated(gauss_ee)) then
    !$acc exit data delete(gauss_ee)
    deallocate(gauss_ee)
  end if
  gauss_ee_gpu_persistent = .false.
  if (ws_gpu_created) then
    !$acc exit data delete(ws_sum_dev,ws_vtmp1_dev,ws_lr_dev,ws_pair_jj,ws_pair_kk)
    ws_gpu_created = .false.
  end if
#endif
  if (allocated(ws_sum_dev)) then
    deallocate(ws_sum_dev, ws_vtmp1_dev, ws_lr_dev, ws_pair_jj, ws_pair_kk)
  end if
  close(uni, status = 'keep')

#ifdef __MPI
  if (mpi_size > 1) then
    ! Each MPI rank accumulated the q blocks assigned to it; sum the four
    ! output arrays on every rank (only rank 0 writes the files below).
    nreduce = size(gavg)
    call MPI_ALLREDUCE(MPI_IN_PLACE, gavg, nreduce, MPI_DOUBLE_PRECISION, &
        MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    nreduce = size(gavg_lr)
    call MPI_ALLREDUCE(MPI_IN_PLACE, gavg_lr, nreduce, MPI_DOUBLE_PRECISION, &
        MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    if (use_q2d) then
      nreduce = size(gavg_q2d)
      call MPI_ALLREDUCE(MPI_IN_PLACE, gavg_q2d, nreduce, MPI_DOUBLE_PRECISION, &
          MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    end if
    nreduce = size(v1)
    call MPI_ALLREDUCE(MPI_IN_PLACE, v1, nreduce, MPI_DOUBLE_PRECISION, &
        MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    nreduce = size(F)
    call MPI_ALLREDUCE(MPI_IN_PLACE, F, nreduce, MPI_DOUBLE_PRECISION, &
        MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    if (mpi_ierr /= MPI_SUCCESS) then
      write(0, '("MPI_ALLREDUCE failed with code ",i0)') mpi_ierr
      stop 1
    end if
  end if
#endif

  if (ijob .eq. 5) then
    do ii = 1, nwin
      do jj = 1, nemax
        do kk = 1, 2*ndemax-1
          do nu = 1, nmodes
            if (v1(nu, kk, jj, ii) .gt. 0.d0) then
                gavg(nu, kk, jj, ii) = gavg(nu, kk, jj, ii) / v1(nu, kk, jj, ii)
                gavg_lr(nu, kk, jj, ii) = gavg_lr(nu, kk, jj, ii) / v1(nu, kk, jj, ii)
            endif
          enddo
        enddo
      enddo
    enddo
    ! In qdir mode gavg_lr already carries the direction-dependent long-range
    ! vertex c2(qhat); remove it from g2 so tau.epic only adds the analytic
    ! direction-resolved Frohlich rate.
    if (use_qdir) then
      do ii = 1, nwin
        do jj = 1, nemax
          do kk = 1, 2*ndemax-1
            do nu = 1, nmodes
              gavg(nu, kk, jj, ii) = gavg(nu, kk, jj, ii) - gavg_lr(nu, kk, jj, ii)
            enddo
          enddo
        enddo
      enddo
    endif
    if (use_q2d) then
      do ii = 1, nwin
        do jj = 1, nemax
          do kk = 1, 2*ndemax-1
            do nu = 1, nmodes
              if (v1(nu, kk, jj, ii) > 0.d0) then
                gavg(nu, kk, jj, ii) = gavg(nu, kk, jj, ii) + &
                    gavg_q2d(nu, kk, jj, ii) / v1(nu, kk, jj, ii)
              end if
            enddo
          enddo
        enddo
      enddo
    endif
  endif

  prof_tmp0 = wall_time()
  if (mpi_rank == 0) then
  open(uno, file = trim(prefix)//'.epic.g2', form = 'formatted', status = 'replace')
  write(6, '("Writing file ", a)') trim(prefix)
  if (ijob .eq. 5) then
    write(uno, '(2i8)') nwin, nmodes
    do ii = 1, nwin
      write(uno, '(2e28.18e3, 2i8)') ee(ii), de(ii), ne(ii), nde(ii)
    enddo
    write(fmt, '("(", i0, "e30.18e3)")') nmodes
    write(uno, fmt) (wavg(nu), nu = 1, nmodes)
    write(fmt, '("(3i8, ", i0, "e18.8e3)")') nmodes
    do ii = 1, nwin
      do jj = 1, ne(ii)
        do kk = 1, 2*ndemax -1
          write(uno, fmt) ii, jj, kk, (gavg(nu, kk, jj, ii), &
              nu = 1, nmodes)
        enddo
      enddo
    enddo
    open(uno2, file = trim(prefix)//'.epic.F', form = 'formatted', status = 'replace')
    write(uno2, '(2i8)') nwin, nmodes
    do ii = 1, nwin
      do kk = 1, 2*ndemax -1
        write(uno2, '(2i8, e18.8e3)') ii, kk, F(kk,ii)
      enddo
    enddo
    close(uno2, status = 'keep')
    open(uno2, file = trim(prefix)//'.epic.invq2', form = 'formatted', status = 'replace')
    write(uno2, '(2i8)') nwin, nmodes
    do ii = 1, nwin
      write(uno2, '(2e28.18e3, 2i8)') ee(ii), de(ii), ne(ii), nde(ii)
    enddo
    write(fmt, '("(", i0, "e30.18e3)")') nmodes
    write(uno2, fmt) (wavg(nu), nu = 1, nmodes)
    write(fmt, '("(3i8, ", i0, "e18.8e3)")') nmodes
    do ii = 1, nwin
      do jj = 1, ne(ii)
        do kk = 1, 2*ndemax -1
          if (use_qdir) then
            write(uno2, fmt) ii, jj, kk, (0.0_dp, nu = 1, nmodes)
          else
            write(uno2, fmt) ii, jj, kk, (gavg_lr(nu, kk, jj, ii), &
                nu = 1, nmodes)
          end if
        enddo
      enddo
    enddo
    close(uno2, status = 'keep')
    if (use_qdir) then
      open(uno2, file = trim(prefix)//'.epic.qdir', form = 'formatted', status = 'replace')
      write(uno2, '(a)') 'qdir_subtracted 1'
      write(uno2, '(a)') trim(qdirfile)
      write(uno2, '(i8)') nqdir
      close(uno2, status = 'keep')
    end if
  endif
  close(uno, status = 'keep')
  endif ! mpi_rank == 0
  prof_write = wall_time() - prof_tmp0

  if (mpi_rank == 0 .and. epic_verbose) then
    write(6, '("    profile: external hash = ",f10.4," s, external match = ",f10.4)') &
        prof_hash_total, prof_match_total
    write(6, '("    profile: gaussian build = ",f10.4," s, contraction = ",f10.4," s, symmetry block = ",f10.4," s")') &
        prof_build_time, prof_contract_time, prof_sym_time
    write(6, '("    profile: qread = ",f10.4," s, window total = ",f10.4," s, write = ",f10.4," s")') &
        prof_qread, prof_win, prof_write
    write(6, '("    profile: ep = ",f10.4," s, pack = ",f10.4," s, call = ",f10.4," s")') &
        prof_ep, prof_pack, prof_call
  end if

  if (allocated(q_load)) deallocate(q_load)
  deallocate(x_q)
  deallocate(wq)
  deallocate(w2)
  if (allocated(wavg)) deallocate(wavg)
  deallocate(dyn)
  deallocate(irt)
  deallocate(rtau)
  deallocate(u)
  deallocate(el_ph_sum)
  if (allocated(gavg_q2d)) deallocate(gavg_q2d)
  if (allocated(q2d_c2_in)) deallocate(q2d_c2_in, q2d_c2_out, q2d_s2, q2d_weight)
  if (allocated(lgamma_iq)) deallocate(lgamma_iq)
  if (allocated(tetra)) deallocate(tetra)
  if (allocated(wlsm)) deallocate(wlsm)
#ifdef __MPI
  call MPI_FINALIZE(mpi_ierr)
#endif

contains

  ! gaussian_scatter_window: accumulate the Gaussian-broadened generalized
  ! Eliashberg functions for one q point and one valence/conduction window.
  ! The el_ph_abs table is stored in k chunks selected from EPIC_MAX_MEM_MB
  ! (default 1024 MB, workspace estimate including the OpenMP weight vectors).
  ! For each (E,E') pair the k/subband contraction is one zgemv unless
  ! EPIC_USE_BLAS=0, in which case the direct sparse update is retained.
  subroutine gaussian_scatter_window(ii_win, iq_win)
    integer, intent(in) :: ii_win, iq_win

    integer :: ne_win, nsub, nom, mmat, ncols_per_k, ncols_k
    integer :: gauss_nsub_stride, gauss_nk_stride
    integer :: nkchunk, nk0, nk1, nkc, nk_first, nk_last
    integer :: nb_jj, nb_cur, jj0, jj_local, jj_glob, jj_end
    integer :: kk, kk_lo, kk_hi, ikc, ik, ikk, ikq, isub, jsub
    integer :: ipert, jpert, ll, mu, vu, ibnd, jbnd
    integer :: budget_bytes, usable_bytes, bytes_per_k, bytes_per_jj
    integer :: nthreads_est
    integer :: nmax_pairs, npairs_active
    integer :: pair_idx, row_g, col_g
    real(dp) :: weight0_l, weight, weight1, weight2, wmnkq
    real(dp) :: vtmp1_l, el_ph_lr_l, factor_l, gbuf_l
    real(dp) :: budget_r, usable_r, bpk_r, bpj_r
    complex(dp) :: c_one, c_zero
    logical :: use_gpu_here
    complex(dp), allocatable :: el_ph_abs_chunk(:,:,:,:,:)
    complex(dp), allocatable :: sum_blk(:,:,:,:)
    complex(dp), allocatable :: wcol(:)
    complex(dp), allocatable :: el_ph_sum_t(:,:)
    real(dp), allocatable :: vtmp1_blk(:,:), lr_blk(:,:)
    real(dp) :: t_sym0, t_sym1, t_build0, t_build1, t_contract0, t_contract1

    ne_win = ne(ii_win)
    nsub = nsubbnd(ii_win)
    nom = 2 * ndemax - 1
    mmat = nmodes * nmodes
    ncols_per_k = nsub * nsub
    nthreads_est = max(1, epic_threads)
    c_one = cmplx(1.0_dp, 0.0_dp, dp)
    c_zero = cmplx(0.0_dp, 0.0_dp, dp)

    budget_r = dble(max(1, epic_max_mem_mb)) * 1024.0_dp * 1024.0_dp
    ! Reserve 20% for host bookkeeping and other arrays (gauss_ee etc. are
    ! reported but not dynamically chunked here).
    usable_r = 0.8_dp * budget_r
    bpk_r = dble(mmat + merge(nthreads_est, 0, epic_use_blas)) &
          * dble(ncols_per_k) * 16.0_dp
    bpj_r = (dble(mmat) * dble(nom) * 16.0_dp) + dble(nom) * 16.0_dp
    if (bpk_r <= 0.0_dp) bpk_r = 1.0_dp
    if (bpj_r <= 0.0_dp) bpj_r = 1.0_dp

    if (usable_r <= bpj_r + bpk_r) then
      nkchunk = 1
    else
      nkchunk = max(1, int((usable_r - bpj_r) / bpk_r))
      nkchunk = min(nkchunk, nksqtot)
    end if
    if (usable_r > dble(nkchunk) * bpk_r) then
      nb_jj = max(1, int((usable_r - dble(nkchunk) * bpk_r) / bpj_r))
    else
      nb_jj = 1
    end if
    nb_jj = min(max(1, nb_jj), max(1, ne_win))
    budget_bytes = int(min(budget_r, dble(huge(1))), kind=4)
    usable_bytes = int(min(usable_r, dble(huge(1))), kind=4)
    bytes_per_k = int(min(dble(nkchunk) * bpk_r, dble(huge(1))), kind=4)
    bytes_per_jj = int(min(dble(nb_jj) * bpj_r, dble(huge(1))), kind=4)
#ifdef __CUDA
    use_gpu_here = gpu_contract
#else
    use_gpu_here = .false.
#endif
    ! The optional persistent Gaussian table has max-shape strides; pass the
    ! true host allocation strides to the CUDA kernel instead of assuming
    ! the active (nsub, nkstot) dimensions.
    gauss_nsub_stride = nsub
    gauss_nk_stride = nkstot
    if (allocated(gauss_ee)) then
      gauss_nsub_stride = size(gauss_ee, 1)
      gauss_nk_stride = size(gauss_ee, 2)
    end if
    nmax_pairs = max(1, nb_jj * nom)
    if (mpi_rank == 0 .and. epic_verbose) then
      write(6, '("    gaussian workspace: budget=",i0," MB, kchunk=",i0,' // &
               '"/",i0,", jjblock=",i0,"/",i0,", blas=",l1,", gpu_sparse=",l1)') &
          epic_max_mem_mb, nkchunk, nksqtot, nb_jj, ne_win, epic_use_blas, &
          use_gpu_here
    end if

    allocate(el_ph_abs_chunk(nmodes, nmodes, nsub, nsub, nkchunk))
    allocate(sum_blk(nmodes, nmodes, nb_jj, nom))
    allocate(vtmp1_blk(nb_jj, nom))
    allocate(lr_blk(nb_jj, nom))
    ! Persistent host/device workspace for GPU contraction.  Allocate at the
    ! maximum pair capacity once, and keep the device allocation alive across
    ! every q/window call; only the active pair list is updated per block.
    if (.not. allocated(ws_sum_dev)) then
      ws_max_pairs = max(1, nemax * (2*ndemax - 1))
      allocate(ws_sum_dev(mmat, ws_max_pairs))
      allocate(ws_vtmp1_dev(ws_max_pairs), ws_lr_dev(ws_max_pairs))
      allocate(ws_pair_jj(ws_max_pairs), ws_pair_kk(ws_max_pairs))
    end if
    if (use_gpu_here .and. .not. ws_gpu_created) then
#ifdef __CUDA
      !$acc enter data create(ws_sum_dev,ws_vtmp1_dev,ws_lr_dev,ws_pair_jj,ws_pair_kk)
#endif
      ws_gpu_created = .true.
    end if

    weight0_l = wq(iq_win) * wspin

    ! Keep the active-band el_ph_win slice resident on the device only for
    ! the GPU-contraction path.  Host-contraction paths build and contract
    ! el_ph_abs on the host with OpenMP and skip all OpenACC transfers.
    !$acc data if(use_gpu_here) present(gauss_ee) &
    !$acc&     present(ws_sum_dev,ws_vtmp1_dev,ws_lr_dev,ws_pair_jj,ws_pair_kk) &
    !$acc&     copyin(el_ph_win,wk,ikks,ikqs) &
    !$acc&     create(el_ph_abs_chunk)

    do jj0 = 1, ne_win, nb_jj
      jj_end = min(jj0 + nb_jj - 1, ne_win)
      nb_cur = jj_end - jj0 + 1
      sum_blk = (0.0_dp, 0.0_dp)
      vtmp1_blk = 0.0_dp
      lr_blk = 0.0_dp
      if (use_gpu_here) then
        ! Zero the device accumulator and enumerate only the active (jj,kk)
        ! pairs for this jj block.
        !$acc parallel loop collapse(2) present(ws_sum_dev)
        do col_g = 1, nmax_pairs
          do row_g = 1, mmat
            ws_sum_dev(row_g, col_g) = c_zero
          end do
        end do
        npairs_active = 0
        do jj_local = 1, nb_cur
          jj_glob = jj0 + jj_local - 1
          kk_lo = max(ndemax + 1 - jj_glob, 1)
          kk_hi = min(2 * ndemax - 1, nemax + ndemax)
          do kk = kk_lo, kk_hi
            npairs_active = npairs_active + 1
            ws_pair_jj(npairs_active) = jj_local
            ws_pair_kk(npairs_active) = kk
          end do
        end do
        ! Zero the per-pair scalar accumulators on the device and publish the
        ! active pair index lists for the GPU weight builder.
        !$acc parallel loop present(ws_vtmp1_dev,ws_lr_dev)
        do pair_idx = 1, nmax_pairs
          ws_vtmp1_dev(pair_idx) = 0.0_dp
          ws_lr_dev(pair_idx) = 0.0_dp
        end do
        !$acc update device(ws_pair_jj,ws_pair_kk)
      end if

      do nk0 = 1, nksqtot, nkchunk
        nk1 = min(nk0 + nkchunk - 1, nksqtot)
        nkc = nk1 - nk0 + 1
        ncols_k = ncols_per_k * nkc

        ! Build el_ph_abs for this contiguous k chunk only from the packed
        ! active-band slice.  GPU contraction keeps it on device; host
        ! contraction builds it directly with OpenMP and avoids a round trip.
        t_build0 = wall_time()
        if (use_gpu_here) then
          !$acc parallel loop collapse(3) present(el_ph_win,el_ph_abs_chunk) &
          !$acc   private(ik)
          do jpert = 1, nmodes
            do ipert = 1, nmodes
              do ikc = 1, nkc
                ik = nk0 + ikc - 1
                !$acc loop seq
                do isub = 1, nsub
                  !$acc loop seq
                  do jsub = 1, nsub
                    el_ph_abs_chunk(ipert, jpert, jsub, isub, ikc) = &
                          conjg(el_ph_win(jsub, isub, ik, ipert)) &
                        * el_ph_win(jsub, isub, ik, jpert)
                  end do
                end do
              end do
            end do
          end do
        else
          !$omp parallel do collapse(3) private(ik, isub, jsub)
          do jpert = 1, nmodes
            do ipert = 1, nmodes
              do ikc = 1, nkc
                ik = nk0 + ikc - 1
                do isub = 1, nsub
                  do jsub = 1, nsub
                    el_ph_abs_chunk(ipert, jpert, jsub, isub, ikc) = &
                          conjg(el_ph_win(jsub, isub, ik, ipert)) &
                        * el_ph_win(jsub, isub, ik, jpert)
                  end do
                end do
              end do
            end do
          end do
          !$omp end parallel do
        end if
        t_build1 = wall_time()
        prof_build_time = prof_build_time + (t_build1 - t_build0)

        ! Accumulate all (jj,kk) pairs for this k chunk.  The host path
        ! keeps the original per-thread zgemv loop; the GPU path builds
        ! batched weight columns and calls cuBLAS zgemm directly into the
        ! device sum_dev accumulator.
        t_contract0 = wall_time()
        if (.not. use_gpu_here) then
        !$omp parallel default(shared) &
        !$omp private(jj_local, jj_glob, kk, kk_lo, kk_hi, ikc, ik, ikk, ikq, &
        !$omp         isub, jsub, ipert, jpert, weight, weight1, weight2, &
        !$omp         wmnkq, vtmp1_l, el_ph_lr_l, wcol)
        if (epic_use_blas) allocate(wcol(ncols_k))
        !$omp do schedule(dynamic,1)
        do jj_local = 1, nb_cur
          jj_glob = jj0 + jj_local - 1
          kk_lo = max(ndemax + 1 - jj_glob, 1)
          kk_hi = min(2 * ndemax - 1, nemax + ndemax)
          do kk = kk_lo, kk_hi
            if (epic_use_blas) wcol = c_zero
            vtmp1_l = 0.0_dp
            el_ph_lr_l = 0.0_dp
            do ikc = 1, nkc
              ik = nk0 + ikc - 1
              ikk = ikks(ik)
              ikq = ikqs(ik)
              weight = weight0_l * wk(ikk)
              do isub = 1, nsub
                if (gauss_ee(isub, ikk, jj_glob) > 0.0_dp) then
                  weight1 = weight * gauss_ee(isub, ikk, jj_glob)
                  weight2 = weight * gauss_ee(isub, ikk, kk + jj_glob - ndemax)
                  if (gauss_ee(isub, ikq, kk + jj_glob - ndemax) > 0.0_dp) then
                    el_ph_lr_l = el_ph_lr_l + weight1 * &
                        gauss_ee(isub, ikq, kk + jj_glob - ndemax) + &
                        weight2 * gauss_ee(isub, ikq, jj_glob)
                  end if
                  do jsub = 1, nsub
                    if (gauss_ee(jsub, ikq, kk + jj_glob - ndemax) > 0.0_dp) then
                      wmnkq = weight1 * &
                          gauss_ee(jsub, ikq, kk + jj_glob - ndemax) + &
                          weight2 * gauss_ee(jsub, ikq, jj_glob)
                      vtmp1_l = vtmp1_l + wmnkq
                      if (epic_use_blas) then
                        ! Column order of the 5-D table is (jsub,isub,ikc).
                        wcol((ikc - 1) * ncols_per_k + &
                             (isub - 1) * nsub + jsub) = &
                            cmplx(wmnkq, 0.0_dp, dp)
                      else
                        do jpert = 1, nmodes
                          do ipert = 1, nmodes
                            sum_blk(ipert, jpert, jj_local, kk) = &
                              sum_blk(ipert, jpert, jj_local, kk) + &
                              el_ph_abs_chunk(ipert, jpert, jsub, isub, ikc) * wmnkq
                          end do
                        end do
                      end if
                    end if
                  end do
                end if
              end do
            end do
            vtmp1_blk(jj_local, kk) = vtmp1_blk(jj_local, kk) + vtmp1_l
            lr_blk(jj_local, kk) = lr_blk(jj_local, kk) + el_ph_lr_l
            if (epic_use_blas .and. vtmp1_l > 0.0_dp) then
              call zgemv('N', mmat, ncols_k, c_one, &
                  el_ph_abs_chunk(1, 1, 1, 1, 1), mmat, wcol, 1, &
                  c_one, sum_blk(1, 1, jj_local, kk), 1)
            end if
          end do
        end do
        !$omp end do
        if (allocated(wcol)) deallocate(wcol)
        !$omp end parallel
        else
#ifdef __CUDA
          ! Sparse FP64 CUDA contraction: one block per active (jj,kk) pair
          ! builds only nonzero Gaussian weights and preserves the host
          ! direct-sparse summation order.
          !$acc host_data use_device(el_ph_abs_chunk, gauss_ee, wk, ikks, ikqs, &
          !$acc&   ws_pair_jj, ws_pair_kk, ws_sum_dev, ws_vtmp1_dev, ws_lr_dev)
          gpu_status = epic_gpu_sparse_contract( &
              el_ph_abs_chunk, gauss_ee, wk, ikks, ikqs, &
              ws_pair_jj, ws_pair_kk, ws_sum_dev, ws_vtmp1_dev, ws_lr_dev, &
              mmat, nmodes, nsub, gauss_nsub_stride, &
              nkstot, gauss_nk_stride, nemax + ndemax, &
              nk0, nkc, jj0, ndemax, npairs_active, weight0_l)
          !$acc end host_data
          if (gpu_status /= 0) then
            write(0,'("sparse GPU contraction failed with CUDA status ",i0)') gpu_status
            stop 1
          end if
#endif
        end if
        t_contract1 = wall_time()
        prof_contract_time = prof_contract_time + (t_contract1 - t_contract0)
      end do ! k chunks
      if (use_gpu_here) then
        ! Bring the completed pair matrices back once per jj block and
        ! scatter them into the host sum_blk layout used by symmetry.
        !$acc update host(ws_sum_dev,ws_vtmp1_dev,ws_lr_dev)
        do pair_idx = 1, npairs_active
          jj_local = ws_pair_jj(pair_idx)
          kk = ws_pair_kk(pair_idx)
          vtmp1_blk(jj_local, kk) = ws_vtmp1_dev(pair_idx)
          lr_blk(jj_local, kk) = ws_lr_dev(pair_idx)
          do jpert = 1, nmodes
            do ipert = 1, nmodes
              sum_blk(ipert, jpert, jj_local, kk) = &
                  ws_sum_dev((jpert - 1) * nmodes + ipert, pair_idx)
            end do
          end do
        end do
      end if

      ! Symmetrize and contract each pair once after all k chunks have been
      ! accumulated, parallelized over the independent (jj,kk) pairs.
      t_sym0 = wall_time()
      !$omp parallel default(shared) &
      !$omp private(jj_local, jj_glob, kk, kk_lo, kk_hi, ll, mu, vu, &
      !$omp         vtmp1_l, el_ph_lr_l, factor_l, gbuf_l, el_ph_sum_t)
      allocate(el_ph_sum_t(nmodes, nmodes))
      !$omp do schedule(dynamic,1)
      do jj_local = 1, nb_cur
        jj_glob = jj0 + jj_local - 1
        kk_lo = max(ndemax + 1 - jj_glob, 1)
        kk_hi = min(2 * ndemax - 1, nemax + ndemax)
        do kk = kk_lo, kk_hi
          vtmp1_l = vtmp1_blk(jj_local, kk)
          el_ph_lr_l = lr_blk(jj_local, kk)
           if (vtmp1_l > 0.0_dp) then
             el_ph_sum_t = sum_blk(:, :, jj_local, kk)
             call symdyn_munu_fast(el_ph_sum_t, u, xq, s, invs, rtau, irt, at, &
                 bg, nsymq, nat, irotmq, minus_q)
          else
            el_ph_sum_t = c_zero
          end if
          do ll = 1, nmodes
            if (invw2(ll) > 0.0_dp) then
              factor_l = 0.5_dp * invw2(ll)
              v1(ll, kk, jj_glob, ii_win) = &
                  v1(ll, kk, jj_glob, ii_win) + vtmp1_l
              if (vtmp1_l > 0.0_dp) then
                gbuf_l = 0.0_dp
                do mu = 1, nmodes
                  do vu = 1, nmodes
                    gbuf_l = gbuf_l + dble(conjg(dyn(mu, ll)) * &
                        el_ph_sum_t(mu, vu) * dyn(vu, ll))
                  end do
                end do
                gavg(ll, kk, jj_glob, ii_win) = &
                    gavg(ll, kk, jj_glob, ii_win) + &
                    gbuf_l * factor_l * gauss_ep(ll, kk, 1, 1, 1)
              end if
              gavg_lr(ll, kk, jj_glob, ii_win) = &
                  gavg_lr(ll, kk, jj_glob, ii_win) + &
                  el_ph_lr_l * invq2 * gauss_ep(ll, kk, 1, 1, 1) * invw(ll) * lr_q_weight(ll)
              if (use_q2d) then
                if (q2d_weight(ll) > 0.0_dp) then
                  gavg_q2d(ll, kk, jj_glob, ii_win) = &
                      gavg_q2d(ll, kk, jj_glob, ii_win) + &
                      el_ph_lr_l * q2d_weight(ll) * gauss_ep(ll, kk, 1, 1, 1) * invw(ll)
                end if
              end if
            end if
          end do
        end do
      end do
      !$omp end do
      deallocate(el_ph_sum_t)
      !$omp end parallel
      t_sym1 = wall_time()
      prof_sym_time = prof_sym_time + (t_sym1 - t_sym0)
    end do ! jj blocks

    !$acc end data
    deallocate(el_ph_abs_chunk)
    deallocate(sum_blk)
    deallocate(vtmp1_blk)
    deallocate(lr_blk)
    ! Keep host/device memory bounded between q/window calls.
    if (mpi_rank == 0 .and. epic_verbose) then
      write(6, '("    gaussian host buffers released: ",i0," B (budget ",i0," B)")') &
          bytes_per_k + bytes_per_jj, budget_bytes
    end if
  end subroutine gaussian_scatter_window

  ! symdyn_munu_fast: EPIC hot-path variant of QE's symdyn_munu_new for
  ! small supercells (3*nat <= 24, e.g. the 2-atom SiGe primitive cell).
  ! QE's dyn_pattern_to_cart allocates two 3*nat matrices and calls two
  ! zgemms on the host for every (jj,kk) pair in the OpenMP loop; for 6x6
  ! matrices that dominated the symmetry phase on CPU builds with a
  ! multithreaded BLAS.  The explicit loops below avoid heap allocation and
  ! BLAS nesting while preserving the same operations.  Larger cells fall
  ! back to the upstream routine.
  subroutine symdyn_munu_fast(dyn, u, xq, s, invs, rtau, irt, at, &
      bg, nsymq, nat, irotmq, minus_q)
    complex(dp), intent(inout) :: dyn(3*nat, 3*nat)
    complex(dp), intent(in) :: u(3*nat, 3*nat)
    real(dp), intent(in) :: xq(3), rtau(3, 48, nat), at(3, 3), bg(3, 3)
    integer, intent(in) :: s(3, 3, 48), invs(48), irt(48, nat)
    integer, intent(in) :: nsymq, nat, irotmq
    logical, intent(in) :: minus_q
    complex(dp) :: work1(3*nat, 3*nat), work2(3*nat, 3*nat)
    complex(dp) :: phi(3, 3, nat, nat), wrk(3, 3)
    complex(dp) :: acc
    integer :: i, j, k, l, na, nb, m, icart, jcart, imode, jmode

    if (3*nat > 24) then
      call symdyn_munu_new(dyn, u, xq, s, invs, rtau, irt, at, bg, &
          nsymq, nat, irotmq, minus_q)
      return
    end if

    m = 3*nat
    do j = 1, m
      do i = 1, m
        acc = (0.0_dp, 0.0_dp)
        do k = 1, m
          acc = acc + dyn(i, k) * conjg(u(j, k))
        end do
        work1(i, j) = acc
      end do
    end do
    do j = 1, m
      do i = 1, m
        acc = (0.0_dp, 0.0_dp)
        do k = 1, m
          acc = acc + u(i, k) * work1(k, j)
        end do
        work2(i, j) = acc
      end do
    end do
    do na = 1, nat
      do icart = 1, 3
        imode = 3*(na - 1) + icart
        do nb = 1, nat
          do jcart = 1, 3
            jmode = 3*(nb - 1) + jcart
            phi(icart, jcart, na, nb) = work2(imode, jmode)
          end do
        end do
      end do
    end do

    do na = 1, nat
      do nb = 1, nat
        do i = 1, 3
          do j = 1, 3
            acc = (0.0_dp, 0.0_dp)
            do k = 1, 3
              do l = 1, 3
                acc = acc + phi(k, l, na, nb) * at(k, i) * at(l, j)
              end do
            end do
            wrk(i, j) = acc
          end do
        end do
        phi(:, :, na, nb) = wrk
      end do
    end do

    call symdynph_gq_new(xq, phi, s, invs, rtau, irt, nsymq, nat, &
        irotmq, minus_q)

    do na = 1, nat
      do nb = 1, nat
        do i = 1, 3
          do j = 1, 3
            acc = (0.0_dp, 0.0_dp)
            do k = 1, 3
              do l = 1, 3
                acc = acc + phi(k, l, na, nb) * bg(i, k) * bg(j, l)
              end do
            end do
            wrk(i, j) = acc
          end do
        end do
        phi(:, :, na, nb) = wrk
      end do
    end do

    do na = 1, nat
      do icart = 1, 3
        imode = 3*(na - 1) + icart
        do nb = 1, nat
          do jcart = 1, 3
            jmode = 3*(nb - 1) + jcart
            dyn(imode, jmode) = phi(icart, jcart, na, nb)
          end do
        end do
      end do
    end do
  end subroutine symdyn_munu_fast

  ! read_external_eig: read an optional dense-NSCF eigenvalue override.
  ! Format: header "nk nb", then nk records "kx ky kz e1 ... enb"; k is in
  ! crystal coordinates and energies are in eV.  The routine allocates
  ! xk_out(3,nk) and et_out(nb,nk) and stops with a clear message on error.
  subroutine read_external_eig(fname, xk_out, et_out, nk, nb)
    character(len=*), intent(in) :: fname
    real(dp), allocatable, intent(out) :: xk_out(:,:), et_out(:,:)
    integer, intent(out) :: nk, nb
    integer :: i, j, iosl
    open(unit = 77, file = fname, status = 'old', action = 'read', iostat = iosl)
    if (iosl /= 0) then
      write(0, '("cannot open external eigenvalue file: ", a)') trim(fname)
      stop 1
    endif
    read(77, *, iostat = iosl) nk, nb
    if (iosl /= 0 .or. nk <= 0 .or. nb <= 0) then
      write(0, '("invalid external eigenvalue header: ", a)') trim(fname)
      stop 1
    endif
    allocate(xk_out(3, nk), et_out(nb, nk))
    do i = 1, nk
      read(77, *, iostat = iosl) (xk_out(j, i), j = 1, 3), (et_out(j, i), j = 1, nb)
      if (iosl /= 0) then
        write(0, '("cannot read external eigenvalue record ", i8)') i
        stop 1
      endif
    enddo
    close(77)
  end subroutine read_external_eig

  subroutine ext_wrapped_key(k, key)
    real(dp), intent(in) :: k(3)
    integer, intent(out) :: key(3)
    integer :: i
    do i = 1, 3
      ! Quantize wrapped crystal coordinates to 1e-5 for a bucket key.  The
      ! lookup validates the actual wrapped distance and falls back to a
      ! linear scan if a coordinate lies on a quantization boundary.
      key(i) = mod(nint(modulo(k(i), 1.0_dp) * 100000.0_dp), 100000)
    end do
  end subroutine ext_wrapped_key

  subroutine build_ext_eig_hash(xk_ext, nk, head, nxt, nbuckets)
    real(dp), intent(in) :: xk_ext(3, nk)
    integer, intent(in) :: nk
    integer, allocatable, intent(out) :: head(:), nxt(:)
    integer, intent(out) :: nbuckets
    integer :: i, b, key(3)
    integer(8) :: h
    nbuckets = max(1, 2 * nk)
    allocate(head(nbuckets), nxt(nk))
    head = 0
    nxt = 0
    do i = nk, 1, -1
      call ext_wrapped_key(xk_ext(:, i), key)
      h = mod(int(key(1), 8) * int(73856093, 8) + &
              int(key(2), 8) * int(19349663, 8) + &
              int(key(3), 8) * int(83492791, 8), int(nbuckets, 8))
      b = int(h) + 1
      nxt(i) = head(b)
      head(b) = i
    end do
  end subroutine build_ext_eig_hash

  subroutine find_ext_eig(k, xk_ext, nk, head, nxt, nbuckets, idx)
    real(dp), intent(in) :: k(3), xk_ext(3, nk)
    integer, intent(in) :: nk, head(:), nxt(:), nbuckets
    integer, intent(out) :: idx
    integer :: j, b, key(3)
    integer(8) :: h
    real(dp) :: dx
    idx = 0
    call ext_wrapped_key(k, key)
    h = mod(int(key(1), 8) * int(73856093, 8) + &
            int(key(2), 8) * int(19349663, 8) + &
            int(key(3), 8) * int(83492791, 8), int(nbuckets, 8))
    b = int(h) + 1
    j = head(b)
    do while (j /= 0)
      dx = k(1) - xk_ext(1, j)
      dx = dx - nint(dx)
      if (abs(dx) <= 1.0d-5) then
        dx = k(2) - xk_ext(2, j)
        dx = dx - nint(dx)
        if (abs(dx) <= 1.0d-5) then
          dx = k(3) - xk_ext(3, j)
          dx = dx - nint(dx)
          if (abs(dx) <= 1.0d-5) then
            idx = j
            return
          end if
        end if
      end if
      j = nxt(j)
    end do
    ! Boundary fallback: preserve the exact wrapped-distance semantics of the
    ! former linear scan if quantization put a near-boundary point in another
    ! bucket.
    do j = 1, nk
      dx = k(1) - xk_ext(1, j)
      dx = dx - nint(dx)
      if (abs(dx) > 1.0d-5) cycle
      dx = k(2) - xk_ext(2, j)
      dx = dx - nint(dx)
      if (abs(dx) > 1.0d-5) cycle
      dx = k(3) - xk_ext(3, j)
      dx = dx - nint(dx)
      if (abs(dx) <= 1.0d-5) then
        idx = j
        return
      end if
    end do
  end subroutine find_ext_eig

  ! tetra_scatter_window: linear tetrahedron integration of the electronic
  ! double-delta for one q point and one valence/conduction energy window.
  ! The uniform full k mesh tetrahedra (built by QE's opt_tetra_init) are
  ! traversed once per band pair; every tetrahedron contributes only to the
  ! target energy pairs that lie inside its vertex-energy ranges.  The
  ! q-summed numerator and denominator therefore replace the Gaussian
  ! double-delta tables while the phonon frequency q-convolution (gauss_ep)
  ! and all mode/band logic of epic.f90 are unchanged.
  subroutine tetra_scatter_window(ii_win, iq_win, el_ph_abs)
    integer, intent(in) :: ii_win, iq_win
    complex(dp), intent(in) :: el_ph_abs(:,:,:,:,:)

    integer :: ne_win, nsub, jlo, jhi, j2lo0, j2hi0, j2lo, j2hi
    integer :: jlo_e, jhi_e, jlo_f, jhi_f, jlo_u, jhi_u
    integer :: jj, jj2, kk_local, nt, vv, isub, jsub, ibnd, jbnd, ikp, ii_t
    integer :: ipert, jpert
    integer :: vertex_pair(20), vertex_kq(20)
    real(dp) :: ev(4), fv(4), w(4), wsum, weight_q, vtmp1
    real(dp) :: emin, emax, fmin, fmax, e0, e1, factor, gbuf
    real(dp) :: ee_ry, de_ry, tol_rect
    integer :: nmax_final
    real(dp), allocatable :: v1_q(:,:), lr_q(:,:)
    real(dp), allocatable :: v1_q_t(:,:), lr_q_t(:,:)
    complex(dp), allocatable :: sum_q(:,:,:,:), el_ph_sum(:,:)
    complex(dp), allocatable :: sum_q_t(:,:,:,:), el_ph_eff_t(:,:,:)

    ne_win = ne(ii_win)
    nsub = nsubbnd(ii_win)
    nmax_final = ne_win + ndemax - 1
    ee_ry = ee(ii_win) / rytoev
    de_ry = de(ii_win) / rytoev
    tol_rect = 1.d-8

    allocate(v1_q(ne_win, 2*ndemax-1))
    allocate(lr_q(ne_win, 2*ndemax-1))
    allocate(sum_q(nmodes, nmodes, ne_win, 2*ndemax-1))
    allocate(el_ph_sum(nmodes, nmodes))
    v1_q = 0.d0
    lr_q = 0.d0
    sum_q = (0.d0, 0.d0)
    el_ph_sum = (0.d0, 0.d0)
    weight_q = wq(iq_win) * wspin

    ! Each thread accumulates a private copy of the target arrays; the
    ! reduction is performed once after the tetrahedron loop.
    !$omp parallel default(shared) &
    !$omp private(nt, vv, isub, jsub, ibnd, jbnd, ikp, ipert, jpert, &
    !$omp         vertex_pair, vertex_kq, ev, fv, w, wsum, emin, emax, fmin, fmax, &
    !$omp         e0, e1, jlo, jhi, j2lo0, j2hi0, j2lo, j2hi, &
    !$omp         jlo_e, jhi_e, jlo_f, jhi_f, jlo_u, jhi_u, jj, jj2, kk_local, &
    !$omp         v1_q_t, lr_q_t, sum_q_t, ii_t, el_ph_eff_t)
    allocate(v1_q_t(ne_win, 2*ndemax-1))
    allocate(lr_q_t(ne_win, 2*ndemax-1))
    allocate(sum_q_t(nmodes, nmodes, ne_win, 2*ndemax-1))
    allocate(el_ph_eff_t(nmodes, nmodes, 4))
    v1_q_t = 0.d0
    lr_q_t = 0.d0
    sum_q_t = (0.d0, 0.d0)
    el_ph_eff_t = (0.d0, 0.d0)
    !$omp do schedule(dynamic,1)
    do nt = 1, ntetra
      do vv = 1, nntetra
        ikp = pair_of_full(tetra(vv, nt))
        vertex_pair(vv) = ikp
        vertex_kq(vv) = ikqs(ikp)
      end do
      do isub = 1, nsub
        ibnd = bpair(1, ii_win) + isub - 1
        if (nntetra == 4) then
          do vv = 1, 4
            ev(vv) = et(ibnd, tetra(vv, nt))
          end do
        else
          ev = 0.d0
          do ii_t = 1, nntetra
            do vv = 1, 4
              ev(vv) = ev(vv) + wlsm(vv, ii_t) * et(ibnd, tetra(ii_t, nt))
            end do
          end do
        end if
        emin = minval(ev)
        emax = maxval(ev)
        call energy_grid_range(ee_ry, de_ry, nmax_final, emin, emax, jlo_e, jhi_e)
        do jsub = 1, nsub
          jbnd = bpair(1, ii_win) + jsub - 1
          if (nntetra == 4) then
            do vv = 1, 4
              fv(vv) = et(jbnd, vertex_kq(vv))
            end do
          else
            fv = 0.d0
            do ii_t = 1, nntetra
              do vv = 1, 4
                fv(vv) = fv(vv) + wlsm(vv, ii_t) * et(jbnd, vertex_kq(ii_t))
              end do
            end do
            el_ph_eff_t = (0.d0, 0.d0)
            do ii_t = 1, nntetra
              ikp = vertex_pair(ii_t)
              do vv = 1, 4
                do jpert = 1, nmodes
                  do ipert = 1, nmodes
                    el_ph_eff_t(ipert, jpert, vv) = el_ph_eff_t(ipert, jpert, vv) + &
                        wlsm(vv, ii_t) * el_ph_abs(ipert, jpert, jsub, isub, ikp)
                  end do
                end do
              end do
            end do
          end if
          fmin = minval(fv)
          fmax = maxval(fv)
          call energy_grid_range(ee_ry, de_ry, nmax_final, fmin, fmax, jlo_f, jhi_f)
          ! Both energy orientations are included in one target pair:
          !   (E-e(k), E'-f(k+q)) and (E'-e(k), E-f(k+q)).
          ! Therefore an output pair can contribute if E or E' lies in
          ! the initial-band range (and the other in the final-band range).
          if (jhi_e < jlo_e) then
            jlo_u = jlo_f
            jhi_u = jhi_f
          else if (jhi_f < jlo_f) then
            jlo_u = jlo_e
            jhi_u = jhi_e
          else
            jlo_u = min(jlo_e, jlo_f)
            jhi_u = max(jhi_e, jhi_f)
          end if
          if (jlo_u > jhi_u) cycle
          jlo = max(1, jlo_u)
          jhi = min(ne_win, jhi_u)
          j2lo0 = max(1, jlo_u)
          j2hi0 = min(nmax_final, jhi_u)
          if (jlo > jhi .or. j2lo0 > j2hi0) cycle
          do jj = jlo, jhi
            e0 = egrid(jj, ii_win, 1)
            j2lo = max(j2lo0, jj - ndemax + 1)
            j2hi = min(j2hi0, jj + ndemax - 1)
            if (j2lo > j2hi) cycle
            do jj2 = j2lo, j2hi
              kk_local = jj2 - jj + ndemax
              if (kk_local < 1 .or. kk_local > 2*ndemax-1) cycle
              e1 = egrid(jj2, ii_win, 1)
              ! Evaluate only targets lying in one of the two orientation
              ! rectangles to avoid unnecessary weight calls.
              if (.not. ((e0 >= emin - tol_rect .and. e0 <= emax + tol_rect .and. &
                          e1 >= fmin - tol_rect .and. e1 <= fmax + tol_rect) .or. &
                         (e1 >= emin - tol_rect .and. e1 <= emax + tol_rect .and. &
                          e0 >= fmin - tol_rect .and. e0 <= fmax + tol_rect))) cycle
              call tetra_double_delta_weights(ev, fv, e0, e1, w)
              wsum = w(1) + w(2) + w(3) + w(4)
              if (wsum <= 0.d0) cycle
              v1_q_t(jj, kk_local) = v1_q_t(jj, kk_local) + weight_q * wsum
              if (isub == jsub) then
                lr_q_t(jj, kk_local) = lr_q_t(jj, kk_local) + weight_q * wsum
              end if
              do vv = 1, 4
                if (abs(w(vv)) <= 1.d-30) cycle
                if (nntetra == 4) then
                  ikp = vertex_pair(vv)
                  do jpert = 1, nmodes
                    do ipert = 1, nmodes
                      sum_q_t(ipert, jpert, jj, kk_local) = &
                          sum_q_t(ipert, jpert, jj, kk_local) + &
                          (weight_q * w(vv)) * el_ph_abs(ipert, jpert, jsub, isub, ikp)
                    end do
                  end do
                else
                  do jpert = 1, nmodes
                    do ipert = 1, nmodes
                      sum_q_t(ipert, jpert, jj, kk_local) = &
                          sum_q_t(ipert, jpert, jj, kk_local) + &
                          (weight_q * w(vv)) * el_ph_eff_t(ipert, jpert, vv)
                    end do
                  end do
                end if
              end do
            end do
          end do
        end do
      end do
    end do
    !$omp end do
    !$omp critical
    v1_q = v1_q + v1_q_t
    lr_q = lr_q + lr_q_t
    sum_q = sum_q + sum_q_t
    !$omp end critical
    deallocate(v1_q_t)
    deallocate(lr_q_t)
    deallocate(sum_q_t)
    deallocate(el_ph_eff_t)
    !$omp end parallel

    do jj = 1, ne_win
      do kk_local = 1, 2*ndemax-1
        vtmp1 = v1_q(jj, kk_local)
        if (vtmp1 <= 0.d0) cycle
        el_ph_sum = sum_q(:, :, jj, kk_local)
        call symdyn_munu_new(el_ph_sum, u, xq, s, invs, rtau, irt, at, &
            bg, nsymq, nat, irotmq, minus_q)
        do ll = 1, nmodes
          if (invw2(ll) > 0.d0) then
            factor = 0.5d0 * invw2(ll)
            v1(ll, kk_local, jj, ii_win) = v1(ll, kk_local, jj, ii_win) + vtmp1
            gbuf = 0.d0
            do mu = 1, nmodes
              do vu = 1, nmodes
                gbuf = gbuf + dble(conjg(dyn(mu, ll)) * &
                    el_ph_sum(mu, vu) * dyn(vu, ll))
              end do
            end do
            gavg(ll, kk_local, jj, ii_win) = gavg(ll, kk_local, jj, ii_win) + &
                gbuf * factor * gauss_ep(ll, kk_local, 1, 1, 1)
            gavg_lr(ll, kk_local, jj, ii_win) = gavg_lr(ll, kk_local, jj, ii_win) + &
                lr_q(jj, kk_local) * invq2 * gauss_ep(ll, kk_local, 1, 1, 1) * invw(ll) * lr_q_weight(ll)
          end if
        end do
      end do
    end do

    deallocate(v1_q)
    deallocate(lr_q)
    deallocate(sum_q)
    deallocate(el_ph_sum)
  end subroutine tetra_scatter_window

end program epic
