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
!   * OpenACC directives (compiled by dm-qe with -acc) offload the two
!     independent table builds: the electronic Gaussian table and the
!     el_ph_abs(ipert,jpert,jsub,isub,ik) table.  The dominant scattering
!     sum stays on the host because it calls symdyn_munu_new for each
!     energy pair; it is OpenMP-parallel over the energy rows jj (set
!     OMP_NUM_THREADS; the result is bitwise independent of the thread
!     count).  For small grids the accelerator setup/copy overhead can
!     outweigh the table-build speedup.
!
! Original EPIC STAR implementation by Deng Tianqi (2020), adapted to the
! dm-qe/QE 8 build in this repository.
!-----------------------------------------------------------------------

program epic
  use kinds, only : dp
  use constants, only : ry_to_cmm1, rytoev, degspin, eps8, eps12, tpi, bohr_radius_angs
  use symm_base, only : t_rev_sym => t_rev
  USE ktetra
  implicit none

  integer, parameter :: nwin = 2
  integer, parameter :: uni = 101
  integer, parameter :: uno = 102
  integer, parameter :: uno2 = 103
  real(dp), parameter :: epsw2 = (10_dp / ry_to_cmm1)**2

  logical :: minus_q, time_reversal, ltmp
  integer :: nmodes, nqs, nspin, nbnd, nkstot, nksqtot, &
      nat, nsymq, irotmq, iq, ik, ikk, ikq, ibnd, jbnd, isub, jsub, &
      nu, mu, vu, ipert, jpert, ii, jj, kk, ll, mm, nn, ijob, &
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
  logical :: overhw, use_ext_eig
  integer :: ios, nk_ext, nbnd_ext, ik_ext
  character(len=256) :: fni, prefix, job, fmt, eigfile
  character(len=32) :: s1, s2, s3, s4, s5
  real(dp) :: dx

  real(dp), allocatable :: gavg(:,:,:,:)
  real(dp), allocatable :: gavg_lr(:,:,:,:)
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
  complex(dp), allocatable :: el_ph_abs(:,:,:,:,:)
  complex(dp), allocatable :: el_ph_sum(:,:)

  write(6, '("Reading standard input")')
  read(5, '(a)') fni
  read(5, '(a)') prefix
  read(5, '(a)') job
  read(5, *) ev, dev, nev, bvmin, bvmax
  read(5, *) ec, dec, nec, bcmin, bcmax
  read(5, *) gtmp1, gtmp2
  if (nev <= 0 .or. nec <= 0 .or. dev == 0.d0 .or. dec == 0.d0) then
    write(0, '("invalid energy-grid parameters for valence/conduction windows")')
    stop 1
  endif
  if (gtmp1 <= 0.d0 .or. gtmp2 <= 0.d0) then
    write(0, '("electron and phonon Gaussian widths must be positive")')
    stop 1
  endif
  eigfile = ' '
  read(5, '(a)', iostat=ios) eigfile
  use_ext_eig = (ios == 0 .and. len_trim(eigfile) > 0)
  ! job type, other terms are reserved for testing
  if (trim(job) .eq. 'epic') then
    ijob = 5
  else
    write(0, '("Error: wrong job type")')
    stop 1
  endif
  open(uni, file = fni, form = 'unformatted', status = 'old')
  read(uni)
  read(uni) ii, nat, ii, ii, nsym, ii, ii, &
      ii, nspin, nbnd, nmodes, nqs
  allocate( w2(nmodes))
  allocate( wavg(nmodes))
  wavg = 0.d0
  do ii = 1, 14
    read(uni)
  end do
  dEmax = 0.d0
  do iq = 1, nqs
    do ii = 1, 29
      read(uni)
    end do
    read(uni) (w2(ll), ll = 1, nmodes)
    read(uni)
    read(uni) 
    do ll = 1, nmodes
      if (w2(ll) > 0.d0) then
        if (sqrt(w2(ll)) > dEmax) then
          dEmax = sqrt(w2(ll))
        end if
        wavg(ll) = wavg(ll) + sqrt(w2(ll))
      end if
    end do
  end do
  close(uni)
  ! Legacy header field expected by tau.epic (average phonon frequency in
  ! cm^-1); compute the branch-averaged value over the irreducible q points
  ! instead of writing a placeholder zero.
  if (nqs > 0) wavg = wavg / dble(nqs) * ry_to_cmm1
  dEmax = dEmax + 5.d0 * gtmp2 / rytoev

  open(uni, file = fni, form = 'unformatted', status = 'old')
  write(6, '("Reading file ", a)') trim(fni)
  read(uni) s1, s2, s3
  write(6, '("    title: ", a, ", date: ", a, ", time: ", a)') &
      trim(s1), trim(s2), trim(s3)
  read(uni) ii, nat, ii, ii, ii, ii, ii, &
      ii, nspin, nbnd, nmodes, nqs
  write(s1, '(i8)') nqs
  write(s2, '(i8)') nbnd
  write(s3, '(i8)') nspin
  write(s4, '(i8)') nmodes
  if (ijob .eq. 4 .and. nmodes .ne. nmodes_old) then
    write(0,'("wrong nmodes in input")')
    stop 1
  endif
  write(6, '("    nqs = ", a, " nbnd = ", a, " nspin = ", a, &
      " nmodes = ", a)') trim(adjustl(s1)), trim(adjustl(s2)), &
      trim(adjustl(s3)), trim(adjustl(s4))
  if (use_ext_eig) then
    call read_external_eig(trim(eigfile), xk_ext, et_ext, nk_ext, nbnd_ext)
    if (nbnd_ext < nbnd) then
      write(0, '("external eigenvalue file has fewer bands than epa.k")')
      stop 1
    endif
    write(6, '("    external eigenvalues: ", a, " nk = ", i8, " nbnd = ", i8)') &
        trim(eigfile), nk_ext, nbnd_ext
  endif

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
  write(6, '("    ndemax = ",i8)') ndemax
  allocate( gavg(nmodes, 2*ndemax-1, nemax, nwin))
  allocate(   v1(nmodes, 2*ndemax-1, nemax, nwin))
  allocate(gavg_lr(nmodes,2*ndemax-1, nemax, nwin))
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

  allocate(x_q(3, nqs))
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
  read(uni) nq1, nq2, nq3, nk1, nk2, nk3, k1, k2, k3
  read(uni) time_reversal, ltmp, ltmp, ltmp, ltmp, ltmp, ltmp
  read(uni) alat, volume, tpiba, tmp, tmp, tmp
  read(uni)
  read(uni)
  read(uni)
  read(uni) ((at(ii, jj), ii = 1, 3), jj = 1, 3)
  read(uni) ((bg(ii, jj), ii = 1, 3), jj = 1, 3)
  read(uni)
  read(uni)
  read(uni)
  read(uni) ((x_q(ii, jj), ii = 1, 3), jj = 1, nqs)
  read(uni) (wq(ii), ii = 1, nqs)
  read(uni)
  call cryst_to_cart(nqs, x_q, bg, 1)

  gtmp1 = rytoev/ gtmp1 ! here gtmp1 means the Gaussian parameter for electron
  sigma2 = - 0.5d0 * (gtmp1**2)
  gtmp2 = rytoev / gtmp2 ! here gtmp1 means the Gaussian parameter for phonon
  sigmap2 = - 0.5d0 * (gtmp2**2)
  sigmap_sqrttpi_m1 = 1.d0 * gtmp2 / sqrt(tpi)
  gavg = 0.0d0
  gavg_lr = 0.0d0
  F = 0.0d0
  ! evaluate g^2 distribution
  v1 = 0.d0
  do iq = 1, nqs
    xq(:) = x_q(:, iq)
    invq2 = tpiba*tpiba*(xq(1)*xq(1)+xq(2)*xq(2)+xq(3)*xq(3))
    if (invq2 > eps8) invq2 = bohr_radius_angs*bohr_radius_angs / invq2
    read(uni) nsymq, irotmq, ii, ii, nkstot, nksqtot
    write(s1, '(i8)') iq
    write(s2, '(i8)') nkstot
    write(s3, '(i8)') nksqtot
    write(6, '("    iq = ", a, " nkstot = ", a, " nksqtot = ", a)') &
        trim(adjustl(s1)), trim(adjustl(s2)), trim(adjustl(s3))
    allocate(xk(3,nkstot))
    allocate(wk(nkstot))
    allocate(et(nbnd, nkstot))
    if (ijob .eq. 4) allocate(gauss_ee(nbnd, nkstot,nemax))
   !if (ijob .eq. 4 .and. overhw) allocate(gauss_ep(nbnd, nkstot,nemax,nmodes,2))
    if (ijob .eq. 5 .or. ijob .eq. 6) allocate(gauss_ep(nmodes, 2*ndemax-1, 1, 1, 1))
    allocate(ikks(nksqtot))
    allocate(ikqs(nksqtot))
    allocate(el_ph_mat(nbnd, nbnd, nksqtot, nmodes))
    read(uni) minus_q
    read(uni)
    read(uni)
    read(uni) (((rtau(ii, jj, kk), ii = 1, 3), jj = 1, 48), kk = 1, nat)
    read(uni)
    read(uni)
    read(uni) ((u(ii, jj), ii = 1, nmodes), jj = 1, nmodes)
    read(uni)
    read(uni)
    read(uni)
    read(uni)
    read(uni) (((s(ii, jj, kk), ii = 1, 3), jj = 1, 3), kk = 1, 48)
    read(uni) (invs(ii), ii = 1, 48)
    read(uni)
    read(uni)
    read(uni)
    read(uni)
    read(uni) (t_rev(ii), ii = 1, 48)
    ! symdynph_gq_new reads time-reversal flags from symm_base, not from
    ! its argument list; propagate the values stored by ph.x so magnetic
    ! (t_rev=1) operations are symmetrized correctly.
    t_rev_sym(1:48) = t_rev(1:48)
    read(uni) ((irt(ii, jj), ii = 1, 48), jj = 1, nat)
    read(uni) ((xk(ii, jj), ii = 1, 3), jj = 1, nkstot)
    read(uni) (wk(ii), ii = 1, nkstot)
    read(uni) ((et(ii, jj), ii = 1, nbnd), jj = 1, nkstot)
    read(uni)
    read(uni)
    read(uni)
    if (use_ext_eig) then
      ! Replace EPA eigenvalues with the dense-NSCF values.  The converter
      ! writes all symmetry-star equivalents (and all bands) so that the
      ! exact k and k+q points below are present even when symmetry was used
      ! in the NSCF run.  Comparison is modulo reciprocal lattice vectors.
      do ik = 1, nkstot
        ik_ext = 0
        do jj = 1, nk_ext
          dx = xk(1,ik) - xk_ext(1,jj)
          dx = dx - nint(dx)
          if (abs(dx) > 1.0d-5) cycle
          dx = xk(2,ik) - xk_ext(2,jj)
          dx = dx - nint(dx)
          if (abs(dx) > 1.0d-5) cycle
          dx = xk(3,ik) - xk_ext(3,jj)
          dx = dx - nint(dx)
          if (abs(dx) <= 1.0d-5) then
            ik_ext = jj
            exit
          endif
        enddo
        if (ik_ext == 0) then
          write(0, '("external eigenvalue file does not contain k point ", 3f12.6)') &
              xk(:, ik)
          stop 1
        endif
        et(1:nbnd, ik) = et_ext(1:nbnd, ik_ext) / rytoev
      enddo
    endif
    read(uni) (ikks(ii), ii = 1, nksqtot)
    read(uni) (ikqs(ii), ii = 1, nksqtot)
    read(uni)
    read(uni) (w2(ii), ii = 1, nmodes)
    read(uni) ((dyn(ii, jj), ii = 1, nmodes), jj = 1, nmodes)
    read(uni) ((((el_ph_mat(ii, jj, kk, ll), ii = 1, nbnd), &
        jj = 1, nbnd), kk = 1, nksqtot), ll = 1, nmodes)
    CALL cryst_to_cart (nkstot,xk,bg, 1)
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
    if (ijob .eq. 5) then
      weight0 = wq(iq) * wspin
      do ii = 1, nwin
        ! prepare look-up table for gaussian
        allocate(gauss_ee(nsubbnd(ii), nkstot,nemax+ndemax))
        gauss_ee = 0.d0
        gauss_ep = 0.d0
        !$acc data copyin(et,egrid,bpair,de,nsubbnd) copyout(gauss_ee)
        !$acc parallel loop collapse(2) present(et,egrid,gauss_ee) private(ibnd)
        do jj = 1, nemax+ndemax
          do ik = 1, nkstot ! including both k and k+q
            !$acc loop seq
            do isub = 1, nsubbnd(ii)
              gauss_ee(isub,ik,jj) = 0.d0
              ibnd = isub + bpair(1,ii) - 1
              ! try to avoid underflow
              if (abs((et(ibnd, ik) - egrid(jj, ii, 1))*gtmp1) < 10.d0 &
                  & .and. (et(ibnd, ik) - egrid(1,ii,1))*de(ii) >= 0.d0) then
                gauss_ee(isub,ik,jj) = exp(sigma2 * (et(ibnd, ik) - egrid(jj, ii, 1))**2)
              end if
            end do
          end do
        end do
        !$acc end data
        do kk = 1, 2*ndemax-1
          do ll = 1, nmodes
            if (abs((degrid(kk, ii, 1)- omega(ll))*gtmp2) < 10.d0 .or. abs((degrid(kk, ii, 1)+ omega(ll))*gtmp2) < 10.d0) then
              gauss_ep(ll,kk,1,1,1) = sigmap_sqrttpi_m1*(exp(sigmap2 * (degrid(kk, ii, 1)- omega(ll))**2) &
                                                        +exp(sigmap2 * (degrid(kk, ii, 1)+ omega(ll))**2))
            end if
            F(kk,ii) = F(kk,ii) + gauss_ep(ll,kk,1,1,1)*wq(iq)
          end do
        end do
        ! prepare look-up table for elph matrix
        allocate(el_ph_abs(nmodes, nmodes, nsubbnd(ii), nsubbnd(ii), nksqtot))
        !$acc data copyin(el_ph_mat) copyout(el_ph_abs)
        !$acc parallel loop collapse(3) present(el_ph_mat,el_ph_abs) private(ibnd,jbnd)
        do jpert = 1, nmodes
          do ipert = 1, nmodes
            do ik = 1, nksqtot
              !$acc loop seq
              do isub = 1, nsubbnd(ii)
                ibnd = isub + bpair(1,ii) - 1
                !$acc loop seq
                do jsub = 1, nsubbnd(ii)
                  jbnd = jsub + bpair(1,ii) - 1
                  el_ph_abs(ipert, jpert, jsub, isub, ik) =  &
                        conjg(el_ph_mat(jbnd, ibnd, ik, ipert)) &
                      * el_ph_mat(jbnd, ibnd, ik, jpert)
                enddo
              enddo
            enddo
          enddo
        enddo
        !$acc end data
        ! Dominant cost: O(ne * (2*ndemax-1) * nksqtot * nsub^2 * nmodes^2).
        ! Each jj writes only its own v1/gavg/gavg_lr slice and the summation
        ! order inside one jj is unchanged, so the OpenMP result is
        ! bitwise identical to the serial one.
        !$omp parallel do schedule(dynamic,1) default(shared) &
        !$omp private(jj, kk, ik, ikk, ikq, isub, jsub, ipert, jpert, ll, mu, vu, &
        !$omp         weight, weight1, weight2, wmnkq, vtmp1, el_ph_lr, el_ph_sum, &
        !$omp         factor, gbuf)
        do jj = 1, ne(ii)
          do kk = max(ndemax+1-jj,1), min(2*ndemax-1,nemax+ndemax)
            el_ph_sum = (0.0d0, 0.0d0)
            el_ph_lr  = 0.d0
            vtmp1 = 0.0d0
            do ik = 1, nksqtot
              ikk = ikks(ik)
              ikq = ikqs(ik)
              weight = weight0 * wk(ikk)
              do isub = 1, nsubbnd(ii)
                if (gauss_ee(isub,ikk,jj) > 0.d0) then
                  weight1 = weight * gauss_ee(isub,ikk,jj)
                  weight2 = weight * gauss_ee(isub,ikk,kk+jj-ndemax)
                  ! long-range term
                  if (gauss_ee(isub,ikq,kk+jj-ndemax) > 0.d0) then
                     el_ph_lr = el_ph_lr + (weight1 * gauss_ee(isub,ikq,kk+jj-ndemax) + weight2 * gauss_ee(isub,ikq,jj))
                  end if
                  ! all
                  do jsub = 1, nsubbnd(ii)
                    ! absorption
                    if (gauss_ee(jsub,ikq,kk+jj-ndemax) > 0.d0) then
                      wmnkq = (weight1 * gauss_ee(jsub,ikq,kk+jj-ndemax) + weight2 * gauss_ee(jsub,ikq,jj))
                      vtmp1 = vtmp1 + wmnkq
                      do jpert = 1, nmodes
                        do ipert = 1, nmodes
                          el_ph_sum(ipert, jpert) = el_ph_sum(ipert, jpert) &
                              + el_ph_abs(ipert, jpert, jsub, isub, ik) * wmnkq
                        enddo
                      enddo
                    endif
                  enddo
                endif
              enddo
            enddo
            ! If no (k,q,band) pair contributes, el_ph_sum is exactly zero;
            ! skip the symmetry transform and the zero mode contraction.
            if (vtmp1 > 0.d0) then
              call symdyn_munu_new(el_ph_sum, u, xq, s, invs, rtau, irt, at, &
                  bg, nsymq, nat, irotmq, minus_q)
            endif
            do ll = 1, nmodes
              if (invw2(ll) .gt. 0.d0) then
                factor = 0.5d0  * invw2(ll)
                v1(ll, kk, jj, ii) = v1(ll, kk, jj, ii) + vtmp1
                gbuf = 0.0d0
                do mu = 1, nmodes
                  do vu = 1, nmodes
                    gbuf = gbuf + dble(conjg(dyn(mu, ll)) * &
                        el_ph_sum(mu, vu) * dyn(vu, ll))
                  enddo
                enddo
                gavg(ll, kk, jj, ii) = gavg(ll, kk, jj, ii) + gbuf * factor * gauss_ep(ll,kk,1,1,1)
                gavg_lr(ll, kk, jj, ii) = gavg_lr(ll, kk, jj, ii) + el_ph_lr * invq2 * gauss_ep(ll,kk,1,1,1) * invw(ll)
              end if
            enddo
          enddo ! ndemax
        enddo ! ne(ii)
        !$omp end parallel do
        deallocate(gauss_ee)
        deallocate(el_ph_abs)
      enddo ! nwin
    endif

    deallocate(xk)
    deallocate(wk)
    deallocate(et)
    if (ijob .eq. 5 .and. allocated(gauss_ee)) deallocate(gauss_ee)
    if (ijob .eq. 5 .and. allocated(gauss_ep)) deallocate(gauss_ep)
    deallocate(ikks)
    deallocate(ikqs)
    deallocate(el_ph_mat)
  enddo
  close(uni, status = 'keep')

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
  endif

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
          write(uno2, fmt) ii, jj, kk, (gavg_lr(nu, kk, jj, ii), &
              nu = 1, nmodes)
        enddo
      enddo
    enddo
    close(uno2, status = 'keep')
  endif
  close(uno, status = 'keep')

  deallocate(x_q)
  deallocate(wq)
  deallocate(w2)
  if (allocated(wavg)) deallocate(wavg)
  deallocate(dyn)
  deallocate(irt)
  deallocate(rtau)
  deallocate(u)
  deallocate(el_ph_sum)

contains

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

end program epic
