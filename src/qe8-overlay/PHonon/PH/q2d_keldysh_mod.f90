! q2d_keldysh_mod.f90
!
! Fortran half of the no-Wannier 2D polar electron-phonon path.
!
! The wavefunction overlaps M_{kappa mn}(k,Q) and S_{kappa mn}(k,Q),
! the Q2D dipolar vertex and the |g(k,q)|^2 table are extracted from QE
! save wavefunctions by scripts/q2d_dipolar.py (no Wannier interpolation).
! This module reads that table, performs the full periodic-k/q Keldysh
! scattering sum on the supplied energy grid, and writes/reads an
! energy-resolved rate table consumed by tau.epic.x.
!
! The module is independent of QE modules so it links both into epic.x and
! into the standalone tau.epic.x.
!
! Table format (q2d ms v1):
!   # EPIC STAR q2d ms table v1
!   nk nbnd nq nmodes
!   temperature_K sigma_eV
!   area_bohr2
!   alpha(3,3)  (three rows)
!   for ik=1..nk: kfrac1 kfrac2 E(1..nbnd) [eV]
!   for iq=1..nq: qfrac1 qfrac2 kq_map(1..nk)
!   omega_cm1(1..nmodes)
!   for iq=1..nq; nu=1..nmodes; ik=1..nk:
!       g2(1..nbnd) [eV^2]
!
! Energy table format (q2d energy v1):
!   # EPIC STAR q2d keldysh energy v1
!   nE nmodes
!   E(eV) rate(1..nmodes) [s^-1]
module q2d_keldysh_mod
  implicit none
  integer, parameter :: q2d_dp = kind(1.0d0)

  real(q2d_dp), parameter :: q2d_pi = 3.14159265358979323846_q2d_dp
  real(q2d_dp), parameter :: q2d_hbar_ev_s = 6.582119569e-16_q2d_dp
  real(q2d_dp), parameter :: q2d_kb_ev_k = 8.617333262e-5_q2d_dp
  real(q2d_dp), parameter :: q2d_cmm1_ev = 1.239841984e-4_q2d_dp

contains

  subroutine q2d_compute_energy_rates(fname, nE, egrid, nmodes_out, &
      rate_mode, ierr)
    character(len=*), intent(in) :: fname
    integer, intent(in) :: nE
    real(q2d_dp), intent(in) :: egrid(nE)
    integer, intent(out) :: nmodes_out, ierr
    real(q2d_dp), allocatable, intent(out) :: rate_mode(:,:)

    integer :: iu, ios, nk, nbnd, nq, nmodes, ik, ib, iq, nu, jk, ie
    integer :: istate, nstate, j, nunique, i1
    real(q2d_dp) :: temp, sigma, area, alpha(3,3), omega_ev, nB
    real(q2d_dp) :: ek, ekq, dabs, dem, gabs, gem, pref, gval
    real(q2d_dp) :: E, lo, hi, wgt, tol
    real(q2d_dp), allocatable :: row(:)
    real(q2d_dp), allocatable :: kfrac(:,:), eband(:,:), qfrac(:,:)
    real(q2d_dp), allocatable :: omega(:), g2(:,:,:,:)
    real(q2d_dp), allocatable :: state_E(:), state_rate(:,:)
    real(q2d_dp), allocatable :: uE(:), uR(:,:), keyR(:)
    integer, allocatable :: kqmap(:,:), ucnt(:)
    character(len=512) :: header

    ierr = 0
    nmodes_out = 0
    open(newunit=iu, file=trim(fname), status='old', form='formatted', &
        iostat=ios)
    if (ios /= 0) then
      ierr = 1
      return
    end if
    read(iu, '(a)', iostat=ios) header
    if (ios /= 0 .or. index(header, 'q2d ms table') == 0) then
      close(iu)
      ierr = 2
      return
    end if
    read(iu, *, iostat=ios) nk, nbnd, nq, nmodes
    if (ios /= 0 .or. nk <= 0 .or. nbnd <= 0 .or. nq <= 0 .or. &
        nmodes <= 0) then
      close(iu)
      ierr = 3
      return
    end if
    read(iu, *, iostat=ios) temp, sigma
    if (ios /= 0 .or. temp <= 0.0_q2d_dp .or. sigma <= 0.0_q2d_dp) then
      close(iu)
      ierr = 4
      return
    end if
    read(iu, *, iostat=ios) area
    do ib = 1, 3
      read(iu, *, iostat=ios) alpha(ib, 1:3)
    end do
    allocate(kfrac(nk, 2), eband(nk, nbnd), qfrac(nq, 2), &
        omega(nmodes), kqmap(nq, nk), g2(nk, nbnd, nq, nmodes), row(nbnd))
    do ik = 1, nk
      read(iu, *, iostat=ios) kfrac(ik, 1:2), row(1:nbnd)
      if (ios /= 0) exit
      eband(ik, 1:nbnd) = row(1:nbnd)
    end do
    do iq = 1, nq
      read(iu, *, iostat=ios) qfrac(iq, 1:2), kqmap(iq, 1:nk)
      if (ios /= 0) exit
    end do
    read(iu, *, iostat=ios) omega(1:nmodes)
    do iq = 1, nq
      do nu = 1, nmodes
        do ik = 1, nk
          read(iu, *, iostat=ios) row(1:nbnd)
          if (ios /= 0) exit
          g2(ik, 1:nbnd, iq, nu) = row(1:nbnd)
        end do
      end do
    end do
    close(iu)
    if (ios /= 0) then
      ierr = 5
      deallocate(kfrac, eband, qfrac, omega, kqmap, g2, row)
      return
    end if

    nmodes_out = nmodes
    nstate = nk * nbnd
    allocate(rate_mode(nmodes, nE), state_E(nstate), &
        state_rate(nmodes, nstate), uE(nstate), uR(nmodes, nstate), &
        ucnt(nstate), keyR(nmodes))
    rate_mode = 0.0_q2d_dp
    state_rate = 0.0_q2d_dp
    pref = 2.0_q2d_dp * q2d_pi / q2d_hbar_ev_s

    ! Evaluate the q-resolved Keldysh rate at every tabulated band state.
    istate = 0
    do ik = 1, nk
      do ib = 1, nbnd
        istate = istate + 1
        ek = eband(ik, ib)
        state_E(istate) = ek
        do iq = 1, nq
          jk = kqmap(iq, ik)
          if (jk < 1 .or. jk > nk) cycle
          ekq = eband(jk, ib)
          do nu = 1, nmodes
            omega_ev = omega(nu) * q2d_cmm1_ev
            if (omega_ev <= 0.0_q2d_dp) cycle
            gval = g2(ik, ib, iq, nu)
            if (gval <= 0.0_q2d_dp) cycle
            nB = 1.0_q2d_dp / (exp(omega_ev / (q2d_kb_ev_k * temp)) - 1.0_q2d_dp)
            dabs = ekq - ek - omega_ev
            dem = ekq - ek + omega_ev
            gabs = exp(-0.5_q2d_dp * (dabs / sigma)**2) / &
                (sqrt(2.0_q2d_dp * q2d_pi) * sigma)
            gem = exp(-0.5_q2d_dp * (dem / sigma)**2) / &
                (sqrt(2.0_q2d_dp * q2d_pi) * sigma)
            state_rate(nu, istate) = state_rate(nu, istate) + &
                pref * gval * (nB * gabs + (nB + 1.0_q2d_dp) * gem) / dble(nq)
          end do
        end do
      end do
    end do

    ! Sort states by energy, combine degenerate k points by averaging their
    ! rates, and linearly interpolate the rate onto the requested energy grid.
    ! The latter is important because a finite k mesh can have only a handful
    ! of unique band energies inside a thermal window; simple nearest-bin
    ! assignment would put all weight on one isolated energy point.
    do j = 2, nstate
      E = state_E(j)
      keyR = state_rate(:, j)
      i1 = j - 1
      do while (i1 >= 1 .and. state_E(i1) > E)
        state_E(i1 + 1) = state_E(i1)
        state_rate(:, i1 + 1) = state_rate(:, i1)
        i1 = i1 - 1
      end do
      state_E(i1 + 1) = E
      state_rate(:, i1 + 1) = keyR
    end do
    nunique = 0
    uE = 0.0_q2d_dp
    uR = 0.0_q2d_dp
    ucnt = 0
    do j = 1, nstate
      if (nunique == 0 .or. abs(state_E(j) - uE(nunique)) > 1.0e-7_q2d_dp) then
        nunique = nunique + 1
        uE(nunique) = state_E(j)
        uR(:, nunique) = state_rate(:, j)
        ucnt(nunique) = 1
      else
        uR(:, nunique) = uR(:, nunique) + state_rate(:, j)
        ucnt(nunique) = ucnt(nunique) + 1
      end if
    end do
    do j = 1, nunique
      uR(:, j) = uR(:, j) / dble(ucnt(j))
    end do
    tol = max(0.05_q2d_dp, 5.0_q2d_dp * sigma)
    do ie = 1, nE
      E = egrid(ie)
      if (E < uE(1) - tol .or. E > uE(nunique) + tol) cycle
      if (E <= uE(1)) then
        rate_mode(:, ie) = uR(:, 1)
        cycle
      end if
      if (E >= uE(nunique)) then
        rate_mode(:, ie) = uR(:, nunique)
        cycle
      end if
      i1 = 1
      do j = 2, nunique
        if (uE(j) <= E) i1 = j
      end do
      if (i1 >= nunique) then
        rate_mode(:, ie) = uR(:, nunique)
        cycle
      end if
      lo = uE(i1)
      hi = uE(i1 + 1)
      if (hi - lo <= 1.0e-12_q2d_dp) then
        rate_mode(:, ie) = uR(:, i1)
      else
        wgt = (E - lo) / (hi - lo)
        rate_mode(:, ie) = (1.0_q2d_dp - wgt) * uR(:, i1) + wgt * uR(:, i1 + 1)
      end if
    end do
    deallocate(kfrac, eband, qfrac, omega, kqmap, g2, row, &
        state_E, state_rate, uE, uR, ucnt, keyR)
  end subroutine q2d_compute_energy_rates

  subroutine q2d_write_energy_table(fname, nE, nmodes, egrid, rate_mode, ierr)
    character(len=*), intent(in) :: fname
    integer, intent(in) :: nE, nmodes
    real(q2d_dp), intent(in) :: egrid(nE), rate_mode(nmodes, nE)
    integer, intent(out) :: ierr
    integer :: iu, ie, ios
    ierr = 0
    open(newunit=iu, file=trim(fname), status='replace', form='formatted', &
        iostat=ios)
    if (ios /= 0) then
      ierr = 1
      return
    end if
    write(iu, '(a)') '# EPIC STAR q2d keldysh energy v1'
    write(iu, '(2i10)') nE, nmodes
    do ie = 1, nE
      write(iu, '(*(es18.8,1x))') egrid(ie), rate_mode(1:nmodes, ie)
    end do
    close(iu)
  end subroutine q2d_write_energy_table

  subroutine q2d_read_energy_table(fname, nE, nmodes, egrid, rate_mode, ierr)
    character(len=*), intent(in) :: fname
    integer, intent(out) :: nE, nmodes, ierr
    real(q2d_dp), allocatable, intent(out) :: egrid(:), rate_mode(:,:)
    integer :: iu, ios, ie
    character(len=512) :: header
    ierr = 0
    nE = 0
    nmodes = 0
    open(newunit=iu, file=trim(fname), status='old', form='formatted', &
        iostat=ios)
    if (ios /= 0) then
      ierr = 1
      return
    end if
    read(iu, '(a)', iostat=ios) header
    if (ios /= 0 .or. index(header, 'q2d keldysh energy') == 0) then
      close(iu)
      ierr = 2
      return
    end if
    read(iu, *, iostat=ios) nE, nmodes
    if (ios /= 0 .or. nE <= 0 .or. nmodes <= 0) then
      close(iu)
      ierr = 3
      return
    end if
    allocate(egrid(nE), rate_mode(nmodes, nE))
    rate_mode = 0.0_q2d_dp
    do ie = 1, nE
      read(iu, *, iostat=ios) egrid(ie), rate_mode(1:nmodes, ie)
      if (ios /= 0) exit
    end do
    close(iu)
    if (ios /= 0) then
      ierr = 4
      deallocate(egrid, rate_mode)
      nE = 0
      nmodes = 0
    end if
  end subroutine q2d_read_energy_table

end module q2d_keldysh_mod
