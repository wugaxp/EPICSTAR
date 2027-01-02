! q2d_wfc_mod.f90
!
! Native Fortran wavefunction Q2D dipolar EPI builder.
!
! Reads QE prefix.save/data-file-schema.xml, wfc*.dat and a QE/EPIC dyn1.xml,
! performs the real-space FFT of the selected bands, evaluates the
! atom-resolved M_{kappa mn}(k,Q) and S_{kappa mn}(k,Q) overlaps, constructs
! the Q2D dipolar vertex and writes the periodic q-grid |g(k,q)|^2 table in
! the format consumed by q2d_keldysh_mod.f90.  No Python wavefunction table
! is required.
!
! The FFT uses Intel MKL DFTI when __DFTI is defined (the local dm-qe build
! does).  The module intentionally has no QE module dependency.
module q2d_wfc_mod
#ifdef __DFTI
  use mkl_dfti, only : DFTI_DESCRIPTOR, DftiCreateDescriptor, &
       DftiSetValue, DftiCommitDescriptor, DftiComputeBackward, &
       DftiFreeDescriptor, DFTI_DOUBLE, DFTI_COMPLEX, DFTI_BACKWARD_SCALE
#endif
  implicit none
  private
  public :: q2d_build_ms_table_direct

  integer, parameter :: dp = kind(1.0d0)
  real(dp), parameter :: pi = 3.14159265358979323846_dp
  real(dp), parameter :: two_pi = 2.0_dp * pi
  real(dp), parameter :: bohr_ang = 0.52917720859_dp
  real(dp), parameter :: hartree_ev = 27.211386245988_dp
  real(dp), parameter :: cm1_hartree = 4.5563352529120e-6_dp
  real(dp), parameter :: mass_amu_me = 1822.888486209_dp

#ifdef __DFTI
  type(DFTI_DESCRIPTOR), pointer, save :: q2d_fft_desc => null()
  integer, save :: q2d_fft_n1 = 0, q2d_fft_n2 = 0, q2d_fft_n3 = 0
#endif

contains

  subroutine q2d_build_ms_table_direct(config_file, table_file, ierr)
    character(len=*), intent(in) :: config_file, table_file
    integer, intent(out) :: ierr

    character(len=512) :: save_dir, dyn_file
    integer :: nq1, nq2, band_min, band_max, gmax, nmodes, nk, nbsel, nq
    integer :: nr1, nr2, nr3, nat, ngrid, nstate, npol
    real(dp) :: temp, sigma, area, height
    real(dp) :: cell(3,3), B(3,3), invB(3,3), nhat(3), alpha(3,3)
    real(dp) :: alat, eps(3,3), alpha_slab
    real(dp) :: positions(3,400), masses(400), z_atoms(400), taus(3,400)
    real(dp) :: freqs(2000), omega_bohr(2000)
    real(dp), allocatable :: zstar(:,:,:)
    complex(dp), allocatable :: modes(:,:,:)
    real(dp), allocatable :: kfrac(:,:), e_sel(:,:), qfrac(:,:)
    real(dp), allocatable :: g2(:,:,:,:), zgrid(:)
    complex(dp), allocatable :: phase(:)
    real(dp), allocatable :: decM(:,:), decS(:,:)
    complex(dp), allocatable :: psi(:,:,:,:,:), val(:,:,:)
    complex(dp), allocatable :: M(:), S(:)
    integer, allocatable :: kq_map(:,:), wfc_file(:)
    integer :: nwf, iw, ik, ib, iq, iq1, iq2, im, jk, j, i
    integer :: npol_i_tmp, nbnd_tmp
    logical :: gamma_only_tmp
    integer :: i1, i2, i3, iq_g1, iq_g2, ng1
    real(dp) :: qfrac_v(2), qvec(3), qraw(3), qmag, Q(3), qhat(3)
    real(dp) :: hp, denom, qmax, dist, tol
    real(dp) :: a1(3), a2(3), a3(3), rvec(3), zval, dz, decay, sgn
    integer :: u_out, ios
    character(len=512) :: wfc_path, msg
    logical :: gamma_only
    real(dp) :: xk_wfc(3), xkfrac(3)

    ierr = 0
    call read_q2d_config(trim(config_file), save_dir, dyn_file, nq1, nq2, &
         band_min, band_max, gmax, temp, sigma, qmax, ierr)
    if (ierr /= 0) then
      write(0,'("q2d direct config error, ierr=",i0)') ierr
      return
    end if
    if (nq1 < 1 .or. nq2 < 1 .or. band_min < 1 .or. band_max < band_min) then
      ierr = 10
      return
    end if

    call parse_dyn_xml(trim(dyn_file), alat, nat, positions, masses, &
         eps, zstar, freqs, modes, nmodes, ierr)
    if (ierr /= 0) then
      write(0,'("q2d direct: parse dyn XML failed, ierr=",i0)') ierr
      return
    end if
    if (nat <= 0 .or. nmodes <= 0 .or. nat > 400 .or. nmodes > 2000) then
      ierr = 11
      return
    end if

    call parse_save_xml(trim(save_dir), cell, nr1, nr2, nr3, &
         band_min, band_max, kfrac, e_sel, nk, ierr)
    if (ierr /= 0) then
      write(0,'("q2d direct: parse save XML failed, ierr=",i0)') ierr
      return
    end if
    nbsel = band_max - band_min + 1
    ngrid = nr1 * nr2 * nr3
    a1 = cell(1,:); a2 = cell(2,:); a3 = cell(3,:)

    call reciprocal_and_inverse(cell, B, invB)
    call slab_alpha2d(cell, eps, area, height, nhat, alpha, ierr)
    if (ierr /= 0) return
    do j = 1, nat
      taus(:,j) = positions(:,j)
      z_atoms(j) = modulo(dot_product(positions(:,j), nhat), height)
    end do
    do im = 1, nmodes
      omega_bohr(im) = freqs(im) * cm1_hartree
    end do

    ! Locate one QE wfc file per XML k point.  QE can contain extra duplicate
    ! wfc files (e.g. spinor duplicates), so keep the first match.
    allocate(wfc_file(nk))
    wfc_file = -1
    nwf = 0
    npol = 0
    iw = 0
    do
      iw = iw + 1
      call wfc_path_for(trim(save_dir), iw, wfc_path)
      inquire(file=trim(wfc_path), exist=gamma_only)
      if (.not. gamma_only) exit
      call read_wfc_header(trim(wfc_path), xk_wfc, npol_i_tmp, nbnd_tmp, &
           gamma_only_tmp, ierr)
      if (ierr /= 0) then
        write(0,'("q2d direct: bad wfc header ",a)') trim(wfc_path)
        return
      end if
      if (gamma_only_tmp) then
        ierr = 12
        write(0,'("q2d direct: gamma-only wfc storage is not supported")')
        return
      end if
      if (npol == 0) then
        npol = npol_i_tmp
      else if (npol /= npol_i_tmp) then
        ierr = 13
        write(0,'("q2d direct: inconsistent npol across wfc files")')
        return
      end if
      call row_mat_mul(xk_wfc, invB, xkfrac)
      call find_k_index(kfrac, nk, xkfrac, ik, dist)
      if (dist > 2.0e-3_dp) then
        ierr = 14
        write(0,'("q2d direct: wfc k point not found in XML, dist=",es12.4)') dist
        return
      end if
      if (wfc_file(ik) < 0) then
        wfc_file(ik) = iw
        nwf = nwf + 1
      end if
      if (nwf == nk) then
        ! A duplicate may still follow; it is harmless because we stop here.
        exit
      end if
      if (iw > 100000) then
        ierr = 15
        return
      end if
    end do
    if (nwf /= nk) then
      ierr = 16
      write(0,'("q2d direct: only ",i0," of ",i0," k points have wfc files")') nwf, nk
      return
    end if
    if (npol < 1 .or. npol > 2) then
      ierr = 17
      write(0,'("q2d direct: unsupported npol=",i0)') npol
      return
    end if

    nstate = nk * nbsel
    allocate(psi(nr1, nr2, nr3, npol, nstate))
    psi = cmplx(0.0_dp, 0.0_dp, dp)
    allocate(zgrid(ngrid), phase(ngrid), decM(ngrid, nat), &
         decS(ngrid, nat), M(nat), S(nat))
    ! z coordinate on the FFT grid (Bohr)
    i = 0
    do i3 = 1, nr3
      do i2 = 1, nr2
        do i1 = 1, nr1
          i = i + 1
          rvec = ((i1-1)/dble(nr1))*a1 + ((i2-1)/dble(nr2))*a2 + &
               ((i3-1)/dble(nr3))*a3
          zgrid(i) = dot_product(rvec, nhat)
        end do
      end do
    end do

    ! Read wavefunctions and perform the FFT for every k and selected band.
    do ik = 1, nk
      call wfc_path_for(trim(save_dir), wfc_file(ik), wfc_path)
      do ib = 1, nbsel
        call read_wfc_band_to_rspace(trim(wfc_path), band_min + ib - 1, &
             nr1, nr2, nr3, npol, &
             psi(:,:,:,:,(ik-1)*nbsel + ib), ierr)
        if (ierr /= 0) then
          write(0,'("q2d direct: failed reading ",a," band ",i0)') &
               trim(wfc_path), band_min + ib - 1
          return
        end if
      end do
    end do

    ! q rows in the same order as scripts/q2d_dipolar.py.
    nq = nq1 * nq2 - 1
    if (nq < 1) then
      ierr = 18
      return
    end if
    allocate(qfrac(2, nq), kq_map(nq, nk), val(nmodes, nk, nbsel), &
         g2(nk, nbsel, nq, nmodes))
    qfrac = 0.0_dp
    kq_map = 0
    iq = 0
    do iq1 = 0, nq1 - 1
      do iq2 = 0, nq2 - 1
        if (iq1 == 0 .and. iq2 == 0) cycle
        iq = iq + 1
        qfrac(1, iq) = dble(iq1) / dble(nq1)
        qfrac(2, iq) = dble(iq2) / dble(nq2)
      end do
    end do
    tol = max(0.05_dp, 2.0_dp / dble(max(nq1, nq2)))
    do iq = 1, nq
      do ik = 1, nk
        qfrac_v = (/ kfrac(1, ik) + qfrac(1, iq), &
                     kfrac(2, ik) + qfrac(2, iq) /)
        call find_k_index(kfrac, nk, (/ qfrac_v(1), qfrac_v(2), &
             kfrac(3, ik) /), jk, dist)
        if (dist > tol) then
          ierr = 19
          write(0,'("q2d direct: k+q missing, iq=",i0," ik=",i0," dist=",es12.4)') &
               iq, ik, dist
          return
        end if
        kq_map(iq, ik) = jk
      end do
    end do

    g2 = 0.0_dp
    do iq = 1, nq
      qvec = qfrac(1, iq) * B(1,:) + qfrac(2, iq) * B(2,:)
      val = cmplx(0.0_dp, 0.0_dp, dp)
      ng1 = max(0, gmax)
      do iq_g1 = -ng1, ng1
        do iq_g2 = -ng1, ng1
          Q = qvec + dble(iq_g1) * B(1,:) + dble(iq_g2) * B(2,:)
          Q = Q - nhat * dot_product(Q, nhat)
          qmag = sqrt(max(0.0_dp, dot_product(Q, Q)))
          if (qmag <= 1.0e-14_dp) cycle
          if (qmax > 0.0_dp .and. qmag > qmax) cycle
          call prepare_q_weights(nr1, nr2, nr3, a1, a2, a3, Q, nhat, &
               zgrid, z_atoms, nat, phase, decM, decS)
          do ik = 1, nk
            jk = kq_map(iq, ik)
            do ib = 1, nbsel
              call ms_overlaps(psi(:,:,:,:,(jk-1)*nbsel + ib), &
                   psi(:,:,:,:,(ik-1)*nbsel + ib), nr1, nr2, nr3, npol, &
                   phase, decM, decS, nat, ngrid, M, S)
              do im = 1, nmodes
                if (freqs(im) <= 0.0_dp) cycle
                val(im, ik, ib) = val(im, ik, ib) + q2d_vertex_from_ms( &
                     M, S, Q, nhat, alpha, area, zstar, modes(:, :, im), &
                     masses, nat, omega_bohr(im), positions)
              end do
            end do
          end do
        end do
      end do
      do im = 1, nmodes
        do ib = 1, nbsel
          do ik = 1, nk
            g2(ik, ib, iq, im) = abs(val(im, ik, ib))**2 * hartree_ev**2
          end do
        end do
      end do
    end do

    ! Write the q2d ms table (same text format as the Python exporter).
    open(newunit=u_out, file=trim(table_file), status='replace', &
         form='formatted', iostat=ios)
    if (ios /= 0) then
      ierr = 20
      return
    end if
    write(u_out,'(a)') '# EPIC STAR q2d ms table v1'
    write(u_out,'(4i10)') nk, nbsel, nq, nmodes
    write(u_out,'(2es18.10)') temp, sigma
    write(u_out,'(es20.12)') area
    do i = 1, 3
      write(u_out,*) (alpha(i,j), j=1,3)
    end do
    do ik = 1, nk
      write(u_out,*) kfrac(1,ik), kfrac(2,ik), &
           (e_sel(ib,ik), ib=1,nbsel)
    end do
    do iq = 1, nq
      write(u_out,*) qfrac(1,iq), qfrac(2,iq), &
           (kq_map(iq,ik), ik=1,nk)
    end do
    write(u_out,*) (freqs(im), im=1,nmodes)
    do iq = 1, nq
      do im = 1, nmodes
        do ik = 1, nk
          write(u_out,*) (g2(ik,ib,iq,im), ib=1,nbsel)
        end do
      end do
    end do
    close(u_out)
    write(6,'("Fortran Q2D M/S table written: ",a," nk=",i0," nbnd=",i0, &
         & " nq=",i0," nmodes=",i0)') trim(table_file), nk, nbsel, nq, nmodes
    write(6,'("Fortran Q2D max |g|^2 (eV^2) = ",es14.6)') maxval(g2)
    write(6,'("Fortran Q2D area (bohr^2) = ",f14.8," height = ",f14.8)') &
         area, height

    deallocate(psi, zgrid, phase, decM, decS, M, S, qfrac, kq_map, &
         val, g2, zstar, modes, kfrac, e_sel, wfc_file)
#ifdef __DFTI
    if (associated(q2d_fft_desc)) then
      ios = DftiFreeDescriptor(q2d_fft_desc)
      nullify(q2d_fft_desc)
      q2d_fft_n1 = 0; q2d_fft_n2 = 0; q2d_fft_n3 = 0
    end if
#endif
    return
  end subroutine q2d_build_ms_table_direct

  !-----------------------------------------------------------------------
  ! Direct config parser (key = value)
  !-----------------------------------------------------------------------
  subroutine read_q2d_config(fname, save_dir, dyn_file, nq1, nq2, &
       band_min, band_max, gmax, temp, sigma, qmax, ierr)
    character(len=*), intent(in) :: fname
    character(len=*), intent(out) :: save_dir, dyn_file
    integer, intent(out) :: nq1, nq2, band_min, band_max, gmax, ierr
    real(dp), intent(out) :: temp, sigma, qmax
    integer :: u, ios, eqpos, i, n
    character(len=1024) :: line, key, val
    logical :: got_save, got_dyn, got_q, got_band

    save_dir = ' '
    dyn_file = ' '
    nq1 = 0; nq2 = 0
    band_min = 0; band_max = 0
    gmax = 0
    temp = 300.0_dp
    sigma = 0.01_dp
    qmax = 0.0_dp
    got_save = .false.; got_dyn = .false.; got_q = .false.; got_band = .false.
    ierr = 0
    open(newunit=u, file=trim(fname), status='old', form='formatted', iostat=ios)
    if (ios /= 0) then
      ierr = 1
      return
    end if
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      i = index(line, '#')
      if (i > 1) line = line(1:i-1)
      if (i == 1) cycle
      line = adjustl(trim(line))
      if (len_trim(line) == 0) cycle
      eqpos = index(line, '=')
      if (eqpos <= 1) cycle
      key = lower_trim(adjustl(trim(line(1:eqpos-1))))
      val = adjustl(trim(strip_quotes(line(eqpos+1:))))
      select case (trim(key))
      case ('save', 'save_dir', 'save_directory')
        save_dir = val
        got_save = .true.
      case ('dyn', 'dyn_file', 'dyn_xml', 'dynxml')
        dyn_file = val
        got_dyn = .true.
      case ('q_mesh', 'qmesh', 'q')
        read(val, *, iostat=ios) nq1, nq2
        if (ios /= 0) then
          ierr = 2
          return
        end if
        got_q = .true.
      case ('bands', 'band_range')
        read(val, *, iostat=ios) band_min, band_max
        if (ios /= 0) then
          ierr = 3
          return
        end if
        got_band = .true.
      case ('band_min')
        read(val, *, iostat=ios) band_min
        if (ios /= 0) then
          ierr = 3
          return
        end if
        if (.not. got_band) band_max = band_min
      case ('band_max')
        read(val, *, iostat=ios) band_max
        if (ios /= 0) then
          ierr = 3
          return
        end if
        got_band = .true.
      case ('gmax', 'g_max')
        read(val, *, iostat=ios) gmax
        if (ios /= 0) then
          ierr = 4
          return
        end if
      case ('temperature', 'temp')
        read(val, *, iostat=ios) temp
        if (ios /= 0) then
          ierr = 5
          return
        end if
      case ('sigma_ev', 'sigma', 'broadening_ev')
        read(val, *, iostat=ios) sigma
        if (ios /= 0) then
          ierr = 6
          return
        end if
      case ('qmax', 'q_max')
        read(val, *, iostat=ios) qmax
        if (ios /= 0) then
          ierr = 7
          return
        end if
      case default
        cycle
      end select
    end do
    close(u)
    if (.not. (got_save .and. got_dyn .and. got_q .and. got_band)) ierr = 8
    if (len_trim(save_dir) == 0 .or. len_trim(dyn_file) == 0) ierr = 8
    if (temp <= 0.0_dp .or. sigma <= 0.0_dp) ierr = 9
  end subroutine read_q2d_config

  !-----------------------------------------------------------------------
  ! XML helpers
  !-----------------------------------------------------------------------
  subroutine read_file_text(fname, text, ierr)
    character(len=*), intent(in) :: fname
    character(len=:), allocatable, intent(out) :: text
    integer, intent(out) :: ierr
    integer :: u, ios
    integer(kind=8) :: nbytes
    ierr = 0
    inquire(file=trim(fname), size=nbytes, iostat=ios)
    if (ios /= 0 .or. nbytes <= 0) then
      ierr = 1
      allocate(character(len=0) :: text)
      return
    end if
    allocate(character(len=nbytes) :: text)
    open(newunit=u, file=trim(fname), access='stream', form='unformatted', &
         status='old', action='read', iostat=ios)
    if (ios /= 0) then
      ierr = 2
      deallocate(text)
      return
    end if
    read(u, iostat=ios) text
    close(u)
    if (ios /= 0) then
      ierr = 3
      deallocate(text)
    end if
  end subroutine read_file_text

  subroutine find_block(text, tag, from, bstart, bend, cstart, cend, found)
    character(len=*), intent(in) :: text, tag
    integer, intent(in) :: from
    integer, intent(out) :: bstart, bend, cstart, cend
    logical, intent(out) :: found
    integer :: p, q, search_start, tlen, gt, cl
    character(len=1) :: ch
    found = .false.
    bstart = 0; bend = 0; cstart = 0; cend = 0
    tlen = len_trim(tag)
    if (tlen <= 0 .or. from > len(text)) return
    search_start = from
    do
      p = index(text(search_start:), '<'//trim(tag))
      if (p <= 0) return
      p = search_start + p - 1
      q = p + 1 + tlen
      if (q <= len(text)) then
        ch = text(q:q)
        if (ch == '>' .or. ch == ' ' .or. ch == char(9) .or. &
            ch == char(10) .or. ch == char(13) .or. ch == '/') exit
      end if
      search_start = p + 1
    end do
    bstart = p
    gt = index(text(p:), '>')
    if (gt <= 0) return
    gt = p + gt - 1
    if (gt > p .and. text(gt-1:gt-1) == '/') then
      bend = gt
      cstart = gt + 1
      cend = gt
      found = .true.
      return
    end if
    cl = index(text(gt+1:), '</'//trim(tag)//'>')
    if (cl <= 0) return
    cl = gt + cl
    cstart = gt + 1
    cend = cl - 1
    bend = cl + tlen + 2
    found = .true.
  end subroutine find_block

  subroutine extract_tag_text(text, tag, val, found)
    character(len=*), intent(in) :: text, tag
    character(len=*), intent(out) :: val
    logical, intent(out) :: found
    integer :: bs, be, cs, ce
    val = ' '
    call find_block(text, tag, 1, bs, be, cs, ce, found)
    if (.not. found) return
    if (ce >= cs) then
      val = text(cs:ce)
    else
      val = ' '
    end if
    val = adjustl(trim(val))
  end subroutine extract_tag_text

  subroutine get_attr(tagtext, name, val, found)
    character(len=*), intent(in) :: tagtext, name
    character(len=*), intent(out) :: val
    logical, intent(out) :: found
    integer :: p, q, nlen, i, k
    character(len=1) :: ch, quote
    found = .false.
    val = ' '
    nlen = len_trim(name)
    p = 1
    do
      q = index(tagtext(p:), trim(name))
      if (q <= 0) return
      q = p + q - 1
      if (q > 1) then
        ch = tagtext(q-1:q-1)
        if (.not. (ch == ' ' .or. ch == char(9) .or. ch == char(10) .or. &
             ch == char(13))) then
          p = q + nlen
          cycle
        end if
      end if
      k = q + nlen
      do while (k <= len(tagtext) .and. (tagtext(k:k) == ' ' .or. &
           tagtext(k:k) == char(9)))
        k = k + 1
      end do
      if (k > len(tagtext)) return
      if (tagtext(k:k) /= '=') then
        p = q + nlen
        cycle
      end if
      k = k + 1
      do while (k <= len(tagtext) .and. (tagtext(k:k) == ' ' .or. &
           tagtext(k:k) == char(9)))
        k = k + 1
      end do
      if (k > len(tagtext)) return
      quote = tagtext(k:k)
      if (quote /= '"' .and. quote /= "'") then
        p = q + nlen
        cycle
      end if
      k = k + 1
      i = index(tagtext(k:), quote)
      if (i <= 0) return
      i = k + i - 2
      val = tagtext(k:i)
      val = adjustl(trim(val))
      found = .true.
      return
    end do
  end subroutine get_attr

  subroutine parse_real_string(s, vals, n, maxn, ierr)
    character(len=*), intent(in) :: s
    real(dp), intent(out) :: vals(maxn)
    integer, intent(out) :: n, ierr
    integer, intent(in) :: maxn
    integer :: i, j, m
    character(len=1) :: ch
    character(len=128) :: tok
    real(dp) :: x
    n = 0
    i = 1
    ierr = 0
    if (maxn <= 0) return
    do while (i <= len(s))
      if (i < 1) i = 1
      if (i > len(s)) exit
      ch = s(i:i)
      if (is_number_start(s, i)) then
        j = i
        do while (j <= len(s))
          ch = s(j:j)
          if ((ch >= '0' .and. ch <= '9') .or. ch == '.' .or. &
               ch == '+' .or. ch == '-' .or. ch == 'e' .or. ch == 'E' .or. &
               ch == 'd' .or. ch == 'D') then
            j = j + 1
          else
            exit
          end if
        end do
        m = min(128, j - i)
        tok = ' '
        tok(1:m) = s(i:i+m-1)
        read(tok, *, iostat=ierr) x
        if (ierr /= 0) then
          ierr = 2
          return
        end if
        n = n + 1
        if (n > maxn) then
          ierr = 1
          return
        end if
        vals(n) = x
        i = j
      else
        i = i + 1
      end if
    end do
  end subroutine parse_real_string

  logical function is_number_start(s, i)
    character(len=*), intent(in) :: s
    integer, intent(in) :: i
    character(len=1) :: ch, nxt
    is_number_start = .false.
    if (i < 1 .or. i > len(s)) return
    ch = s(i:i)
    if ((ch >= '0' .and. ch <= '9') .or. ch == '.') then
      is_number_start = .true.
      return
    end if
    if ((ch == '+' .or. ch == '-') .and. i < len(s)) then
      nxt = s(i+1:i+1)
      if ((nxt >= '0' .and. nxt <= '9') .or. nxt == '.') then
        is_number_start = .true.
      end if
    end if
  end function is_number_start

  subroutine parse_attr_int(block, attr, ival, ierr)
    character(len=*), intent(in) :: block, attr
    integer, intent(out) :: ival, ierr
    character(len=256) :: val
    logical :: ok
    call get_attr(block, attr, val, ok)
    if (.not. ok) then
      ierr = 1
      return
    end if
    read(val, *, iostat=ierr) ival
  end subroutine parse_attr_int

  subroutine parse_attr_real(block, attr, rval, ierr)
    character(len=*), intent(in) :: block, attr
    real(dp), intent(out) :: rval
    integer, intent(out) :: ierr
    character(len=256) :: val
    logical :: ok
    call get_attr(block, attr, val, ok)
    if (.not. ok) then
      ierr = 1
      return
    end if
    read(val, *, iostat=ierr) rval
  end subroutine parse_attr_real

  !-----------------------------------------------------------------------
  ! Save XML parser
  !-----------------------------------------------------------------------
  subroutine parse_save_xml(save_dir, cell, nr1, nr2, nr3, band_min, &
       band_max, kfrac, e_sel, nk, ierr)
    character(len=*), intent(in) :: save_dir
    real(dp), intent(out) :: cell(3,3)
    real(dp), allocatable, intent(out) :: kfrac(:,:), e_sel(:,:)
    integer, intent(out) :: nr1, nr2, nr3, nk, ierr
    integer, intent(in) :: band_min, band_max
    character(len=:), allocatable :: text, ast, bs_block, fft_block, block
    integer :: bs, be, cs, ce, ios, i, n, nbnd, nbsel, kc
    real(dp) :: vals(5000), alat_save
    real(dp) :: rawk(3), kcart(3)
    character(len=8192) :: valc
    character(len=64) :: tagc
    logical :: ok
    real(dp) :: invB(3,3), B(3,3)

    ierr = 0
    call read_file_text(trim(save_dir)//'/data-file-schema.xml', text, ierr)
    if (ierr /= 0) return
    call find_block(text, 'atomic_structure', 1, bs, be, cs, ce, ok)
    if (.not. ok) then
      ierr = 2
      return
    end if
    ast = text(bs:be)
    call parse_attr_real(ast, 'alat', alat_save, ierr)
    if (ierr /= 0) return
    do i = 1, 3
      write(tagc, '(a,i0)') 'a', i
      call extract_tag_text(ast, trim(tagc), valc, ok)
      if (.not. ok) then
        ierr = 3
        return
      end if
      call parse_real_string(valc, vals, n, 3, ierr)
      if (ierr /= 0 .or. n < 3) then
        ierr = 4
        return
      end if
      cell(i,:) = vals(1:3)
    end do
    call find_block(text, 'fft_smooth', 1, bs, be, cs, ce, ok)
    if (.not. ok) then
      ierr = 5
      return
    end if
    fft_block = text(bs:be)
    call parse_attr_int(fft_block, 'nr1', nr1, ierr)
    call parse_attr_int(fft_block, 'nr2', nr2, ierr)
    call parse_attr_int(fft_block, 'nr3', nr3, ierr)
    if (ierr /= 0) return
    call find_block(text, 'band_structure', 1, bs, be, cs, ce, ok)
    if (.not. ok) then
      ierr = 6
      return
    end if
    bs_block = text(bs:be)
    call extract_tag_text(bs_block, 'nbnd', valc, ok)
    if (.not. ok) then
      ierr = 7
      return
    end if
    read(valc, *, iostat=ios) nbnd
    if (ios /= 0 .or. nbnd < band_max) then
      ierr = 8
      return
    end if
    call reciprocal_and_inverse(cell, B, invB)
    nbsel = band_max - band_min + 1
    ! Count ks_energies blocks first.
    nk = 0
    i = 1
    do
      call find_block(bs_block, 'ks_energies', i, bs, be, cs, ce, ok)
      if (.not. ok) exit
      nk = nk + 1
      i = be + 1
    end do
    if (nk <= 0) then
      ierr = 9
      return
    end if
    if (allocated(kfrac)) deallocate(kfrac)
    if (allocated(e_sel)) deallocate(e_sel)
    allocate(kfrac(3, nk), e_sel(nbsel, nk))
    kfrac = 0.0_dp; e_sel = 0.0_dp
    i = 1
    kc = 0
    do
      call find_block(bs_block, 'ks_energies', i, bs, be, cs, ce, ok)
      if (.not. ok) exit
      block = bs_block(cs:ce)
      call extract_tag_text(block, 'k_point', valc, ok)
      if (.not. ok) then
        ierr = 10
        return
      end if
      call parse_real_string(valc, vals, n, 3, ierr)
      if (ierr /= 0 .or. n < 3) then
        ierr = 11
        return
      end if
      rawk = vals(1:3)
      kcart = rawk * (two_pi / alat_save)
      call row_mat_mul(kcart, invB, kfrac(:, kc+1))
      call extract_tag_text(block, 'eigenvalues', valc, ok)
      if (.not. ok) then
        ierr = 12
        return
      end if
      call parse_real_string(valc, vals, n, 5000, ierr)
      if (ierr /= 0 .or. n < nbnd) then
        ierr = 13
        return
      end if
      kc = kc + 1
      e_sel(:, kc) = vals(band_min:band_max) * hartree_ev
      i = be + 1
    end do
    nk = kc
    deallocate(text)
  end subroutine parse_save_xml

  !-----------------------------------------------------------------------
  ! dyn XML parser
  !-----------------------------------------------------------------------
  subroutine parse_dyn_xml(fname, alat, nat, positions, masses, eps, &
       zstar, freqs, modes, nmodes, ierr)
    character(len=*), intent(in) :: fname
    real(dp), intent(out) :: alat, positions(:,:), masses(:), eps(3,3)
    real(dp), allocatable, intent(out) :: zstar(:,:,:)
    real(dp), intent(out) :: freqs(:)
    complex(dp), allocatable, intent(out) :: modes(:,:,:)
    integer, intent(out) :: nat, nmodes, ierr
    character(len=:), allocatable :: text, geom, block, val
    integer :: bs, be, cs, ce, ios, i, j, it, ia, n, ncomp
    integer :: ntype
    real(dp) :: vals(10000), valr
    character(len=4096) :: valc
    character(len=128) :: spec, type_names(32)
    real(dp) :: type_masses(32)
    logical :: ok
    logical :: has_type(32)
    integer :: ia_mode, im, mlen
    character(len=64) :: tag

    ierr = 0
    call read_file_text(trim(fname), text, ierr)
    if (ierr /= 0) return
    call find_block(text, 'GEOMETRY_INFO', 1, bs, be, cs, ce, ok)
    if (.not. ok) then
      ierr = 2
      return
    end if
    geom = text(bs:be)
    call extract_tag_text(geom, 'NUMBER_OF_ATOMS', valc, ok)
    if (.not. ok) then
      ierr = 3
      return
    end if
    read(valc, *, iostat=ios) nat
    if (ios /= 0 .or. nat <= 0) then
      ierr = 4
      return
    end if
    call extract_tag_text(geom, 'CELL_DIMENSIONS', valc, ok)
    if (.not. ok) then
      ierr = 5
      return
    end if
    call parse_real_string(valc, vals, n, 20, ierr)
    if (ierr /= 0 .or. n < 1) then
      ierr = 6
      return
    end if
    alat = vals(1)
    ! Type names and masses.
    type_names = ' '
    type_masses = 1.0_dp
    has_type = .false.
    do it = 1, 30
      write(tag, '(a,i0)') 'TYPE_NAME.', it
      call extract_tag_text(geom, trim(tag), valc, ok)
      if (ok) then
        type_names(it) = trim(valc)
        has_type(it) = .true.
      end if
      write(tag, '(a,i0)') 'MASS.', it
      call extract_tag_text(geom, trim(tag), valc, ok)
      if (ok) then
        read(valc, *, iostat=ios) type_masses(it)
        if (ios /= 0) type_masses(it) = 1.0_dp
      end if
    end do
    ! Positions, species and masses.
    do ia = 1, nat
      write(tag, '(a,i0)') 'ATOM.', ia
      call find_block(geom, trim(tag), 1, bs, be, cs, ce, ok)
      if (.not. ok) then
        ierr = 7
        return
      end if
      block = geom(bs:be)
      call get_attr(block, 'SPECIES', spec, ok)
      call get_attr(block, 'TAU', valc, ok)
      if (.not. ok) then
        ierr = 8
        return
      end if
      call parse_real_string(valc, vals, n, 3, ierr)
      if (ierr /= 0 .or. n < 3) then
        ierr = 9
        return
      end if
      positions(:, ia) = vals(1:3) * alat
      masses(ia) = type_masses(1)
      do it = 1, 30
        if (has_type(it) .and. trim(type_names(it)) == trim(spec)) then
          masses(ia) = type_masses(it)
          exit
        end if
      end do
    end do
    ! Dielectric tensor.
    call extract_tag_text(text, 'EPSILON', valc, ok)
    if (.not. ok) then
      ierr = 10
      return
    end if
    call parse_real_string(valc, vals, n, 9, ierr)
    if (ierr /= 0 .or. n < 9) then
      ierr = 11
      return
    end if
    do i = 1, 3
      do j = 1, 3
        eps(i,j) = vals((i-1)*3 + j)
      end do
    end do
    allocate(zstar(3,3,nat))
    zstar = 0.0_dp
    do ia = 1, nat
      write(tag, '(a,i0)') 'Z_AT_.', ia
      call extract_tag_text(text, trim(tag), valc, ok)
      if (ok) then
        call parse_real_string(valc, vals, n, 9, ierr)
        if (ierr /= 0 .or. n < 9) then
          ierr = 12
          return
        end if
        do i = 1, 3
          do j = 1, 3
            zstar(i,j,ia) = vals((i-1)*3 + j)
          end do
        end do
      end if
    end do
    ! Frequencies and modes.
    nmodes = 0
    do im = 1, 4 * nat
      write(tag, '(a,i0)') 'OMEGA.', im
      call find_block(text, trim(tag), 1, bs, be, cs, ce, ok)
      if (.not. ok) exit
      block = text(bs:be)
      val = text(cs:ce)
      call parse_real_string(val, vals, n, 10, ierr)
      if (ierr /= 0 .or. n < 2) then
        ierr = 13
        return
      end if
      freqs(im) = vals(2)
      write(tag, '(a,i0)') 'DISPLACEMENT.', im
      call find_block(text, trim(tag), 1, bs, be, cs, ce, ok)
      if (.not. ok) then
        ierr = 14
        return
      end if
      val = text(cs:ce)
      call parse_real_string(val, vals, n, 6 * nat, ierr)
      if (ierr /= 0 .or. n < 6 * nat) then
        ierr = 15
        return
      end if
      nmodes = im
    end do
    if (nmodes <= 0) then
      ierr = 16
      return
    end if
    allocate(modes(3, nat, nmodes))
    modes = cmplx(0.0_dp, 0.0_dp, dp)
    do im = 1, nmodes
      write(tag, '(a,i0)') 'DISPLACEMENT.', im
      call find_block(text, trim(tag), 1, bs, be, cs, ce, ok)
      val = text(cs:ce)
      call parse_real_string(val, vals, n, 6 * nat, ierr)
      do ia = 1, nat
        do j = 1, 3
          ia_mode = (ia - 1) * 3 + j
          modes(j, ia, im) = cmplx(vals(2*ia_mode-1), vals(2*ia_mode), dp)
        end do
      end do
    end do
    deallocate(text, geom)
  end subroutine parse_dyn_xml

  !-----------------------------------------------------------------------
  ! Geometry / linear algebra helpers
  !-----------------------------------------------------------------------
  subroutine reciprocal_and_inverse(cell, B, invB)
    real(dp), intent(in) :: cell(3,3)
    real(dp), intent(out) :: B(3,3), invB(3,3)
    real(dp) :: invcell(3,3), det
    integer :: i, j, ierr
    call matinv3(cell, invcell, det, ierr)
    if (ierr /= 0) then
      B = 0.0_dp; invB = 0.0_dp
      return
    end if
    do i = 1, 3
      do j = 1, 3
        B(i,j) = two_pi * invcell(j,i)
      end do
    end do
    call matinv3(B, invB, det, ierr)
  end subroutine reciprocal_and_inverse

  subroutine matinv3(A, Ainv, det, ierr)
    real(dp), intent(in) :: A(3,3)
    real(dp), intent(out) :: Ainv(3,3), det
    integer, intent(out) :: ierr
    real(dp) :: cof(3,3)
    det = A(1,1)*(A(2,2)*A(3,3)-A(2,3)*A(3,2)) - &
          A(1,2)*(A(2,1)*A(3,3)-A(2,3)*A(3,1)) + &
          A(1,3)*(A(2,1)*A(3,2)-A(2,2)*A(3,1))
    ierr = 0
    if (abs(det) < 1.0e-20_dp) then
      ierr = 1
      Ainv = 0.0_dp
      return
    end if
    cof(1,1) = A(2,2)*A(3,3)-A(2,3)*A(3,2)
    cof(1,2) = -(A(2,1)*A(3,3)-A(2,3)*A(3,1))
    cof(1,3) = A(2,1)*A(3,2)-A(2,2)*A(3,1)
    cof(2,1) = -(A(1,2)*A(3,3)-A(1,3)*A(3,2))
    cof(2,2) = A(1,1)*A(3,3)-A(1,3)*A(3,1)
    cof(2,3) = -(A(1,1)*A(3,2)-A(1,2)*A(3,1))
    cof(3,1) = A(1,2)*A(2,3)-A(1,3)*A(2,2)
    cof(3,2) = -(A(1,1)*A(2,3)-A(1,3)*A(2,1))
    cof(3,3) = A(1,1)*A(2,2)-A(1,2)*A(2,1)
    Ainv = transpose(cof) / det
  end subroutine matinv3

  subroutine row_mat_mul(v, M, out)
    real(dp), intent(in) :: v(3), M(3,3)
    real(dp), intent(out) :: out(3)
    integer :: j
    do j = 1, 3
      out(j) = v(1)*M(1,j) + v(2)*M(2,j) + v(3)*M(3,j)
    end do
  end subroutine row_mat_mul

  subroutine slab_alpha2d(cell, eps, area, height, nhat, alpha, ierr)
    real(dp), intent(in) :: cell(3,3), eps(3,3)
    real(dp), intent(out) :: area, height, nhat(3), alpha(3,3)
    integer, intent(out) :: ierr
    real(dp) :: av(3), volume
    integer :: i, j, k, l
    ierr = 0
    av(1) = cell(2,2)*cell(3,3) - cell(2,3)*cell(3,2)
    av(2) = cell(2,3)*cell(3,1) - cell(2,1)*cell(3,3)
    av(3) = cell(2,1)*cell(3,2) - cell(2,2)*cell(3,1)
    ! Above is a2 x a3; Python uses a1 x a2.
    av(1) = cell(1,2)*cell(2,3) - cell(1,3)*cell(2,2)
    av(2) = cell(1,3)*cell(2,1) - cell(1,1)*cell(2,3)
    av(3) = cell(1,1)*cell(2,2) - cell(1,2)*cell(2,1)
    area = sqrt(dot_product(av, av))
    if (area <= 0.0_dp) then
      ierr = 1
      return
    end if
    nhat = av / area
    volume = abs(dot_product(av, cell(3,:)))
    height = volume / area
    ! alpha = height*(P eps P - P)/(4*pi), P=I-n n^T
    ! Explicit P eps P - P in full matrix form.
    do i = 1, 3
      do j = 1, 3
        alpha(i,j) = -(merit(i,j) - nhat(i)*nhat(j))
        do k = 1, 3
          do l = 1, 3
            alpha(i,j) = alpha(i,j) + &
                 (merit(i,k) - nhat(i)*nhat(k)) * eps(k,l) * &
                 (merit(l,j) - nhat(l)*nhat(j))
          end do
        end do
        alpha(i,j) = height * alpha(i,j) / (4.0_dp * pi)
      end do
    end do
  end subroutine slab_alpha2d

  real(dp) function merit(i, j)
    integer, intent(in) :: i, j
    merit = 0.0_dp
    if (i == j) merit = 1.0_dp
  end function merit

  !-----------------------------------------------------------------------
  ! QE wfc binary reader and FFT
  !-----------------------------------------------------------------------
  subroutine wfc_path_for(save_dir, iw, path)
    character(len=*), intent(in) :: save_dir
    integer, intent(in) :: iw
    character(len=*), intent(out) :: path
    character(len=64) :: num
    write(num, '(i0)') iw
    path = trim(save_dir)//'/wfc'//trim(num)//'.dat'
  end subroutine wfc_path_for

  subroutine read_wfc_header(path, xk, npol, nbnd, gamma_only, ierr)
    character(len=*), intent(in) :: path
    real(dp), intent(out) :: xk(3)
    integer, intent(out) :: npol, nbnd, ierr
    logical, intent(out) :: gamma_only
    integer :: u, ios
    integer(kind=4) :: n4, ik4, ispin4, gamma4
    integer(kind=4) :: ngw, igwx, npol4, nbnd4
    integer(kind=8) :: pos
    real(dp) :: scale
    integer(kind=4) :: btmp(9)
    real(dp) :: bt(9)
    ierr = 0
    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         status='old', action='read', iostat=ios)
    if (ios /= 0) then
      ierr = 1
      return
    end if
    pos = 1
    read(u, pos=pos, iostat=ios) n4
    if (ios /= 0 .or. n4 < 44) then
      close(u); ierr = 2; return
    end if
    read(u, pos=pos+4, iostat=ios) ik4, xk, ispin4, gamma4, scale
    if (ios /= 0) then
      close(u); ierr = 3; return
    end if
    gamma_only = (gamma4 /= 0)
    pos = pos + 8 + n4
    read(u, pos=pos, iostat=ios) n4
    read(u, pos=pos+4, iostat=ios) ngw, igwx, npol4, nbnd4
    if (ios /= 0) then
      close(u); ierr = 4; return
    end if
    npol = npol4
    nbnd = nbnd4
    close(u)
  end subroutine read_wfc_header

  subroutine read_wfc_band_to_rspace(path, band, nr1, nr2, nr3, npol, &
       psi_out, ierr)
    character(len=*), intent(in) :: path
    integer, intent(in) :: band, nr1, nr2, nr3, npol
    complex(dp), intent(out) :: psi_out(nr1, nr2, nr3, npol)
    integer, intent(out) :: ierr
    integer :: u, ios, ib, ispin
    integer(kind=4) :: n4, ik4, ispin4, gamma4, ngw, igwx, npol4, nbnd4
    integer(kind=4), allocatable :: mill(:,:)
    complex(dp), allocatable :: cbuf(:), f(:,:,:)
    real(dp) :: xk(3), scale, norm2, norm
    integer(kind=8) :: pos
    integer :: i1, i2, i3, ig, m
    real(dp) :: Ntot

    ierr = 0
    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         status='old', action='read', iostat=ios)
    if (ios /= 0) then
      ierr = 1
      return
    end if
    pos = 1
    read(u, pos=pos, iostat=ios) n4
    if (ios /= 0 .or. n4 < 44) then
      close(u); ierr = 2; return
    end if
    read(u, pos=pos+4, iostat=ios) ik4, xk, ispin4, gamma4, scale
    if (ios /= 0) then
      close(u); ierr = 3; return
    end if
    if (gamma4 /= 0) then
      close(u); ierr = 4; return
    end if
    pos = pos + 8 + n4
    read(u, pos=pos, iostat=ios) n4
    read(u, pos=pos+4, iostat=ios) ngw, igwx, npol4, nbnd4
    if (ios /= 0 .or. npol4 /= npol) then
      close(u); ierr = 5; return
    end if
    pos = pos + 8 + n4
    ! b matrix record
    read(u, pos=pos, iostat=ios) n4
    pos = pos + 8 + n4
    ! mill record: igwx triples of int32
    read(u, pos=pos, iostat=ios) n4
    if (ios /= 0 .or. n4 < 12 * igwx) then
      close(u); ierr = 6; return
    end if
    allocate(mill(3, igwx))
    read(u, pos=pos+4, iostat=ios) mill
    if (ios /= 0) then
      close(u); ierr = 7; return
    end if
    pos = pos + 8 + n4
    allocate(cbuf(npol * igwx), f(nr1, nr2, nr3))
    do ib = 1, int(nbnd4)
      read(u, pos=pos, iostat=ios) n4
      if (ios /= 0) then
        close(u); ierr = 8; return
      end if
      if (n4 /= 16 * npol * igwx) then
        close(u); ierr = 9; return
      end if
      if (ib == band) then
        read(u, pos=pos+4, iostat=ios) cbuf
        if (ios /= 0) then
          close(u); ierr = 10; return
        end if
        do ispin = 1, npol
          f = cmplx(0.0_dp, 0.0_dp, dp)
          do ig = 1, igwx
            i1 = modulo(mill(1, ig), nr1) + 1
            i2 = modulo(mill(2, ig), nr2) + 1
            i3 = modulo(mill(3, ig), nr3) + 1
            f(i1, i2, i3) = cbuf((ispin-1)*igwx + ig)
          end do
          call fft3d_backward(f, nr1, nr2, nr3, ierr)
          if (ierr /= 0) then
            close(u); return
          end if
          psi_out(:, :, :, ispin) = f
        end do
        exit
      else
        pos = pos + 8 + n4
      end if
    end do
    close(u)
    if (ib > int(nbnd4)) then
      ierr = 11
      return
    end if
    Ntot = dble(nr1) * dble(nr2) * dble(nr3)
    norm2 = 0.0_dp
    do ispin = 1, npol
      do i3 = 1, nr3
        do i2 = 1, nr2
          do i1 = 1, nr1
            norm2 = norm2 + abs(psi_out(i1, i2, i3, ispin))**2
          end do
        end do
      end do
    end do
    norm2 = norm2 / Ntot
    if (norm2 > 0.0_dp) then
      norm = sqrt(norm2)
      psi_out = psi_out / norm
    end if
    deallocate(cbuf, f, mill)
  end subroutine read_wfc_band_to_rspace

  subroutine fft3d_backward(f, nr1, nr2, nr3, ierr)
    complex(dp), intent(inout) :: f(nr1, nr2, nr3)
    integer, intent(in) :: nr1, nr2, nr3
    integer, intent(out) :: ierr
    integer :: status, dims(3), Ntot
    ierr = 0
#ifdef __DFTI
    if (.not. associated(q2d_fft_desc) .or. q2d_fft_n1 /= nr1 .or. &
         q2d_fft_n2 /= nr2 .or. q2d_fft_n3 /= nr3) then
      if (associated(q2d_fft_desc)) then
        status = DftiFreeDescriptor(q2d_fft_desc)
      end if
      dims = (/ nr1, nr2, nr3 /)
      status = DftiCreateDescriptor(q2d_fft_desc, DFTI_DOUBLE, &
           DFTI_COMPLEX, 3, dims)
      if (status /= 0) then
        ierr = 1
        return
      end if
      Ntot = nr1 * nr2 * nr3
      status = DftiSetValue(q2d_fft_desc, DFTI_BACKWARD_SCALE, &
           1.0_dp / sqrt(dble(Ntot)))
      if (status /= 0) then
        ierr = 2
        return
      end if
      status = DftiCommitDescriptor(q2d_fft_desc)
      if (status /= 0) then
        ierr = 3
        return
      end if
      q2d_fft_n1 = nr1; q2d_fft_n2 = nr2; q2d_fft_n3 = nr3
    end if
    status = DftiComputeBackward(q2d_fft_desc, f)
    if (status /= 0) ierr = 4
#else
    ierr = 99
#endif
  end subroutine fft3d_backward

  !-----------------------------------------------------------------------
  ! M/S overlaps and Q2D vertex
  !-----------------------------------------------------------------------
  subroutine prepare_q_weights(nr1, nr2, nr3, a1, a2, a3, Q, nhat, &
       zgrid, z_atoms, nat, phase, decayM, decayS)
    integer, intent(in) :: nr1, nr2, nr3, nat
    real(dp), intent(in) :: a1(3), a2(3), a3(3), Q(3), nhat(3)
    real(dp), intent(in) :: zgrid(:), z_atoms(:)
    complex(dp), intent(out) :: phase(:)
    real(dp), intent(out) :: decayM(:, :), decayS(:, :)
    integer :: i1, i2, i3, i, ia
    real(dp) :: rvec(3), arg, dz, decay, sgn
    i = 0
    do i3 = 1, nr3
      do i2 = 1, nr2
        do i1 = 1, nr1
          i = i + 1
          rvec = ((i1-1)/dble(nr1))*a1 + ((i2-1)/dble(nr2))*a2 + &
               ((i3-1)/dble(nr3))*a3
          arg = dot_product(Q, rvec)
          phase(i) = cmplx(cos(arg), sin(arg), dp)
          do ia = 1, nat
            dz = zgrid(i) - z_atoms(ia)
            decay = exp(-sqrt(max(0.0_dp, dot_product(Q,Q))) * abs(dz))
            if (abs(dz) <= 1.0e-12_dp) then
              sgn = 0.0_dp
            else if (dz > 0.0_dp) then
              sgn = 1.0_dp
            else
              sgn = -1.0_dp
            end if
            decayM(i, ia) = decay
            decayS(i, ia) = decay * sgn
          end do
        end do
      end do
    end do
  end subroutine prepare_q_weights

  subroutine ms_overlaps(psi_m, psi_n, nr1, nr2, nr3, npol, phase, &
       decayM, decayS, nat, ngrid, M, S)
    complex(dp), intent(in) :: psi_m(nr1, nr2, nr3, npol)
    complex(dp), intent(in) :: psi_n(nr1, nr2, nr3, npol)
    integer, intent(in) :: nr1, nr2, nr3, npol, nat, ngrid
    complex(dp), intent(in) :: phase(ngrid)
    real(dp), intent(in) :: decayM(ngrid, nat), decayS(ngrid, nat)
    complex(dp), intent(out) :: M(nat), S(nat)
    integer :: i1, i2, i3, ispin, ia, i
    complex(dp) :: rho, w
    M = cmplx(0.0_dp, 0.0_dp, dp)
    S = cmplx(0.0_dp, 0.0_dp, dp)
    i = 0
    do i3 = 1, nr3
      do i2 = 1, nr2
        do i1 = 1, nr1
          i = i + 1
          rho = cmplx(0.0_dp, 0.0_dp, dp)
          do ispin = 1, npol
            rho = rho + conjg(psi_m(i1, i2, i3, ispin)) * &
                 psi_n(i1, i2, i3, ispin)
          end do
          w = rho * phase(i)
          do ia = 1, nat
            M(ia) = M(ia) + w * decayM(i, ia)
            S(ia) = S(ia) + w * decayS(i, ia)
          end do
        end do
      end do
    end do
    M = M / dble(ngrid)
    S = S / dble(ngrid)
  end subroutine ms_overlaps

  function q2d_vertex_from_ms(M, S, Q, nhat, alpha, area, zstar, mode, &
       masses, nat, omega_bohr, tau) result(val)
    complex(dp), intent(in) :: M(nat), S(nat)
    real(dp), intent(in) :: Q(3), nhat(3), alpha(3,3), area
    real(dp), intent(in) :: zstar(3, 3, nat), masses(nat), omega_bohr
    real(dp), intent(in) :: tau(3, nat)
    complex(dp), intent(in) :: mode(3, nat)
    integer, intent(in) :: nat
    complex(dp) :: val, pref, efac, term, zeff(3), zin, zout
    real(dp) :: qmag, qhat(3), hp, denom, m_atom
    integer :: ia, i, j
    val = cmplx(0.0_dp, 0.0_dp, dp)
    qmag = sqrt(max(0.0_dp, dot_product(Q, Q)))
    if (qmag <= 0.0_dp) return
    qhat = Q / qmag
    hp = 0.0_dp
    do i = 1, 3
      do j = 1, 3
        hp = hp + qhat(i) * alpha(i, j) * qhat(j)
      end do
    end do
    denom = 1.0_dp + two_pi * hp * qmag
    pref = cmplx(0.0_dp, two_pi / area / denom, dp)
    do ia = 1, nat
      do j = 1, 3
        zeff(j) = cmplx(0.0_dp, 0.0_dp, dp)
        do i = 1, 3
          zeff(j) = zeff(j) + zstar(i, j, ia) * mode(i, ia)
        end do
      end do
      zin = cmplx(0.0_dp, 0.0_dp, dp)
      zout = cmplx(0.0_dp, 0.0_dp, dp)
      do i = 1, 3
        zin = zin + qhat(i) * zeff(i)
        zout = zout + nhat(i) * zeff(i)
      end do
      efac = exp(cmplx(0.0_dp, -dot_product(Q, tau(:, ia)), dp))
      term = zin * M(ia) + cmplx(0.0_dp, 1.0_dp, dp) * zout * S(ia)
      m_atom = max(masses(ia), 1.0_dp) * mass_amu_me
      val = val + efac * term / sqrt(2.0_dp * m_atom * omega_bohr)
    end do
    val = pref * val
  end function q2d_vertex_from_ms

  subroutine find_k_index(kfrac, nk, target, idx, dist)
    real(dp), intent(in) :: kfrac(3, nk), target(3)
    integer, intent(in) :: nk
    integer, intent(out) :: idx
    real(dp), intent(out) :: dist
    integer :: i
    real(dp) :: d(3), dd
    idx = 1
    dist = huge(1.0_dp)
    do i = 1, nk
      d = kfrac(:, i) - target
      d = d - nint(d)
      dd = sqrt(d(1)**2 + d(2)**2 + d(3)**2)
      if (dd < dist) then
        dist = dd
        idx = i
      end if
    end do
  end subroutine find_k_index

  pure function lower_trim(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: i, c
    out = s
    do i = 1, len(s)
      c = iachar(s(i:i))
      if (c >= iachar('A') .and. c <= iachar('Z')) then
        out(i:i) = achar(c + 32)
      end if
    end do
    out = adjustl(trim(out))
  end function lower_trim

  pure function strip_quotes(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: n
    out = adjustl(trim(s))
    n = len_trim(out)
    if (n >= 2) then
      if ((out(1:1) == '"' .and. out(n:n) == '"') .or. &
           (out(1:1) == "'" .and. out(n:n) == "'")) then
        out = out(2:n-1)
      end if
    end if
  end function strip_quotes

end module q2d_wfc_mod
