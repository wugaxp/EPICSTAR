  !============================================!
  !============================================!
  !! This code performs Boltzmann Transport
  !! Equation in single-mode and constant
  !! relaxation time approximations
  !! (SMRTA and CRTA)
  !! used for EPIC STAR
  !! Writen by Deng Tianqi
  !============================================!
  program tauepic

    integer, parameter  :: dp = kind(1.d0)
    real(dp), parameter :: zero           = 0.0_dp
    real(dp), parameter :: one           = 1.0_dp
    real(dp), parameter :: two           = 2.0_dp
    real(dp), parameter :: onethird      = one/3.0_dp
    real(dp), parameter :: eps8             = 1.0E-8_dp
    real(dp), parameter :: v2               = 1.196498266E+12 ! m^2.s^{-2}  velocity squared from R.a.u. to SI
    real(dp), parameter :: pi               = 3.14159265358979323846_DP 
    real(dp), parameter :: tpi              = two * pi
    real(dp), parameter :: fpi              = 4.0_DP * pi
    real(dp), parameter :: bohr_si          = 0.52917720859E-10_DP ! m
    real(dp), parameter :: k_boltzmann_si   = 1.3806504E-23_DP    ! J K^-1 
    real(dp), parameter :: c_si             = 2.99792458E+8_DP    ! m sec^-1
    real(dp), parameter :: munought_si      = fpi*1.0E-7_DP       ! N A^-2
    real(dp), parameter :: epsnought_si     = 1.0_DP / (munought_si * &
                                                         c_si**2) ! F m^-1
    real(dp), parameter :: h_planck_si      = 6.62606896E-34_DP   ! J s
    real(dp), parameter :: hartree_si       = 4.35974394E-18_DP   ! J
    real(dp), parameter :: electron_si      = 1.602176487E-19_DP  ! C  
    real(dp), parameter :: electronvolt_si  = 1.602176487E-19_DP  ! J  
    real(dp), parameter :: electronmass_si  = 9.10938215E-31_DP   ! kg

    real(dp), parameter :: au_sec           = h_planck_si/tpi/hartree_si
    real(dp), parameter :: au_ps            = au_sec * 1.0E+12_DP
    real(dp), parameter :: au_terahertz     = au_ps
    real(dp), parameter :: ry_to_thz        = 1.0_DP / au_terahertz / fpi
    real(dp), parameter :: ry_to_cmm1       = 1.E+10_DP * ry_to_thz / c_si
    real(dp), parameter :: autoev           = hartree_si / electronvolt_si
    real(dp), parameter :: rytoev           = autoev / 2.0_DP
    real(dp), parameter :: cmm1_to_ev       = rytoev / ry_to_cmm1
    real(dp), parameter :: invkb            = electronvolt_si / k_boltzmann_si   ! eV^{-1}.K inverse Boltzmann const.
    real(dp), parameter :: hbar             = h_planck_si / tpi /electronvolt_si ! eV.s      reduced Planck const.
    real(dp), parameter :: sigmae_si        = (electron_si*bohr_si/(au_sec*2))**2 / (hartree_si/2.0) ! (C.m)^2.s^{-2}.J^{-1} or S^{-1}.m^2.s^{-1} 
    real(dp), parameter :: e2ke             = electron_si **2 / fpi / epsnought_si ! e^2*k_e in J.m
    real(dp), parameter :: h2b2me           = hbar ** 2 * electronvolt_si * 0.5d0 / electronmass_si ! hbar^2/2/m_e in eV.m^2

    logical                                 :: crta, epic
    logical                                 :: lfroh,thomasfermi, impurity, fixed_imp, fixed_n, rm_lr
    integer                                 :: file_unit, file_unit2
    integer                                 :: io
    integer                                 :: i, j, ii, jj, nu          ! general counter
    integer                                 :: nd, u, v                  ! counter for cartesian
    integer                                 :: m                         ! counter for mu
    integer                                 :: dummyi
    integer                                 :: nlines, nmu
    integer                                 :: nwin, nmodes, nev, nec, ndev, ndec, ndemax, ndegrid
    integer                                 :: loc_ev, loc_ec
    integer                                 :: loc_min, loc_max
    integer, dimension(:), allocatable      :: dloc_wavg, en_bin, dloc_wfroh
    integer, dimension(:,:,:), allocatable  :: dloc_weavg_v, dloc_weavg_c
    character (len=100)                     :: prefix,frohname, dummyc
    character (len=50)                      :: outfmt
    character (len=50)                      :: epic_type
    real(dp)                                :: tmp, factor
    real(dp)                                :: gs, temp, temp1, temp2, invT, beta, volume
    real(dp)                                :: mu1, mu2, dmu, scissor
    real(dp)                                :: n_carrier, n_upper, n_lower
    real(dp)                                :: en_mu, en_mu2
    real(dp)                                :: covxy, covxy2, varxx, xbar, ybar, y2bar, slope, slope2,factor2
    real(dp)                                :: ev, dev, ec, dec, Eg, e_eff
    real(dp)                                :: enmin, enmax, de_dos
    real(dp)                                :: eps_r, n_imp !, c2pl
    real(dp), dimension(:),     allocatable :: en, dos, dos_u, dos_d
    real(dp), dimension(:),     allocatable :: gavg_tmp, wavg, navg, mu, absdec, absdev, dendec, dendev
    real(dp), dimension(:),     allocatable :: n_e, n_h, ntot
    real(dp), dimension(:),     allocatable :: wfroh, c2froh, m_eff_b, m_eff_b2, cbrtdetv2, cbrtdetsig, nfroh, m_eff
    real(dp), dimension(:),     allocatable :: invwfroh, LDm2, LDm2Debye
    real(dp), dimension(:,:),   allocatable :: fe, feminusone, neg_dfde, tau, invtau_imp
    real(dp), dimension(:,:,:), allocatable :: gavg_v, gavg_c, invtau, weavg_v, weavg_c, neavg_v, neavg_c
    real(dp), dimension(:,:,:), allocatable :: gavg_lr_v, gavg_lr_c
    real(dp), dimension(:,:,:), allocatable :: sigxx
    real(dp), dimension(:,:,:,:), allocatable :: tdf
    real(dp), dimension(:,:),   allocatable :: inv_sigma
    real(dp), dimension(:,:,:), allocatable :: mob, mob_e, mob_h
    real(dp), dimension(:,:,:), allocatable :: sigma, sigS, bigK
    real(dp), dimension(:,:,:), allocatable :: sigma_e, sigS_e, bigK_e
    real(dp), dimension(:,:,:), allocatable :: sigma_h, sigS_h, bigK_h
    real(dp), dimension(:,:,:), allocatable :: S, PF, kappa
    real(dp), dimension(:,:,:), allocatable :: S_e, PF_e, kappa_e
    real(dp), dimension(:,:,:), allocatable :: S_h, PF_h, kappa_h
    real(dp) :: curv_tmp(3,3)

    !-------------------------------------------!
    ! read input
    !-------------------------------------------!
    write(6, '("Reading standard input")')

    read(5, '(a)') prefix    !! prefix
    write(6,*) "Prefix is: ",prefix
    read(5, *)     gs          !! spin degeneracy
    write(6,*) "Spin degeneracy: ",gs
    read(5, *)     temp1       !! temperature
    write(6,*) "Temperature: ",temp1
    read(5, '(a)') dummyc      !! lowest and highest chemical potentials, and
                               !! perhaps scissor shift
    read(dummyc, *,iostat=io)  mu1,mu2,scissor
    if (io .ne. 0) then
       read(dummyc, *,iostat=io)     mu1,mu2
       scissor = zero
    end if
    write(6,*) "Scissor shift: ",scissor
    read(5, '(a)') dummyc      !! number of chemical potential samples, and
                               !! perhaps fixed carrier density
    read(dummyc, *,iostat=io)  nmu,n_carrier
    fixed_n = .true.
    nmu = 1
    if (io .ne. 0) then
       read(dummyc, *,iostat=io)     nmu
       fixed_n = .false.
       n_carrier = zero
    end if
    if (fixed_n) then
       write(6,*) "Computed at fixed doping: ",n_carrier
    else
       write(6,*) "Lowest and highest chemical potential to calculate: ",mu1,mu2
    endif
    read(5, *)     epic_type    !! type of EPIC STAR
    read(5, *)     volume      !! cell volume in Ang^3
    write(6,*) "Unit cell volume: ",volume
    read(5,'(a)',iostat=io) frohname
    if (io .eq. 0 .and. trim(frohname).ne.'') then
       lfroh   = .true.
       frohname=trim(frohname)
       write(6,*) "Frohlich correction added"
    else
       lfroh   = .false.
       frohname=''
    end if

    crta = .false.
    thomasfermi = .false.
    impurity = .false.
    rm_lr = .false.
    if (trim(epic_type) .eq. 'crta') then
       crta = .true.
       epic = .false.
       write(6,*) "CRTA only"
    elseif (trim(epic_type) .eq. 'eph') then
       epic   = .true.
       write(6,*) "With intrinsic el-ph interaction"
    elseif (trim(epic_type) .eq. 'tf-eph') then
       epic   = .true.
       thomasfermi = .true.
       write(6,*) "With Thomas-Fermi-screened el-ph interaction"
    elseif (trim(epic_type) .eq. 'imp') then
       epic   = .true.
       thomasfermi = .true.
       impurity = .true.
       write(6,*) "With Thomas-Fermi-screened el-ph interaction and impurity"
    else
       stop 'wrong epic_type'
    endif

    if (impurity) then
       read(5,*,iostat=io) n_imp, eps_r
       write(6,*) 'n_imp = ', n_imp
       n_imp = abs(n_imp)
       if (io .eq. 0 .and. n_imp .ne. 0.d0) then
          fixed_imp=.true. ! fixed impurity concentration
          write(6,*) "Computed at fixed impurity density ",n_imp
       else
          fixed_imp=.false. ! impurity concentration according to charge neutrality
          write(6,*) "Impurity density equal to carrier density"
       end if
    end if

    nd = 3
    if (nmu <= 0)           stop 'wrong number of chemical potential samples'
    if (temp1 < 0. .or. temp2 < 0.)          stop 'wrong temperature'
    if (mu2 < mu1)          stop 'wrong order of chemical potential'

    temp = temp1
    invT = 1.d0  / temp        !! 1 / T
    beta = invT * invkb
    volume = volume * 1.e-30_DP  !! to m^3
      
    dmu = zero 
    if (nmu>1) dmu = (mu2-mu1)/dble(nmu-1)

    if (trim(prefix) .NE. '') then
       prefix=trim(prefix)//'.'
    end if
    !-------------------------------------------!
    ! get number of lines, allocate and initialize
    !-------------------------------------------!

    nlines   = count_lines(trim(prefix)//'transdos')
    if (nlines .ne. count_lines(trim(prefix)//'sigxx')) stop ' nlines not matching between dos and sigxx'

    allocate(mu      (nmu))
    allocate(n_e     (nmu))
    allocate(n_h     (nmu))
    allocate(ntot    (nmu))
    allocate(LDm2    (nmu))
    allocate(LDm2Debye(nmu))

    allocate(inv_sigma(nd,nd))
    allocate(mob      (nd,nd,nmu))
    allocate(mob_e    (nd,nd,nmu))
    allocate(mob_h    (nd,nd,nmu))

    allocate(sigma    (nd,nd,nmu))
    allocate(sigS     (nd,nd,nmu))
    allocate(bigK     (nd,nd,nmu))
    allocate(S        (nd,nd,nmu))
    allocate(PF       (nd,nd,nmu))
    allocate(kappa    (nd,nd,nmu))

    allocate(sigma_e  (nd,nd,nmu))
    allocate(sigS_e   (nd,nd,nmu))
    allocate(bigK_e   (nd,nd,nmu))
    allocate(S_e      (nd,nd,nmu))
    allocate(PF_e     (nd,nd,nmu))
    allocate(kappa_e  (nd,nd,nmu))

    allocate(sigma_h  (nd,nd,nmu))
    allocate(sigS_h   (nd,nd,nmu))
    allocate(bigK_h   (nd,nd,nmu))
    allocate(S_h      (nd,nd,nmu))
    allocate(PF_h     (nd,nd,nmu))
    allocate(kappa_h  (nd,nd,nmu))

    allocate(en      (nlines))
    allocate(dos     (nlines))
    allocate(sigxx   (3,3,nlines))
    allocate(tdf     (nd,nd,nlines,nmu))
    allocate(en_bin  (nlines))
    allocate(fe      (nlines,nmu))
    allocate(feminusone(nlines,nmu))
    allocate(neg_dfde(nlines,nmu))
    allocate(tau     (nlines,nmu))
    if (gs .eq. 1) then
       allocate(dos_u (nlines))
       allocate(dos_d (nlines))
    endif

    mu      = zero
    n_e     = zero
    n_h     = zero
    ntot    = zero
    LDm2    = zero
    LDm2Debye = zero
    en      = zero 
    dos     = zero 
    fe      = zero 
    feminusone= zero 
    neg_dfde= zero 
    tau     = zero 

    inv_sigma = zero
    mob       = zero
    mob_e     = zero
    mob_h     = zero

    sigma     = zero
    sigS      = zero
    bigK      = zero
    S         = zero
    PF        = zero
    kappa     = zero

    sigma_e   = zero
    sigS_e    = zero
    bigK_e    = zero
    S_e       = zero
    PF_e      = zero
    kappa_e   = zero

    sigma_h   = zero
    sigS_h    = zero
    bigK_h    = zero
    S_h       = zero
    PF_h      = zero
    kappa_h   = zero
    en_bin= 0 
    if (gs .eq. 1) then
       dos_u  = zero
       dos_d  = zero
    endif

    !-------------------------------------------!
    ! read dos and epic.g2       
    !-------------------------------------------!

    file_unit=101
    open(file_unit,file=trim(prefix)//'transdos',form='formatted',&
         status='old',err=101)
    read(file_unit,*) ! skip comment
    do i = 1, nlines
       read(file_unit,*) en(i),  dos(i), tmp
       en(i) = en(i) * rytoev
       dos(i)= dos(i) / rytoev * gs
    end do
    close(file_unit)
    write(6,*) "transdos file read"

    file_unit=101
    open(file_unit,file=trim(prefix)//'sigxx',form='formatted',&
         status='old',err=101)

    do i = 1, nlines
       read(file_unit,*) tmp,  ((sigxx(u,v,i),u=1,3),v=1,3)
       if (abs(en(i) - tmp *rytoev) .gt. eps8) write(0,*) 'Warning! energy in dos and sigxx not matching'
    end do
    close(file_unit)
    write(6,*) "sigxx file read"
    factor = sigmae_si / volume * gs 
    sigxx(:,:,:) = sigxx(:,:,:) * factor

    file_unit=101
    open(file_unit,file=trim(prefix)//'curv',form='formatted',&
         status='old',iostat=io)
    file_unit2=301
    open(file_unit2,file=trim(prefix)//'m_eff.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit2,'(A)') "#conductivity in S.m^{-1}"
    write(file_unit2,'("#",2A16)') "e  (eV)", "m_eff"
    outfmt = '(" ",f16.8,e12.4)'
    allocate(m_eff(nlines))
    do i = 1, nlines
       read(file_unit,*) tmp,  ((curv_tmp(u,v),u=1,3),v=1,3)
       if (abs(en(i) - tmp *rytoev) .gt. eps8) write(0,*) 'Warning! energy in dos and curv not matching'
       if (dos(i) > 0.d0 .and. curv_tmp(1,1) > 0.d0) then
          m_eff(i) = curv_tmp(1,1)*curv_tmp(2,2)*curv_tmp(3,3)&
                  & +curv_tmp(1,2)*curv_tmp(2,3)*curv_tmp(3,1)&
                  & +curv_tmp(1,3)*curv_tmp(2,1)*curv_tmp(3,2)&
                  & -curv_tmp(1,1)*curv_tmp(2,3)*curv_tmp(3,2)&
                  & -curv_tmp(1,2)*curv_tmp(2,1)*curv_tmp(3,3)&
                  & -curv_tmp(1,3)*curv_tmp(2,2)*curv_tmp(3,1)
          m_eff(i) = dos(i) * rytoev / gs / m_eff(i)**onethird * two
       else
          m_eff(i) = zero
       end if
       write(file_unit2,outfmt) en(i), (m_eff(i))
    end do
    close(file_unit2)
    close(file_unit)
    write(6,*) "curv file read"

    if (epic) then
      file_unit=102
      open(file_unit,file=trim(prefix)//'epic.g2',form='formatted',&
           status='old',err=101)

      read(file_unit,*) nwin, nmodes ! dummy number of window (2 for c+v), number of phonon branches

      read(file_unit,*) ev, dev, nev, ndev ! valence band edge, bin size (negative), number of bins
      if (dev > 0.d0) then
         write(6,*) 'wrong bin size for valence band'
      endif

      read(file_unit,*) ec, dec, nec, ndec ! conduction band edge, bin size (negative), number of bins
      if (dec < 0.d0) then
         write(6,*) 'wrong bin size for conduction band'
      endif

      enmin = max(ev+dev*dble(nev), en(1))
      enmax = min(ec+dec*dble(nec), en(nlines))
      Eg    = (ev + ec) / two

      ndemax  = max(abs(ndev), abs(ndec))
      ndegrid = ndemax*2-1

      allocate(invtau (nmodes,nlines,nmu))
      allocate(invtau_imp (nlines,nmu))
      allocate(wavg(nmodes))
      allocate(navg(nmodes))
      allocate(dloc_wavg(nmodes))
      allocate(absdec(ndegrid))
      allocate(absdev(ndegrid))
      allocate(dendec(ndegrid))
      allocate(dendev(ndegrid))
      invtau    = zero 
      invtau_imp= zero 
      wavg      = zero
      navg      = 0
      dloc_wavg = 0
      read(file_unit,*)  (wavg(nu),nu=1,nmodes) ! average phonon frequency
      wavg = wavg * cmm1_to_ev 

     !write(6,*) (wavg(nu),nu=1,nmodes)

      allocate(gavg_tmp(nmodes))
      allocate(gavg_v(nmodes,ndegrid,nev))
      allocate(gavg_c(nmodes,ndegrid,nec))
      gavg_tmp = zero 
      gavg_v   = zero 
      gavg_c   = zero 
      do i = 1, nev
         do j = 1, ndegrid
            read(file_unit,*) dummyi, ii, jj, (gavg_tmp(nu),nu=1,nmodes)
            gavg_v(:,jj,ii) = gavg_tmp(:)
         end do
      end do
      do i = 1, nec
         do j = 1, ndegrid
            read(file_unit,*) dummyi, ii, jj, (gavg_tmp(nu),nu=1,nmodes)
            gavg_c(:,jj,ii) = gavg_tmp(:)
         end do
      end do
      close(file_unit)
      write(6,*) "epic.g2 file read"
      open(file_unit,file=trim(prefix)//'epic.invq2',form='formatted',&
           status='old',iostat=io)
      rm_lr = (io == 0)
      if (rm_lr) then
         read(file_unit,*) ! dummy number of window (2 for c+v), number of phonon branches
         read(file_unit,*) ! valence band edge, bin size (negative), number of bins
         read(file_unit,*) ! conduction band edge, bin size (negative), number of bins
         read(file_unit,*) ! average phonon frequency

         if (.not. allocated(gavg_tmp)) allocate(gavg_tmp(nmodes))
         allocate(gavg_lr_v(nmodes,ndegrid,nev))
         allocate(gavg_lr_c(nmodes,ndegrid,nec))
         gavg_tmp = zero 
         gavg_lr_v= zero 
         gavg_lr_c= zero 
         do i = 1, nev
            do j = 1, ndegrid
               read(file_unit,*) dummyi, ii, jj, (gavg_tmp(nu),nu=1,nmodes)
               gavg_lr_v(:,jj,ii) = gavg_tmp(:)
            end do
         end do
         do i = 1, nec
            do j = 1, ndegrid
               read(file_unit,*) dummyi, ii, jj, (gavg_tmp(nu),nu=1,nmodes)
               gavg_lr_c(:,jj,ii) = gavg_tmp(:)
            end do
         end do
      end if
      close(file_unit)
      write(6,*) "epic.invq2 file read"
    end if

    if (lfroh) then
      write(6,*) 'Frohlich correction included'
      file_unit = 103
      open(file_unit,file=trim(frohname),form='formatted',&
          & status='old',err=101)
      allocate(wfroh(nmodes))
      allocate(c2froh(nmodes))
      read(file_unit,*)
      read(file_unit,*)
      do nu = 1, nmodes
         read(file_unit,*) dummyi, wfroh(nu), c2froh(nu), tmp
      end do
      read(file_unit,'(a)') dummyc
      read(file_unit,*) eps_r
      close(file_unit)
      if (epic .and. rm_lr) then
         do i = 1, nev
            do j = 1, ndegrid
               do nu = 1, nmodes
                  gavg_v(nu,j,i) = gavg_v(nu,j,i) - gavg_lr_v(nu,j,i) * c2froh(nu)
               end do
            end do
         end do
         do i = 1, nec
            do j = 1, ndegrid
               do nu = 1, nmodes
                  gavg_c(nu,j,i) = gavg_c(nu,j,i) - gavg_lr_c(nu,j,i) * c2froh(nu)
               end do
            end do
         end do
      end if
      wfroh = wfroh * cmm1_to_ev  ! cm^{-1} to eV
      c2froh= c2froh * 1.0d20     ! eV^2.Ang^{-2} to eV^2.m^{-2}
    end if
    write(6,*) "DOS and epic read. Now proceed to calculation"

    !-------------------------------------------!
    ! calculate tau       
    !-------------------------------------------!

    de_dos = (en(2) - en(1))
    do i = 1, nlines
       ! find locations of band edges
       if (abs(en(i) - ev) <=  de_dos) loc_ev = i - 1
       if (abs(en(i) - ec) <=  de_dos) loc_ec = i + 1
       if (abs(en(i) - enmin) <=  de_dos) loc_min = i + 1
       if (abs(en(i) - enmax) <=  de_dos) loc_max = i - 1
    end do

    do nu = 1, nmodes
       dloc_wavg(nu) = nint(wavg(nu) / de_dos)
    end do

    loc_min = loc_min + dloc_wavg(nmodes)
    loc_max = loc_max - dloc_wavg(nmodes)
   !write(6,*) loc_min,loc_ev,loc_ec,loc_max

    if (fixed_n) then
       write(6,*) "Finding chemical potential"
       mu(1)   = (mu1+mu2)*0.5d0
       ntot(1) = zero
       n_upper = zero
       n_lower = zero
       do i = 1, (loc_ev+loc_ec)/2
          n_upper = n_upper+(cal_fermi(en(i), mu2,beta)-one)*dos(i)
          n_lower = n_lower+(cal_fermi(en(i), mu1,beta)-one)*dos(i)
          ntot(1) = ntot(1)+(cal_fermi(en(i), mu(1),beta)-one)*dos(i)
       end do
       ! apply scissor shift for conduction band
       do i = (loc_ev+loc_ec)/2+1, nlines
          n_upper = n_upper+(cal_fermi(en(i)+scissor, mu2,beta))*dos(i)
          n_lower = n_lower+(cal_fermi(en(i)+scissor, mu1,beta))*dos(i)
          ntot(1) = ntot(1)+(cal_fermi(en(i)+scissor, mu(1),beta))*dos(i)
       end do
       n_upper = n_upper / volume * de_dos
       n_lower = n_lower / volume * de_dos
       ntot(1) = ntot(1) / volume * de_dos
       if (n_carrier > n_upper) then
          stop 'cannot locate mu, upper limit too low'
       elseif (n_carrier < n_lower) then
          stop 'cannot locate mu, lower limit too high'
       elseif (n_carrier - ntot(1)> 0.00001*abs(n_carrier)) then
          mu1 = mu(1)
       elseif (n_carrier - ntot(1)< 0.00001*abs(n_carrier)) then
          mu2 = mu(1)
       end if
       do m = 1, 500
          mu(1)   = (mu1+mu2)*0.5d0
          ntot(1) = zero
          do i = 1, (loc_ev+loc_ec)/2
             ntot(1) = ntot(1)+(cal_fermi(en(i), mu(1),beta)-one)*dos(i)
          end do
          ! apply scissor shift for conduction band
          do i = (loc_ev+loc_ec)/2+1, nlines
             ntot(1) = ntot(1)+(cal_fermi(en(i)+scissor, mu(1),beta))*dos(i)
          end do
          ntot(1) = ntot(1) / volume * de_dos
          if (n_carrier - ntot(1)> 0.000001*abs(n_carrier)) then
             mu1 = mu(1)
          elseif (n_carrier - ntot(1)< 0.000001*abs(n_carrier)) then
             mu2 = mu(1)
          else
             mu1 = mu(1)
             exit
          end if
       end do
    end if
    write(6,*) "calculating Fermi and Bose functions"
    do m = 1, nmu
       mu(m) = mu1 + dmu * dble(m-1)
       do i = 1, (loc_ev+loc_ec)/2
          fe(i,m) = cal_fermi(en(i), mu(m),beta)
          feminusone(i,m) = cal_fermi_minusone(en(i), mu(m),beta)
          neg_dfde(i,m) = - beta * fe(i,m) * feminusone(i,m) ! in eV^{-1}
         !write(6,*) fe(i,m) 
       end do
       ! apply scissor shift for conduction band
       do i = (loc_ev+loc_ec)/2+1, nlines
          fe(i,m) = cal_fermi(en(i)+scissor, mu(m),beta)
          feminusone(i,m) = cal_fermi_minusone(en(i)+scissor, mu(m),beta)
          neg_dfde(i,m) = - beta * fe(i,m) * feminusone(i,m) ! in eV^{-1}
         !write(6,*) fe(i,m) 
       end do
    end do
    do nu = 1, nmodes
       navg(nu) = cal_bose(wavg(nu), beta)
      !write(6,*) navg(nu), navg(nu)*wavg(nu), wavg(nu), dloc_wavg(nu) 
    end do
    if (epic) then
      do i = 1, ndemax-1
         j = ndegrid + 1 - i
         absdec(j) = abs(dec * (ndemax-i))
         absdev(j) = abs(dev * (ndemax-i))
         dendec(j) = absdec(j) * cal_bose(absdec(j),beta)
         dendev(j) = absdev(j) * cal_bose(absdev(j),beta)
         absdec(i) = absdec(j)
         absdev(i) = absdev(j)
         dendec(i) = dendec(j)
         dendev(i) = dendev(j)
      end do
      absdec(ndemax) = 0.d0
      absdev(ndemax) = 0.d0
      dendec(ndemax) = 1.d0/beta
      dendev(ndemax) = 1.d0/beta
!     write(6,*) absdec
!     write(6,*) dendec
    end if

    write(6,*) "calculating carrier density"
    do m = 1, nmu
       do i = 1, nlines
          if (en(i) >= Eg) then
             n_e(m) = n_e(m) + fe(i,m)*dos(i)
          else
             n_h(m) = n_h(m) + feminusone(i,m)*dos(i)
          end if
       end do
    end do
    n_e = n_e / volume * de_dos
    n_h = n_h / volume * de_dos
    ntot= n_e + n_h
    if (thomasfermi .or. impurity) then
       write(6,*) "calculating screening length"
       do m = 1, nmu
          do i = 1, nlines
             LDm2(m) = LDm2(m) + neg_dfde(i,m)*dos(i)
          end do
       end do
       factor = de_dos / volume / electronvolt_si * e2ke * fpi / eps_r
       do m = 1, nmu
          LDm2(m) = abs(LDm2(m)) *factor
          LDm2Debye(m) = beta * abs(ntot(m)) * factor /de_dos * volume
       end do
       file_unit=201
       open(file_unit,file=trim(prefix)//'TFlength.dat',form='formatted',&
            status='unknown',err=101)
       write(file_unit,'(A,e12.4,A)') "#Thomas-Fermi and Debye screening length"
       write(file_unit,'("#",4A16)') "mu (eV)", "n_tot (m^{-3})", "L_TF(Ang)", "L_D(Ang)"
       outfmt = '(" ",f16.8,3e12.4)'
       do m = 1, nmu
          write(file_unit,outfmt) mu(m), ntot(m), 1.d10/sqrt(LDm2(m)), 1.d10/sqrt(LDm2Debye(m))
       end do
       close(file_unit)
    end if

    if (.not. crta) then
       write(6,*) "calculating tau^{-1}"
       if (epic) then
          do m = 1, nmu
             do i = loc_min, loc_ev - 1
                ii = loc_ev - i ! E relative to VBM
                ! positive dE ( absorption )
                do j = max(1,ndemax - ii + 1) , ndemax-1
                   jj = i + ndemax - j ! E+dE
                   do nu = 1, nmodes
                      invtau(nu,i,m) = invtau(nu,i,m) + gavg_v(nu, j, ii) &
                             & * (dendev(j) + fe(jj,m) * absdev(j)) * dos(jj)
                   end do
                end do
                ! dE = 0
                do nu = 1, nmodes
                   invtau(nu,i,m) = invtau(nu,i,m) + gavg_v(nu, ndemax, ii) &
                          & * (dendev(ndemax) ) * dos(i)
                end do
                ! negative dE ( emission )
                do j = ndemax+1, ndegrid
                   jj = i + ndemax - j ! E+dE
                   do nu = 1, nmodes
                      invtau(nu,i,m) = invtau(nu,i,m) + gavg_v(nu, j, ii) &
                             & * (dendev(j) + (1.d0 - fe(jj,m)) * absdev(j)) * dos(jj)
                   end do
                end do
             end do
             do i = loc_ec + 1, loc_max
                ii = i - loc_ec ! E relative to CBM
                ! negative dE ( emission )
                do j = max(1,ndemax - ii + 1) , ndemax-1
                   jj = i - ndemax + j ! E+dE
                   do nu = 1, nmodes
                      invtau(nu,i,m) = invtau(nu,i,m) + gavg_c(nu, j, ii) &
                             & * (dendec(j) + (1.d0 - fe(jj,m)) * absdec(j)) * dos(jj)
                   end do
                end do
                ! dE = 0
                do nu = 1, nmodes
                   invtau(nu,i,m) = invtau(nu,i,m) + gavg_c(nu, ndemax, ii) &
                          & * (dendec(ndemax) ) * dos(i)
                end do
                ! positive dE ( absorption )
                do j = ndemax+1, ndegrid
                   jj = i - ndemax + j ! E+dE
                   do nu = 1, nmodes
                      invtau(nu,i,m) = invtau(nu,i,m) + gavg_c(nu, j, ii) &
                             & * (dendec(j) + fe(jj,m) * absdec(j)) * dos(jj)
                   end do
                end do
             end do
          end do
       end if
       if (.not. epic) then
          factor = tpi / gs / hbar
       else
          factor = de_dos * tpi / gs / hbar
       end if
       do m = 1, nmu
          do i = 1, nlines
             do nu = 1, nmodes
                invtau(nu,i,m) = invtau(nu,i,m) * factor
             end do
          end do
       end do

       if ((lfroh .or. impurity)) then
          allocate(m_eff_b(nlines))
          do i = 1, loc_ev
            m_eff_b(i) = -abs(m_eff(i))
          end do
          do i = loc_ec, nlines
            m_eff_b(i) = abs(m_eff(i))
          end do
       end if

       if (lfroh) then
          allocate(nfroh(nmodes))
          allocate(dloc_wfroh(nmodes))
          allocate(invwfroh(nmodes))
          do nu = 1, nmodes
             dloc_wfroh(nu) = nint(wfroh(nu) / de_dos)
             if (wfroh(nu)/cmm1_to_ev>20) then
                nfroh(nu) = cal_bose(wfroh(nu), beta)
                invwfroh(nu) = 1.d0/(wfroh(nu))
             else
                nfroh(nu)        = 0.d0
                invwfroh(nu) = 0.d0
                c2froh(nu)        = 0.d0
             end if
          end do
          !
          ! add Frohlich term contribution to scattering rate
          ! order of phonon branches might be slightly wrong
          ! hopefully not too bad
          factor = sqrt(electronmass_si)*volume/pi/hbar/hbar/sqrt(2.d0*electronvolt_si) !* gs * hbar / tpi
          if (thomasfermi) then
             do m = 1, nmu
                factor2 = h2b2me * LDm2(m)
                do i = loc_min, loc_ev-1
                   e_eff = ev - en(i)
                   do nu = 1, nmodes
                      if (m_eff_b(i+dloc_wfroh(nu)).ne.0.d0) then
                         tmp = factor2 / (-m_eff_b(i+dloc_wfroh(nu)))
                      else
                         tmp = 0.d0
                      end if
                      if (e_eff*invwfroh(nu).gt.one) then
                         invtau(nu,i,m) = invtau(nu,i,m) + factor * c2froh(nu) &
                                & * sqrt(-m_eff_b(i+dloc_wfroh(nu))/e_eff)    &
                                & *(0.5d0*atanh(2.d0*sqrt(e_eff*(e_eff-wfroh(nu)))/(tmp-wfroh(nu)+2.d0*e_eff))&
                                &  -tmp*sqrt(e_eff*(e_eff-wfroh(nu)))/((tmp-wfroh(nu))**2+tmp*4.d0*e_eff))&
                                & * (nfroh(nu)+fe(i+dloc_wfroh(nu),m)) 
                      end if
                   end do
                   do nu = 1, nmodes
                      if (m_eff_b(i-dloc_wfroh(nu)).ne.0.d0) then
                         tmp = factor2 / (-m_eff_b(i-dloc_wfroh(nu)))
                      else
                         tmp = 0.d0
                      end if
                      invtau(nu,i,m) = invtau(nu,i,m) + factor * c2froh(nu) &
                             & *(sqrt(-m_eff_b(i-dloc_wfroh(nu))/e_eff)     &
                             & *(0.5d0*atanh(2.d0*sqrt(e_eff*(e_eff+wfroh(nu)))/(tmp+wfroh(nu)+2.d0*e_eff))&
                             &  -tmp*sqrt(e_eff*(e_eff+wfroh(nu)))/((tmp+wfroh(nu))**2+tmp*4.d0*e_eff))&
                             & * (nfroh(nu)+one -fe(i-dloc_wfroh(nu),m)))
                   end do
                end do
                do i = loc_ec+1, loc_max
                   e_eff = en(i) - ec
                   do nu = 1, nmodes
                      if (m_eff_b(i+dloc_wfroh(nu)).ne.0.d0) then
                         tmp = factor2 / (m_eff_b(i+dloc_wfroh(nu)))
                      else
                         tmp = 0.d0
                      end if
                      invtau(nu,i,m) = invtau(nu,i,m) + factor * c2froh(nu) &
                             & * (sqrt(m_eff_b(i+dloc_wfroh(nu))/e_eff)    &
                             & *(0.5d0*atanh(2.d0*sqrt(e_eff*(e_eff+wfroh(nu)))/(tmp+wfroh(nu)+2.d0*e_eff))&
                             &  -tmp*sqrt(e_eff*(e_eff+wfroh(nu)))/((tmp+wfroh(nu))**2+tmp*4.d0*e_eff))&
                             & * (nfroh(nu)+fe(i+dloc_wfroh(nu),m)))
                   end do
                   do nu = 1, nmodes
                      if (m_eff_b(i-dloc_wfroh(nu)).ne.0.d0) then
                         tmp = factor2 / (m_eff_b(i-dloc_wfroh(nu)))
                      else
                         tmp = 0.d0
                      end if
                      if (e_eff-wfroh(nu).gt.0.d0) then
                         invtau(nu,i,m) = invtau(nu,i,m) + factor * c2froh(nu) &
                                & *(sqrt(m_eff_b(i-dloc_wfroh(nu))/e_eff)     &
                                & *(0.5d0*atanh(2.d0*sqrt(e_eff*(e_eff-wfroh(nu)))/(tmp-wfroh(nu)+2.d0*e_eff))&
                                &  -tmp*sqrt(e_eff*(e_eff-wfroh(nu)))/((tmp-wfroh(nu))**2+tmp*4.d0*e_eff))&
                                & * (nfroh(nu)+one -fe(i-dloc_wfroh(nu),m)))
                      end if
                   end do
                end do
             end do
          else
             do m = 1, nmu
                do i = loc_min, loc_ev-1
                   do nu = 1, nmodes
                      if ((ev-en(i))*invwfroh(nu).gt.one) then
                         invtau(nu,i,m) = invtau(nu,i,m) + factor * c2froh(nu) &
                                & * (sqrt(m_eff_b(i+dloc_wfroh(nu))/(en(i)-ev))    &
                                & * asinh(sqrt((ev-en(i))*invwfroh(nu)- one))&
                                & * (nfroh(nu)+fe(i+dloc_wfroh(nu),m)))              
                      end if
                   end do
                   do nu = 1, nmodes
                      invtau(nu,i,m) = invtau(nu,i,m) + factor * c2froh(nu) &
                             & *(sqrt(m_eff_b(i-dloc_wfroh(nu))/(en(i)-ev))     &
                             & * asinh(sqrt((ev-en(i))*invwfroh(nu)))     &
                             & * (nfroh(nu)+one -fe(i-dloc_wfroh(nu),m)))
                   end do
                end do
                do i = loc_ec+1, loc_max
                   do nu = 1, nmodes
                      invtau(nu,i,m) = invtau(nu,i,m) + factor * c2froh(nu) &
                             & * (sqrt(m_eff_b(i+dloc_wfroh(nu))/(en(i)-ec))    &
                             & * asinh(sqrt((en(i)-ec)*invwfroh(nu)))&
                             & * (nfroh(nu)+fe(i+dloc_wfroh(nu),m))) 
                      if ((en(i)-ec)*invwfroh(nu).gt.one) then
                         invtau(nu,i,m) = invtau(nu,i,m) + factor * c2froh(nu) &
                                & *(sqrt(m_eff_b(i-dloc_wfroh(nu))/(en(i)-ec))     &
                                & * asinh(sqrt((en(i)-ec)*invwfroh(nu)- one))    &
                                & * (nfroh(nu)+one -fe(i-dloc_wfroh(nu),m)))
                      end if
                   end do
                end do
             end do
          end if
       end if

       if (impurity) then
          do m = 1, nmu
             if (.not. fixed_imp) n_imp = abs(n_e(m)+n_h(m))
             factor = abs(n_imp)*(e2ke*fpi/eps_r)**2/pi/16.d0/sqrt(2.d0*electronmass_si)/(electronvolt_si**1.5d0)
             do i = loc_min, loc_ev-1
                e_eff = ev - en(i)
                if (abs(m_eff_b(i))>0) then
                   tmp = 4.d0*e_eff/ (h2b2me * LDm2(m))/abs(m_eff_b(i)) ! gamma defined in Lundstrom's
                   invtau_imp(i,m) = invtau_imp(i,m) + factor / sqrt(abs(e_eff**3 * m_eff_b(i))) &
                          & * (log(1.d0+tmp)-tmp/(1+tmp))
                endif
             end do
             do i = loc_ec+1, loc_max
                e_eff = en(i) - ec
                if (abs(m_eff_b(i))>0) then
                   tmp = 4.d0*e_eff/ (h2b2me * LDm2(m))/abs(m_eff_b(i)) ! gamma defined in Lundstrom's
                   invtau_imp(i,m) = invtau_imp(i,m) + factor / sqrt(abs(e_eff**3 * m_eff_b(i))) &
                          & * (log(1.d0+tmp)-tmp/(1+tmp))
                endif
             end do
          end do
       end if

       write(6,*) "calculating tau"
       do m = 1, nmu
          do i = 1, nlines
             do nu = 1, nmodes
                tau(i,m) = tau(i,m) + invtau(nu,i,m)
             end do
             if (impurity) tau(i,m) = tau(i,m) + invtau_imp(i,m)
             if (tau(i,m) > 1e-5) then
                tau(i,m) = one / tau(i,m)
             else
                tau(i,m) = zero
             end if
          end do
       end do
    end if ! not crta

    write(6,*) "calculating transport distribution function"
    if (crta) then
       do m = 1, nmu
          do i = 1, nlines
             do v = 1, nd
                do u = 1, nd
                   tdf(u,v,i,m) = sigxx(u,v,i) * de_dos 
                end do
             end do
          end do
       end do
    else
       do m = 1, nmu
          do i = 1, nlines
             do v = 1, nd
                do u = 1, nd
                   tdf(u,v,i,m) = sigxx(u,v,i) * tau(i,m) * de_dos 
                end do
             end do
          end do
       end do
    end if

    do m = 1, nmu
       do i = 1, nlines
          if (en(i) > Eg) then
             en_mu  = en(i) + scissor - mu(m)
             en_mu2 = en_mu * en_mu
             do v = 1, nd
                do u = 1, nd
                   sigma_e(u,v,m) = sigma_e(u,v,m) + tdf(u,v,i,m) * neg_dfde(i,m)
                   sigS_e (u,v,m) = sigS_e (u,v,m) + tdf(u,v,i,m) * neg_dfde(i,m) * en_mu * invT
                   bigK_e (u,v,m) = bigK_e (u,v,m) + tdf(u,v,i,m) * neg_dfde(i,m) * en_mu2 * invT
                end do
             end do
          else
             en_mu  = en(i) - mu(m)
             en_mu2 = en_mu * en_mu
             do v = 1, nd
                do u = 1, nd
                   sigma_h(u,v,m) = sigma_h(u,v,m) + tdf(u,v,i,m) * neg_dfde(i,m)
                   sigS_h (u,v,m) = sigS_h (u,v,m) + tdf(u,v,i,m) * neg_dfde(i,m) * en_mu * invT
                   bigK_h (u,v,m) = bigK_h (u,v,m) + tdf(u,v,i,m) * neg_dfde(i,m) * en_mu2 * invT
                end do
             end do
          end if
       end do
    end do

    sigma   = sigma_e + sigma_h
    sigS    = sigS_e  + sigS_h
    bigK    = bigK_e  + bigK_h

    do m = 1, nmu
       do v = 1, nd
          do u = 1, nd
             mob  (u,v,m) = sigma  (u,v,m) / ntot(m) / electron_si
             mob_e(u,v,m) = sigma_e(u,v,m) / n_e (m) / electron_si
             mob_h(u,v,m) = sigma_h(u,v,m) / n_h (m) / electron_si
          end do
       end do
    end do

    write(6, '("Calculating S, PF, and kappa_e through matrix operations")')

    if (nd .EQ. 1) then
       do m = 1, nmu
          S    (1,1,m)   = sigS(1,1,m) / sigma(1,1,m)
          PF   (1,1,m)   = sigS(1,1,m) * S    (1,1,m)
          kappa(1,1,m)   = bigK(1,1,m) - PF   (1,1,m) * temp
          S_e    (1,1,m) = sigS_e(1,1,m) / sigma_e(1,1,m)
          PF_e   (1,1,m) = sigS_e(1,1,m) * S_e    (1,1,m)
          kappa_e(1,1,m) = bigK_e(1,1,m) - PF_e   (1,1,m) * temp
          S_h    (1,1,m) = sigS_h(1,1,m) / sigma_h(1,1,m)
          PF_h   (1,1,m) = sigS_h(1,1,m) * S_h    (1,1,m)
          kappa_h(1,1,m) = bigK_h(1,1,m) - PF_h   (1,1,m) * temp
       end do
    elseif (nd .EQ. 2) then
       do m = 1, nmu
          inv_sigma      = matinv2(sigma(:,:,m))
          S    (:,:,m)   = matmul(inv_sigma,sigS(:,:,m))
          PF   (:,:,m)   = matmul(sigS(:,:,m),S(:,:,m))
          kappa(:,:,m)   = bigK(:,:,m) - PF(:,:,m) * temp
          inv_sigma      = matinv2(sigma_e(:,:,m))
          S_e    (:,:,m) = matmul(inv_sigma,sigS(:,:,m))
          PF_e   (:,:,m) = matmul(sigS_e(:,:,m),S_e(:,:,m))
          kappa_e(:,:,m) = bigK_e(:,:,m) - PF_e(:,:,m) * temp
          inv_sigma      = matinv2(sigma_h(:,:,m))
          S_h    (:,:,m) = matmul(inv_sigma,sigS(:,:,m))
          PF_h   (:,:,m) = matmul(sigS_h(:,:,m),S_h(:,:,m))
          kappa_h(:,:,m) = bigK_h(:,:,m) - PF_h(:,:,m) * temp
       end do
    elseif (nd .EQ. 3) then
       do m = 1, nmu
          inv_sigma      = matinv3(sigma(:,:,m))
          S    (:,:,m)   = matmul(inv_sigma,sigS(:,:,m))
          PF   (:,:,m)   = matmul(sigS(:,:,m),S(:,:,m))
          kappa(:,:,m)   = bigK(:,:,m) - PF(:,:,m) * temp
          inv_sigma      = matinv3(sigma_e(:,:,m))
          S_e    (:,:,m) = matmul(inv_sigma,sigS_e(:,:,m))
          PF_e   (:,:,m) = matmul(sigS_e(:,:,m),S_E(:,:,m))
          kappa_e(:,:,m) = bigK_e(:,:,m) - PF_e(:,:,m) * temp
          inv_sigma      = matinv3(sigma_h(:,:,m))
          S_h    (:,:,m) = matmul(inv_sigma,sigS_h(:,:,m))
          PF_h   (:,:,m) = matmul(sigS_h(:,:,m),S_E(:,:,m))
          kappa_h(:,:,m) = bigK_h(:,:,m) - PF_h(:,:,m) * temp
       end do
    end if

    m = (nmu / 2 + 1)
    file_unit=202
    open(file_unit,file=trim(prefix)//'tau.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A,e12.4,A)') "#scattering time in seconds, evaluated at n=",ntot(m),"m^{-3}"
    write(file_unit,'("#",3A18)') "mu (eV)", "E (eV)", "tau (s)"
    outfmt = '(" ",2f18.8,1e18.8)'
    do i = loc_min, loc_max
       write(file_unit,outfmt) mu(m), en(i), tau(i,m)
    end do
    close(file_unit)
    
    file_unit=203
    open(file_unit,file=trim(prefix)//'invtau.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A,e12.4,A)') "#scattering rate in seconds^{-1}, evaluated at n=",ntot(m),"m^{-3}"
    write(outfmt, '("(A1,2A18, ", i0, "A18)")') nmodes
    write(file_unit,outfmt) "#", "mu (eV)", "E (eV)", ("P_l (s)",nu=1,nmodes)
    write(outfmt, '("(2f18.8, ", i0, "e18.8)")') nmodes
    do i = loc_min, loc_max
       write(file_unit,outfmt) mu(m), en(i), (invtau(nu,i,m),nu=1,nmodes)
    end do
    close(file_unit)

    if (impurity) then
       file_unit=203
       open(file_unit,file=trim(prefix)//'invtau_imp.dat',form='formatted',&
            status='unknown',err=101)
       write(file_unit,'(A,e12.4,A)') "#scattering rate in seconds^{-1}, evaluated at n=",ntot(m),"m^{-3}"
       write(outfmt, '("(A1,2A18, ", i0, "A18)")') 1
       write(file_unit,outfmt) "#", "mu (eV)", "E (eV)", ("P_imp (s)",nu=1,1)
       write(outfmt, '("(2f18.8, ", i0, "e18.8)")') 1
       do i = loc_min, loc_max
          write(file_unit,outfmt) mu(m), en(i), invtau_imp(i,m)
       end do
       close(file_unit)
    end if
    
    file_unit=204
    open(file_unit,file=trim(prefix)//'ncarrier.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#carrier concentration"
    write(file_unit,'("#",3A18)') "mu (eV)", "n_e (per cell)", "n_h (per cell)"
    outfmt = '(" ",1e20.8,2e20.8)'
    do m = 1, nmu
       write(file_unit,outfmt) mu(m), n_e(m), n_h(m)
    end do
    close(file_unit)
    
    ! sigma
    file_unit=205
    open(file_unit,file=trim(prefix)//'sigma.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#conductivity in S.m^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "sigma_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "sigma_xx", &
                                   & "sigma_xy", "sigma_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "sigma_xx", &
                                   & "sigma_xy", "sigma_xz", "sigma_yy",      &
                                   & "sigma_yz", "sigma_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), ntot(m), ((sigma(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! Seebeck
    file_unit=206
    open(file_unit,file=trim(prefix)//'Seebeck.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#Seebeck coefficients in V.K^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "S_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "S_xx", &
                                   & "S_xy", "S_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "S_xx", &
                                   & "S_xy", "S_xz", "S_yy", "S_yz", "S_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), ntot(m), ((S(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! Power factor
    file_unit=207
    open(file_unit,file=trim(prefix)//'PF.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#Power factor in W.m^{-1}.K^{-2}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "PF_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "PF_xx", &
                                   & "PF_xy", "PF_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "PF_xx", &
                                   & "PF_xy", "PF_xz", "PF_yy", "PF_yz", "PF_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), ntot(m), ((PF(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! mobility
    file_unit=208
    open(file_unit,file=trim(prefix)//'mobility.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#mobility in m^2.V^{-1}.s^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "mob_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "mob_xx", &
                                   & "mob_xy", "mob_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "mob_xx", &
                                   & "mob_xy", "mob_xz", "mob_yy", "mob_yz", "mob_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), ntot(m), ((mob(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! kappa
    file_unit=209
    open(file_unit,file=trim(prefix)//'kappa.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#electron thermal conductivity in W.m^{-1}.K^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "kappa_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "kappa_xx", &
                                   & "kappa_xy", "kappa_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "kappa_xx", &
                                   & "kappa_xy", "kappa_xz", "kappa_yy", &
                                   & "kappa_yz","kappa_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), ntot(m), ((kappa(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)
    
    ! sigma
    file_unit=205
    open(file_unit,file=trim(prefix)//'h.sigma.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#hole-only conductivity in S.m^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "sigma_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "sigma_xx", &
                                   & "sigma_xy", "sigma_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "sigma_xx", &
                                   & "sigma_xy", "sigma_xz", "sigma_yy",      &
                                   & "sigma_yz", "sigma_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), n_h(m), ((sigma_h(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! Seebeck
    file_unit=206
    open(file_unit,file=trim(prefix)//'h.Seebeck.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#hole-only Seebeck coefficients in V.K^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "S_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "S_xx", &
                                   & "S_xy", "S_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "S_xx", &
                                   & "S_xy", "S_xz", "S_yy", "S_yz", "S_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), n_h(m), ((S_h(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! Power factor
    file_unit=207
    open(file_unit,file=trim(prefix)//'h.PF.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#hole-only Power factor in W.m^{-1}.K^{-2}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "PF_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "PF_xx", &
                                   & "PF_xy", "PF_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "PF_xx", &
                                   & "PF_xy", "PF_xz", "PF_yy", "PF_yz", "PF_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), n_h(m), ((PF_h(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! mobility
    file_unit=208
    open(file_unit,file=trim(prefix)//'h.mobility.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#hole-only mobility in m^2.V^{-1}.s^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "mob_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "mob_xx", &
                                   & "mob_xy", "mob_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "mob_xx", &
                                   & "mob_xy", "mob_xz", "mob_yy", "mob_yz", "mob_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), n_h(m), ((mob_h(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! kappa
    file_unit=209
    open(file_unit,file=trim(prefix)//'h.kappa.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#hole-only electron thermal conductivity in W.m^{-1}.K^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "kappa_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "kappa_xx", &
                                   & "kappa_xy", "kappa_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "kappa_xx", &
                                   & "kappa_xy", "kappa_xz", "kappa_yy", &
                                   & "kappa_yz","kappa_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), n_h(m), ((kappa_h(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)
    
    ! sigma
    file_unit=205
    open(file_unit,file=trim(prefix)//'e.sigma.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#electron-only conductivity in S.m^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "sigma_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "sigma_xx", &
                                   & "sigma_xy", "sigma_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "sigma_xx", &
                                   & "sigma_xy", "sigma_xz", "sigma_yy",      &
                                   & "sigma_yz", "sigma_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), n_e(m), ((sigma_e(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! Seebeck
    file_unit=206
    open(file_unit,file=trim(prefix)//'e.Seebeck.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#electron-only Seebeck coefficients in V.K^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "S_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "S_xx", &
                                   & "S_xy", "S_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "S_xx", &
                                   & "S_xy", "S_xz", "S_yy", "S_yz", "S_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), n_e(m), ((S_e(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! Power factor
    file_unit=207
    open(file_unit,file=trim(prefix)//'e.PF.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#electron-only Power factor in W.m^{-1}.K^{-2}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "PF_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "PF_xx", &
                                   & "PF_xy", "PF_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "PF_xx", &
                                   & "PF_xy", "PF_xz", "PF_yy", "PF_yz", "PF_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), n_e(m), ((PF_e(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! mobility
    file_unit=208
    open(file_unit,file=trim(prefix)//'e.mobility.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#electron-only mobility in m^2.V^{-1}.s^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "mob_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "mob_xx", &
                                   & "mob_xy", "mob_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "mob_xx", &
                                   & "mob_xy", "mob_xz", "mob_yy", "mob_yz", "mob_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), n_e(m), ((mob_e(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)

    ! kappa
    file_unit=209
    open(file_unit,file=trim(prefix)//'e.kappa.dat',form='formatted',&
         status='unknown',err=101)
    write(file_unit,'(A)') "#electron-only electron thermal conductivity in W.m^{-1}.K^{-1}"
    if (nd .EQ. 1) then
       write(file_unit,'("#",3A16)') "mu (eV)", "n_tot (m^{-3})", "kappa_xx"
       outfmt = '(" ",f16.8,2e12.4)'
    elseif (nd .EQ. 2) then
       write(file_unit,'("#",5A16)') "mu (eV)", "n_tot (m^{-3})", "kappa_xx", &
                                   & "kappa_xy", "kappa_yy"
       outfmt = '(" ",f16.8,4e12.4)'
    elseif (nd .EQ. 3) then
       write(file_unit,'("#",8A16)') "mu (eV)", "n_tot (m^{-3})", "kappa_xx", &
                                   & "kappa_xy", "kappa_xz", "kappa_yy", &
                                   & "kappa_yz","kappa_zz"
       outfmt = '(" ",f16.8,7e12.4)'
    end if

    do m = 1, nmu
       write(file_unit,outfmt) mu(m), n_e(m), ((kappa_e(u,v,m), u=v,nd), v=1,nd)
    end do

    close(file_unit)
    !
    ! current progress


    deallocate(mu     )
    deallocate(n_e    )
    deallocate(n_h    )
    deallocate(en     )
    deallocate(dos    )
    deallocate(en_bin )
    deallocate(fe     )
    deallocate(invtau )
    deallocate(tau    )
    if (gs .eq. 1) then
       deallocate(dos_u)
       deallocate(dos_d)
    endif
    deallocate(wavg)
    deallocate(navg)
    deallocate(dloc_wavg)
    deallocate(gavg_tmp)
    deallocate(gavg_v)
    deallocate(gavg_c)

    stop

101 write(6,*) 'Error: problem opening file'

    contains

    ! count number of lines
    function count_lines(filename) result(nlines)
      implicit none
      character(len=*)    :: filename
      integer             :: nlines 
      integer             :: io
      character(len=200)  :: str
    
      open(10,file=filename, iostat=io, status='old')
      if (io/=0) stop 'Cannot open file! '
    
      nlines = 0
      do
        read(10,*,iostat=io) str
        str=trim(str)
        if (io/=0) exit
        if (str(1:1) .ne. '#' .and. str(1:1) .ne. '!') nlines = nlines + 1
      end do
      close(10)
    end function 

    ! define Bose function, using beta, instead of temperature T
    pure function cal_bose(E, beta) result(bose)
      integer, parameter :: dp = kind(1.d0)
      real(kind=dp):: bose
      real(kind=dp), intent(in):: E, beta
      
      if (beta*(E)> 1.d2 .or. E.eq.0.0) then
        bose = 0.0d0
      elseif (beta*(E)<1.d-5) then
        bose = 1.0d0/(beta*E)
      else
        bose = 1.0d0/(exp(beta*(E)) - 1.0d0)
      end if
    end function 

    ! define Fermi function, using beta, instead of temperature T
    pure function cal_fermi_minusone(E, mu, beta) result(fermi)
      integer, parameter :: dp = kind(1.d0)
      real(kind=dp):: fermi, tmp
      real(kind=dp), intent(in):: E, mu, beta
      
      if (beta*(E-mu)> 2.d2) then
        fermi = -1.0d0
      elseif (beta*(E-mu)<-2.d2) then
        fermi = 0.0d0
      else
        tmp   = exp(beta*(E-mu))
        fermi = -tmp/(tmp + 1.0d0)
      end if
    end function 

    ! define Fermi function, using beta, instead of temperature T
    pure function cal_fermi(E, mu, beta) result(fermi)
      integer, parameter :: dp = kind(1.d0)
      real(kind=dp):: fermi
      real(kind=dp), intent(in):: E, mu, beta
      
      if (beta*(E-mu)> 2.d2) then
        fermi = 0.0d0
      elseif (beta*(E-mu)<-2.d2) then
        fermi = 1.0d0
      else
        fermi = 1.0d0/(exp(beta*(E-mu)) + 1.0d0)
      end if
    end function 

    pure function matinv2(A) result(B)
      !! Performs a direct calculation of the inverse of a 2×2 matrix.
      !! from FortranWiki
      real(dp), intent(in) :: A(2,2)   !! Matrix
      real(dp)             :: B(2,2)   !! Inverse matrix
      real(dp)             :: detinv
  
      ! Calculate the inverse determinant of the matrix
      detinv = 1/(A(1,1)*A(2,2) - A(1,2)*A(2,1))
  
      ! Calculate the inverse of the matrix
      B(1,1) = +detinv * A(2,2)
      B(2,1) = -detinv * A(2,1)
      B(1,2) = -detinv * A(1,2)
      B(2,2) = +detinv * A(1,1)
    end function
  
    pure function matinv3(A) result(B)
      !! Performs a direct calculation of the inverse of a 3×3 matrix.
      !! from FortranWiki
      real(dp), intent(in) :: A(3,3)   !! Matrix
      real(dp)             :: B(3,3)   !! Inverse matrix
      real(dp)             :: detinv
  
      ! Calculate the inverse determinant of the matrix
      detinv = 1/(A(1,1)*A(2,2)*A(3,3) - A(1,1)*A(2,3)*A(3,2)&
                - A(1,2)*A(2,1)*A(3,3) + A(1,2)*A(2,3)*A(3,1)&
                + A(1,3)*A(2,1)*A(3,2) - A(1,3)*A(2,2)*A(3,1))
  
      ! Calculate the inverse of the matrix
      B(1,1) = +detinv * (A(2,2)*A(3,3) - A(2,3)*A(3,2))
      B(2,1) = -detinv * (A(2,1)*A(3,3) - A(2,3)*A(3,1))
      B(3,1) = +detinv * (A(2,1)*A(3,2) - A(2,2)*A(3,1))
      B(1,2) = -detinv * (A(1,2)*A(3,3) - A(1,3)*A(3,2))
      B(2,2) = +detinv * (A(1,1)*A(3,3) - A(1,3)*A(3,1))
      B(3,2) = -detinv * (A(1,1)*A(3,2) - A(1,2)*A(3,1))
      B(1,3) = +detinv * (A(1,2)*A(2,3) - A(1,3)*A(2,2))
      B(2,3) = -detinv * (A(1,1)*A(2,3) - A(1,3)*A(2,1))
      B(3,3) = +detinv * (A(1,1)*A(2,2) - A(1,2)*A(2,1))
    end function

  end program tauepic
