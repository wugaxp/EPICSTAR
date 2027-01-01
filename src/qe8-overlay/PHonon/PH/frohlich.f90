!
! Copyright (C) 2001-2012 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!--------------------------------------------------------------------
! frohlich: QE dynmat-derived driver for the polar Frohlich vertex.
!
! In the EPIC STAR workflow this utility is only needed for polar materials
! (for example GaAs).  Given the Gamma-point dynamical matrix and Born
! effective charges/dielectric tensor from ph.x, it applies the acoustic sum
! rule and non-analytical correction, diagonalizes the dynamical matrix, and
! angularly averages the long-range Frohlich vertex over q directions with
! Simpson integration.  It writes prefix.dyn1.froh (or fildyn.froh), which
! tau.epic.x reads when a Frohlich correction is requested, and
! prefix.dyn1.froh.qdir, the companion q-direction-resolved table used by
! the optional qdir path in epic.x/tau.epic.x.
!
! Output .froh records: mode index, frequency (cm^-1), |q|^2|g^L|^2
! (eV^2 Ang^-2), and a THz linewidth/rate; the final lines contain the
! sign 'eps_r' and the spherical-averaged dielectric constant.  Nonpolar
! systems such as SiGe do not need this correction (leave line 8 of the
! tau.epic.x input blank).
!
! QE 8 port notes:
!   * atm is dimensioned length 6 to match the current QE dynamical-matrix
!     API (upstream QE 6.3 used length 3).
!   * The Intel/NVHPC/OpenMP build is inherited from dm-qe.  The angular
!     sampling diagonalizations and Frohlich vertex passes are OpenMP
!     parallel (OMP_NUM_THREADS); the eigenvector matching pass remains
!     serial because it carries the previous-direction state.  This tool
!     is still a single-process post-processor and does not call MPI.
!--------------------------------------------------------------------
program frohlich
!--------------------------------------------------------------------
!
!  This program
!  - reads a dynamical matrix file produced by the phonon code
!  - adds the nonanalytical part (if Z* and epsilon are read from file),
!    applies the chosen Acoustic Sum Rule (if q=0)
!  - diagonalise the dynamical matrix
!  - calculates IR and Raman cross sections (if Z* and Raman tensors
!    are read from file, respectively)
!  - calculates spherical-averged Frohlich coupling strength (by Deng TQ)
!  - writes the results to files, both for inspection and for plotting
!
!  Input data (namelist "input")
!
!  fildyn  character input file containing the dynamical matrix
!                    (default: fildyn='matdyn')
!  q(3)      real    calculate LO modes (add nonanalytic terms) along
!                    the direction q (cartesian axis, default: q=(0,0,0) )
!  amass(nt) real    mass for atom type nt, amu
!                    (default: amass is read from file fildyn)
!  asr   character   indicates the type of Acoustic Sum Rule imposed
!                     - 'no': no Acoustic Sum Rules imposed (default)
!                     - 'simple':  previous implementation of the asr used
!                     (3 translational asr imposed by correction of
!                     the diagonal elements of the dynamical matrix)
!                     - 'crystal': 3 translational asr imposed by optimized
!                     correction of the dyn. matrix (projection).
!                     - 'one-dim': 3 translational asr + 1 rotational asr
!                     imposed by optimized correction of the dyn. mat. (the
!                     rotation axis is the direction of periodicity; it
!                     will work only if this axis considered is one of
!                     the cartesian axis).
!                     - 'zero-dim': 3 translational asr + 3 rotational asr
!                     imposed by optimized correction of the dyn. mat.
!                     Note that in certain cases, not all the rotational asr
!                     can be applied (e.g. if there are only 2 atoms in a
!                     molecule or if all the atoms are aligned, etc.).
!                     In these cases the supplementary asr are cancelled
!                     during the orthonormalization procedure (see below).
!                     Finally, in all cases except 'no' a simple correction
!                     on the effective charges is performed (same as in the
!                     previous implementation).
!  axis    integer    indicates the rotation axis for a 1D system
!                     (1=Ox, 2=Oy, 3=Oz ; default =3)
!  lfroh   logical    .true. to calculate Frohlich coupling strength
!                     Note!!! Currently only designed for 3D materials
!                     (default: lfroh=.false.)
!  nmesh   integer    number of angular sampling points for q vector
!                     used for spherical averaging
!                     over both polar and azimuthal angle
!                     (default: nmesh=11)
!  lperm   logical    .true. to calculate Gamma-point mode contributions to
!                     dielectric permittivity tensor
!                     (default: lperm=.false.)
!  lplasma logical    .true. to calculate Gamma-point mode effective plasma 
!                     frequencies, automatically triggers lperm = .true. 
!                     (default: lplasma=.false.)
!  filout  character output file containing phonon frequencies and normalized
!                    phonon displacements (i.e. eigenvectors divided by the
!                    square root of the mass and then normalized; they are
!                    not orthogonal)
!                    (default: filout='dynmat.out')
!  fileig  character output file containing phonon frequencies and eigenvectors
!                    of the dynamical matrix (they are orthogonal)
!                    (default: fileig=' ')
!  filmol  character as above, in a format suitable for 'molden'
!                    (default: filmol='dynmat.mold')
!  filxsf  character as above, in axsf format suitable for xcrysden
!                    (default: filxsf='dynmat.axsf')
!  loto_2d logical set to .true. to activate two-dimensional treatment of LO-TO splitting.
!  lfroh_2d logical set to .true. to write the opt-in Q2D long-wavelength
!                    table fildyn.froh.q2d (Deng-Wu Q2D dipolar mode) and
!                    a zero-3D-coupling .froh companion.  See the
!                    write_q2d_table comments; q2d_s2 is the out-of-plane
!                    S^2 scalar hook (default 0.0).
!
  USE kinds, ONLY: DP
! USE mp,         ONLY : mp_bcast
! USE mp_global,  ONLY : mp_startup, mp_global_end
! USE mp_world,   ONLY : world_comm
  USE io_global,  ONLY : ionode, ionode_id, stdout
  USE environment, ONLY : environment_start, environment_end
  USE io_dyn_mat,  ONLY : read_dyn_mat_param, read_dyn_mat_header, &
                         read_dyn_mat, read_dyn_mat_tail
  USE constants,   ONLY : amu_ry, pi, tpi, fpi, eps8, &
                          RY_TO_CMM1, AU_PS, &
                          RYTOEV, BOHR_RADIUS_ANGS
  USE dynamical
  USE rigid,       ONLY: dyndiag, nonanal
  !
  implicit none
  integer, parameter :: ntypx = 10
  character(len=256):: fildyn, filout, filmol, filxsf, fileig
  character(len=6) :: atm(ntypx)
  character(len=10) :: asr
  logical :: lread, gamma_, gamma, loto_2d, lfroh_2d
  real(DP) :: q2d_s2
  complex(DP), allocatable :: z(:,:)
  real(DP) :: amass(ntypx), amass_(ntypx), eps0(3,3), qeq, inveps(3,3), a0, omega, &
       at(3,3), bg(3,3), q(3), q_(3), buffer
  real(DP), allocatable :: w2(:)
  integer :: nat, na, nt, ntyp, iout, axis, nspin_mag, ios, i, j
  real(DP) :: celldm(6)
  logical :: xmldyn, lrigid, lraman, lperm, lplasma, lfroh
  logical, external :: has_xml
  integer :: ibrav, nqs
  integer, allocatable :: itau(:)
  ! number of uniform sampling over theta and phi
  integer :: nmesh
  ! direction vector of q, angle theta and phi in spherical coordinates
  real(DP) :: qhat(3), theta, phi, dx, dy, si, sj
  ! uniform sampling over theta and phi for simpson integration
  real(DP), allocatable :: q2gl2_theta_phi(:,:,:), w_theta_phi(:,:,:)
  ! raw (unweighted) directional vertices/frequencies for .froh.qdir
  real(DP), allocatable :: q2gl2_dir(:,:,:), w_dir(:,:), tmp_dir(:,:)
  ! spherical averaged |q|^2|g^l|^2
  real(DP), allocatable :: q2gl2(:), wavg(:)
  ! uniform sampling over theta and phi for simpson integration
  real(DP), allocatable :: inveps_r_theta_phi(:,:,:)
  ! spherical averaged inverse eps_r
  real(DP), allocatable :: inveps_r(:)
  ! per-direction raw diagonalization results for the OpenMP precompute pass
  real(DP), allocatable :: w2_s(:,:,:), inveps_s(:,:,:,:)
  complex(DP), allocatable :: z_s(:,:,:,:)
  ! work space for dynamic matrix
  complex(DP), allocatable :: dyn_work(:,:,:,:)
  ! work space for matching branch by similarity
  complex(DP), allocatable :: tmp_z(:,:)
  real(DP), allocatable :: abs_similarity(:,:), tmp_w2(:)
  logical, allocatable :: mask(:)
  integer :: location(1), nu, nv
  namelist /input/ amass, asr, axis, fildyn, filout, filmol, filxsf, &
                   fileig, lperm, lplasma, q, loto_2d, lfroh, nmesh, &
                   lfroh_2d, q2d_s2
  INTRINSIC sin, cos
  !
  ! Pass 1 (below) diagonalizes all angular samples with OpenMP; pass 2
  ! matches eigenvectors in the original serial direction order; pass 3
  ! evaluates the Frohlich vertices/Simpson weights with OpenMP.
  !
! CALL mp_startup()
! CALL environment_start('FROHLICH')
  !
  IF (ionode) CALL input_from_file ( )
  !
  asr  = 'no'
  axis = 3
  fildyn='matdyn'
  filout='dynmat.out'
  filmol='dynmat.mold'
  filxsf='dynmat.axsf'
  fileig=' '
  amass(:)=0.0d0
  q(:)=0.0d0
  lperm=.false.
  lplasma=.false.
  lfroh=.false.
  loto_2d=.false.
  lfroh_2d=.false.
  q2d_s2=0.0d0
  nmesh = 11
  !
  IF (ionode) read (5,input, iostat=ios)
  ! for simpson, nmesh should be odd
  nmesh = (nmesh / 2) * 2 + 1

! CALL mp_bcast(ios, ionode_id, world_comm)
  CALL errore('dynmat', 'reading input namelist', ABS(ios))
  !
! CALL mp_bcast(asr,ionode_id, world_comm)
! CALL mp_bcast(axis,ionode_id, world_comm)
! CALL mp_bcast(amass,ionode_id, world_comm)
! CALL mp_bcast(fildyn,ionode_id, world_comm)
! CALL mp_bcast(filout,ionode_id, world_comm)
! CALL mp_bcast(filmol,ionode_id, world_comm)
! CALL mp_bcast(fileig,ionode_id, world_comm)
! CALL mp_bcast(filxsf,ionode_id, world_comm)
! CALL mp_bcast(q,ionode_id, world_comm)
! CALL mp_bcast(nmesh,ionode_id, world_comm)
  !
  IF (ionode) inquire(file=fildyn,exist=lread)
! CALL mp_bcast(lread, ionode_id, world_comm)
  IF (lread) THEN
     IF (ionode) WRITE(6,'(/5x,a,a)') 'Reading Dynamical Matrix from file '&
                                     , TRIM(fildyn)
  ELSE
     CALL errore('dynmat', 'File '//TRIM(fildyn)//' not found', 1)
  END IF
  !
  ntyp = ntypx ! avoids spurious out-of-bound errors
  xmldyn=has_xml(fildyn)
  IF (xmldyn) THEN
     CALL read_dyn_mat_param(fildyn,ntyp,nat)
     ALLOCATE (m_loc(3,nat))
     ALLOCATE (tau(3,nat))
     ALLOCATE (ityp(nat))
     ALLOCATE (zstar(3,3,nat))
     ALLOCATE (dchi_dtau(3,3,3,nat) )
     CALL read_dyn_mat_header(ntyp, nat, ibrav, nspin_mag, &
             celldm, at, bg, omega, atm, amass_, tau, ityp, &
             m_loc, nqs, lrigid, eps0, zstar, lraman, dchi_dtau)
     IF (nqs /= 1) CALL errore('dynmat','only q=0 matrix allowed',1)
     a0=celldm(1) ! define alat
     ALLOCATE (dyn(3,3,nat,nat) )
     CALL read_dyn_mat(nat,1,q_,dyn(:,:,:,:))
     CALL read_dyn_mat_tail(nat)
     IF(asr.ne.'no') THEN
         CALL set_asr ( asr, axis, nat, tau, dyn, zstar )
     END IF
     IF (ionode) THEN
        DO nt=1, ntyp
           IF (amass(nt) <= 0.0d0) amass(nt)=amass_(nt)
        END DO
     END IF
  ELSE
     IF (ionode) THEN
        CALL readmat2 ( fildyn, asr, axis, nat, ntyp, atm, a0, &
                        at, omega, amass_, eps0, q_ )
        DO nt=1, ntyp
           IF (amass(nt) <= 0.0d0) amass(nt)=amass_(nt)/amu_ry
        END DO
     END IF
  ENDIF
  !
  IF (ionode) THEN
     !
     ! from now on, execute on a single processor
     !
     gamma_ = ( abs( q_(1)**2+q_(2)**2+q_(3)**2 ) < 1.0d-8 )
     gamma  = ( abs( q (1)**2+q (2)**2+q (3)**2 ) < 1.0d-8 )
     !
     IF (gamma_ .and. lfroh .and. gamma .and. lfroh_2d) THEN
        CALL write_q2d_table(nat, ntyp, amass, ityp, dyn, tau, zstar, &
             eps0, at, bg, omega, a0, fildyn, q2d_s2)
     ELSE IF (gamma_ .and. lfroh .and. gamma) THEN
        ALLOCATE (q2gl2_theta_phi(3*nat,nmesh,nmesh) )
        ALLOCATE (w_theta_phi(3*nat,nmesh,nmesh) )
        ALLOCATE (q2gl2_dir(3*nat,nmesh,nmesh) )
        ALLOCATE (w_dir(nmesh,nmesh), tmp_dir(nmesh,nmesh) )
        ALLOCATE (inveps_r_theta_phi(1,nmesh,nmesh) )
        ALLOCATE (q2gl2(3*nat) )
        ALLOCATE (wavg(3*nat) )
        ALLOCATE (inveps_r(1) )
        ALLOCATE (abs_similarity(3*nat,3*nat) )
        ALLOCATE (mask(3*nat) )
        ALLOCATE (tmp_w2(3*nat) )
        ALLOCATE (itau(nat))
        DO na=1,nat
           itau(na)=na
        END DO
        ALLOCATE ( z_s(3*nat,3*nat,nmesh,nmesh) )
        ALLOCATE ( w2_s(3*nat,nmesh,nmesh) )
        ALLOCATE ( inveps_s(3,3,nmesh,nmesh) )
        dy = pi  / dble(nmesh-1)
        dx = tpi / dble(nmesh-1)

        ! Pass 1: diagonalize every direction independently in parallel.
        ! The raw eigenvectors/eigenvalues are stored so that the serial
        ! similarity matching below preserves the original traversal order.
        !$omp parallel default(shared) &
        !$omp private(phi, theta, qhat, qeq, inveps, nu, nv, &
        !$omp         dyn_work, z, w2)
        allocate(dyn_work(3,3,nat,nat), z(3*nat,3*nat), w2(3*nat))
        !$omp do collapse(2) schedule(dynamic,1)
        DO i = 1, nmesh ! sampling phi
           DO j = 1, nmesh ! sampling theta
              phi = dy * dble(i-1)
              theta = dx * dble(j-1)
              ! generate direction vector \hat{q}
              qhat(1) = cos(theta) * sin(phi)
              qhat(2) = sin(theta) * sin(phi)
              qhat(3) =              cos(phi)
              qeq = (qhat(1)*(eps0(1,1)*qhat(1)+eps0(1,2)*qhat(2)+eps0(1,3)*qhat(3))+      &
                    &qhat(2)*(eps0(2,1)*qhat(1)+eps0(2,2)*qhat(2)+eps0(2,3)*qhat(3))+      &
                    &qhat(3)*(eps0(3,1)*qhat(1)+eps0(3,2)*qhat(2)+eps0(3,3)*qhat(3)))/     &
                    &(qhat(1)**2 + qhat(2)**2 + qhat(3)**2)
              DO nu = 1, 3
                 DO nv = 1, 3
                    inveps(nv,nu) = qhat(nv)*qhat(nu)/qeq/qeq/(qhat(1)**2+qhat(2)**2+qhat(3)**2)
                 END DO
              END DO
              inveps_s(:,:,j,i) = inveps
              inveps_r_theta_phi(1,j,i) = sin(phi)/qeq
              dyn_work = dyn
              ! add nonanalytical part and diagonalize
              CALL nonanal ( nat, nat, itau, eps0, qhat, zstar, omega, dyn_work )
              CALL dyndiag(nat,ntyp,amass,ityp,dyn_work,w2,z)
              z_s(:,:,j,i) = z
              w2_s(:,j,i) = w2
           END DO ! sampling theta
        END DO ! sampling phi
        !$omp end do
        deallocate(dyn_work, z, w2)
        !$omp end parallel
        ALLOCATE ( z(3*nat,3*nat), w2(3*nat) )

        ! Pass 2: serial mode matching in the original (phi,theta) order.
        ! This is the only phase with a carried dependency (matching to the
        ! previous direction); the expensive diagonalizations were above.
        DO i = 1, nmesh
           DO j = 1, nmesh
              z = z_s(:,:,j,i)
              w2 = w2_s(:,j,i)
              IF (.NOT.ALLOCATED(tmp_z)) THEN
                 ALLOCATE(tmp_z(3*nat,3*nat))
              ELSE
                 abs_similarity = ABS ( MATMUL ( CONJG( TRANSPOSE(z)), tmp_z ) )
                 mask(:) = .true.
                 DO na=1,3*nat
                    location = maxloc( abs_similarity(:,na), mask(:) )
                    mask(location(1)) = .false.
                    tmp_w2(na) = w2(location(1))
                    tmp_z(:,na) = z(:,location(1))
                 END DO
                 w2(:) = tmp_w2(:)
                 z(:,:)= tmp_z(:,:)
              END IF
              tmp_z(:,:) = z(:,:)
              z_s(:,:,j,i) = z
              w2_s(:,j,i) = w2
           END DO
        END DO

        ! Pass 3: mode effective charges / Fröhlich vertices and angular
        ! Simpson weights are independent once the mode order is fixed.
        !$omp parallel do collapse(2) schedule(dynamic,1) default(shared) &
        !$omp private(phi, na)
        DO i = 1, nmesh
           DO j = 1, nmesh
              phi = dy * dble(i-1)
              CALL polar_mode_vertex_samp(nat,inveps_s(:,:,j,i), &
                   z_s(:,:,j,i),zstar,w2_s(:,j,i),omega,q2gl2_theta_phi(:,j,i))
              q2gl2_dir(:,j,i) = q2gl2_theta_phi(:,j,i)
              DO na = 1,3*nat
                 IF (w2_s(na,j,i) > eps8) THEN
                    w_theta_phi(na,j,i)     = sqrt(w2_s(na,j,i)) * sin(phi)
                    q2gl2_theta_phi(na,j,i) = q2gl2_theta_phi(na,j,i) * sin(phi)
                 ELSE
                    w_theta_phi(na,j,i)     = -sqrt(abs(w2_s(na,j,i))) * sin(phi)
                    q2gl2_theta_phi(na,j,i) = 0.d0
                    q2gl2_dir(na,j,i)       = 0.d0
                 END IF
              END DO
           END DO
        END DO
        !$omp end parallel do
        DEALLOCATE ( z_s, inveps_s )
        call simp2(3*nat, nmesh, nmesh, q2gl2_theta_phi, dx, dy, q2gl2)
        call simp2(3*nat, nmesh, nmesh, w_theta_phi,     dx, dy, wavg)
        call simp2(1    , nmesh, nmesh, inveps_r_theta_phi, dx, dy, inveps_r)
        q2gl2 = q2gl2 / fpi
        wavg  = wavg  / fpi
        inveps_r  = inveps_r / fpi
        !
        ! sort according to wavg; keep direction-resolved arrays in the same
        ! mode order so the .froh and .froh.qdir records are interchangeable.
        DO na = 1, 3*nat
           location(1)        = minloc(wavg(na:3*nat),dim=1) + na - 1
           buffer             = wavg(na)
           wavg(na)           = wavg(location(1))
           wavg(location(1))  = buffer
           buffer             = q2gl2(na)
           q2gl2(na)          = q2gl2(location(1))
           q2gl2(location(1)) = buffer
           if (location(1) /= na) then
              tmp_dir = q2gl2_dir(na,:,:)
              q2gl2_dir(na,:,:) = q2gl2_dir(location(1),:,:)
              q2gl2_dir(location(1),:,:) = tmp_dir
              tmp_dir = w2_s(na,:,:)
              w2_s(na,:,:) = w2_s(location(1),:,:)
              w2_s(location(1),:,:) = tmp_dir
           end if
        END DO
        !
        WRITE(6,*)
        WRITE(6,'("# mode    freq             |q|^2|g^l|^2           rate")')
        WRITE(6,'("#        [cm^-1]          [eV^2 Ang^{-2}]         THz")')
        OPEN (unit=20,file=TRIM(fildyn)//'.froh',status='unknown',form='formatted')
        WRITE(20,'("# mode    freq             |q|^2|g^l|^2           rate")')
        WRITE(20,'("#        [cm^-1]          [eV^2 Ang^{-2}]         THz")')
        DO na = 1, 3*nat
           IF (wavg(na) > 1.d-4) THEN
              WRITE(6,'(i5,f14.6,2e22.10)') na,wavg(na)*RY_TO_CMM1, &
                     q2gl2(na) * RYTOEV**2 / BOHR_RADIUS_ANGS**2, & 
                     q2gl2(na) *omega /pi /sqrt(4.0d0*wavg(na)) / ( exp(wavg(na)/0.026*RYTOEV) -1.0)/ AU_PS / 2.0
              WRITE(20,'(i5,f14.6,2e22.10)') na,wavg(na)*RY_TO_CMM1, &
                     q2gl2(na) * RYTOEV**2 / BOHR_RADIUS_ANGS**2, & 
                     q2gl2(na) *omega /pi /sqrt(4.0d0*wavg(na)) / ( exp(wavg(na)/0.026*RYTOEV) -1.0)/ AU_PS / 2.0
           ELSE
              WRITE(6,'(i5,f14.6,2e22.10)') na,wavg(na)*RY_TO_CMM1, &
                     q2gl2(na) * RYTOEV**2 / BOHR_RADIUS_ANGS**2, & 
                     0.0
              WRITE(20,'(i5,f14.6,2e22.10)') na,wavg(na)*RY_TO_CMM1, &
                     q2gl2(na) * RYTOEV**2 / BOHR_RADIUS_ANGS**2, & 
                     0.0
           END IF
        END DO
        WRITE(20,'(a)') 'eps_r'
        WRITE(20,'(f14.6)') 1.d0/inveps_r(1)
        CLOSE(unit=20)
        !
        ! Optional q-direction-resolved table used by epic.x/tau.epic.x.
        ! It contains the same directional modes as the spherical average,
        ! together with Simpson solid-angle weights (normalized to 1).
        ! The old .froh file remains the spherical-average fallback.
        OPEN (unit=21,file=TRIM(fildyn)//'.froh.qdir',status='unknown',form='formatted')
        WRITE(21,'(a)') '# EPIC STAR frohlich qdir v1'
        WRITE(21,'(2i8)') nmesh*nmesh, 3*nat
        DO i = 1, nmesh
           phi = dy * dble(i-1)
           DO j = 1, nmesh
              theta = dx * dble(j-1)
              qhat(1) = cos(theta) * sin(phi)
              qhat(2) = sin(theta) * sin(phi)
              qhat(3) =              cos(phi)
              si = 2.d0
              if (i == 1 .or. i == nmesh) then
                 si = 1.d0
              else if (mod(i-1,2) == 1) then
                 si = 4.d0
              end if
              sj = 2.d0
              if (j == 1 .or. j == nmesh) then
                 sj = 1.d0
              else if (mod(j-1,2) == 1) then
                 sj = 4.d0
              end if
              w_dir(j,i) = (si*dy/3.d0)*(sj*dx/3.d0) * sin(phi) / fpi
              WRITE(21,'(3f18.8,3f18.8)') qhat(1),qhat(2),qhat(3),w_dir(j,i),theta,phi
              DO na = 1, 3*nat
                 IF (w2_s(na,j,i) > eps8) THEN
                    WRITE(21,'(2f18.8)') sqrt(w2_s(na,j,i))*RY_TO_CMM1, &
                         q2gl2_dir(na,j,i)*RYTOEV**2/BOHR_RADIUS_ANGS**2
                 ELSE
                    WRITE(21,'(2f18.8)') 0.d0, 0.d0
                 END IF
              END DO
           END DO
        END DO
        CLOSE(unit=21)
        DEALLOCATE (w2_s)
     ELSE
        IF (gamma_ .and. .not.loto_2d) THEN
           ALLOCATE (itau(nat))
           DO na=1,nat
              itau(na)=na
           END DO
           CALL nonanal ( nat, nat, itau, eps0, q, zstar, omega, dyn )
           DEALLOCATE (itau)
        END IF
        !
        ALLOCATE ( z(3*nat,3*nat), w2(3*nat) )
        CALL dyndiag(nat,ntyp,amass,ityp,dyn,w2,z)
        !
        IF (filout.eq.' ') then
           iout=6
        ELSE
           iout=4
           OPEN (unit=iout,file=filout,status='unknown',form='formatted')
        END IF
        CALL writemodes(nat,q_,w2,z,iout)
        IF(iout .ne. 6) close(unit=iout)
        IF (fileig .ne. ' ') THEN
          OPEN (unit=15,file=TRIM(fileig),status='unknown',form='formatted')
          CALL write_eigenvectors (nat,ntyp,amass,ityp,q_,w2,z,15)
          CLOSE (unit=15)
        ENDIF
        CALL writemolden (filmol, gamma_, nat, atm, a0, tau, ityp, w2, z)
        CALL writexsf (filxsf, gamma_, nat, atm, a0, at, tau, ityp, z)
        IF (gamma_) THEN 
           CALL RamanIR (nat, omega, w2, z, zstar, eps0, dchi_dtau)
           IF (lperm .OR. lplasma) THEN
               CALL polar_mode_permittivity(nat,eps0,z,zstar,w2,omega, &
                                            lplasma)
               IF ( ABS( q(1)**2+q(2)**2+q(3)**2 ) > 1.0d-8 ) &
                  WRITE(6,'(5x,a)') 'BEWARE: phonon contribution to &
                  & permittivity computed with TO-LO splitting'
           ENDIF
           IF (lfroh .and. .not. gamma) THEN
               qeq = (q(1)*(eps0(1,1)*q(1)+eps0(1,2)*q(2)+eps0(1,3)*q(3))+      &
                    & q(2)*(eps0(2,1)*q(1)+eps0(2,2)*q(2)+eps0(2,3)*q(3))+      &
                    & q(3)*(eps0(3,1)*q(1)+eps0(3,2)*q(2)+eps0(3,3)*q(3))) /    &
                    &(q(1)**2 + q(2)**2 + q(3)**2)
               DO nu = 1, 3
                  DO nv = 1, 3
                     inveps(nv,nu) = q(nv)*q(nu)/qeq/qeq/(q(1)**2+q(2)**2+q(3)**2)
                  END DO
               END DO
               CALL polar_mode_vertex_prt(nat,inveps,z,zstar,w2,omega)
           ENDIF
        ENDIF
     ENDIF
  ENDIF
  !
  IF (xmldyn) THEN
     DEALLOCATE (m_loc)
     DEALLOCATE (tau)
     DEALLOCATE (ityp)
     DEALLOCATE (zstar)
     DEALLOCATE (dchi_dtau)
     DEALLOCATE (dyn)
  ENDIF
  !
! CALL environment_end('FROHLICH')
  !
! CALL mp_global_end()
  !
end program frohlich
!
!----------------------------------------------------------------------
! write_q2d_table: write the 2D polar (Q2D) mode table of Deng et al.,
! arXiv:2010.02437, for the long-wavelength limit q_parallel -> 0.
!
! The table contains:
!   - slab area A and effective thickness c = Omega/A in Angstrom;
!   - the in-plane 2D polarizability alpha_2D = c*(eps_inf - 1)/(4*pi)
!     in Angstrom (Cartesian 3x3, projected to the slab plane);
!   - mode frequency and q->0 dipolar strengths |g_Q2D|^2 (eV^2) for the
!     in-plane (average over q_hat) and out-of-plane (S=1) mode effective
!     charges.  s2 is the user-selected out-of-plane overlap factor S^2
!     (default 0; a full wavefunction S table can set it later).
!
! This is intentionally a separate file from the 3D .froh/.froh.qdir
! records.  The legacy .froh record is written with zero 3D coupling so
! that tau.epic.x does not add a 3D Frohlich rate on top of a Q2D run.
!----------------------------------------------------------------------
subroutine write_q2d_table(nat, ntyp, amass, ityp, dyn, tau, zstar, &
     eps0, at, bg, omega, a0, fildyn, q2d_s2)
  use kinds, only : dp
  use constants, only : pi, tpi, fpi, e2, eps8, amu_ry, ry_to_cmm1, &
                        rytoev, bohr_radius_angs
  use rigid, only : dyndiag
  implicit none
  integer, intent(in) :: nat, ntyp, ityp(nat)
  real(dp), intent(in) :: amass(ntyp), tau(3,nat), zstar(3,3,nat)
  real(dp), intent(in) :: eps0(3,3), at(3,3), bg(3,3), omega, a0, q2d_s2
  complex(dp), intent(in) :: dyn(3,3,nat,nat)
  character(len=256), intent(in) :: fildyn
  integer :: i, j, k, ia, imode, na, nmodes, loc
  real(dp) :: a1(3), a2(3), a3(3), avec(3), nhat(3), pmat(3,3)
  real(dp) :: a_norm, area_bohr2, c_bohr, eps_plane(3,3), alpha2d(3,3)
  real(dp) :: alpha_ang(3,3), c_ang, area_ang2, w2n, w2mode
  real(dp) :: meffc(3), m_norm, m2, m_plane2, factor, q2d_in, q2d_out
  real(dp) :: freq_cm, eps_avg
  real(dp), allocatable :: w2(:), w2s(:), c2in(:), c2out(:), meffcs(:,:)
  complex(dp), allocatable :: z(:,:)
  integer, allocatable :: order(:)
  logical :: uses(3*nat)
  real(dp), external :: ddot

  nmodes = 3*nat
  allocate(w2(nmodes), w2s(nmodes), c2in(nmodes), c2out(nmodes), &
           meffcs(3,nmodes), order(nmodes), z(nmodes,nmodes))
  call dyndiag(nat, ntyp, amass, ityp, dyn, w2, z)

  ! Slab geometry: the first two lattice vectors define the layer plane.
  a1 = at(:,1) * a0
  a2 = at(:,2) * a0
  a3 = at(:,3) * a0
  avec = (/ a1(2)*a2(3)-a1(3)*a2(2), &
            a1(3)*a2(1)-a1(1)*a2(3), &
            a1(1)*a2(2)-a1(2)*a2(1) /)
  a_norm = sqrt(dot_product(avec,avec))
  if (a_norm <= 1.0d-8) then
    write(0,'("Q2D: degenerate in-plane cell vectors; cannot form slab area")')
    stop 1
  end if
  nhat = avec / a_norm
  area_bohr2 = a_norm
  c_bohr = omega / area_bohr2
  if (c_bohr <= 1.0d-8) then
    c_bohr = abs(dot_product(a3, nhat))
  end if
  if (c_bohr <= 1.0d-8) then
    write(0,'("Q2D: zero slab height; check at/omega in dynamical matrix file")')
    stop 1
  end if
  do i = 1, 3
    do j = 1, 3
      pmat(i,j) = -nhat(i)*nhat(j)
    end do
    pmat(i,i) = pmat(i,i) + 1.0d0
  end do
  eps_plane = matmul(pmat, matmul(eps0, pmat))
  alpha2d = (c_bohr/(4.0d0*pi)) * (eps_plane - pmat)
  alpha_ang = alpha2d * bohr_radius_angs
  c_ang = c_bohr * bohr_radius_angs
  area_ang2 = area_bohr2 * bohr_radius_angs**2

  do imode = 1, nmodes
    meffc = 0.0d0
    do i = 1, 3
      do ia = 1, nat
        do j = 1, 3
          meffc(i) = meffc(i) + zstar(i,j,ia) * &
               real(z(3*(ia-1)+j, imode), dp) * sqrt(AMU_RY)
        end do
      end do
    end do
    m_norm = dot_product(meffc, nhat)
    m2 = dot_product(meffc, meffc)
    m_plane2 = max(0.0d0, m2 - m_norm*m_norm)
    if (w2(imode) > eps8) then
      factor = (tpi*e2/area_bohr2)**2 / AMU_RY / 2.0d0 / &
               sqrt(w2(imode)) * RYTOEV**2
      q2d_in = factor * 0.5d0 * m_plane2
      q2d_out = factor * m_norm**2
    else
      q2d_in = 0.0d0
      q2d_out = 0.0d0
    end if
    ! The table is written in ascending frequency order; this matches the
    ! q=0 dynamical-matrix mode order used by ph.x/epa.k.
    w2s(imode) = w2(imode)
    c2in(imode) = q2d_in
    c2out(imode) = q2d_out
    meffcs(:,imode) = meffc
    order(imode) = imode
  end do
  uses = .false.
  do na = 1, nmodes
    loc = 0
    w2n = huge(1.0d0)
    do imode = 1, nmodes
      if (.not. uses(imode)) then
        if (w2s(imode) < w2n) then
          w2n = w2s(imode)
          loc = imode
        end if
      end if
    end do
    if (loc == 0) exit
    uses(loc) = .true.
    order(na) = loc
  end do

  eps_avg = 0.5d0 * (eps_plane(1,1) + eps_plane(2,2) + eps_plane(3,3))
  if (eps_avg <= 1.0d0) eps_avg = 1.0d0
  open(20, file=trim(fildyn)//'.froh', status='replace', form='formatted')
  write(20,'("# mode    freq             |q|^2|g^l|^2           rate")')
  write(20,'("#        [cm^-1]          [eV^2 Ang^{-2}]         THz")')
  do na = 1, nmodes
    imode = order(na)
    w2mode = w2s(imode)
    if (w2mode > eps8) then
      freq_cm = sqrt(w2mode) * RY_TO_CMM1
    else
      freq_cm = 0.0d0
    end if
    write(20,'(i5,f14.6,2e22.10)') na, freq_cm, 0.0d0, 0.0d0
  end do
  write(20,'(a)') 'eps_r'
  write(20,'(f14.6)') eps_avg
  close(20)

  open(21, file=trim(fildyn)//'.froh.q2d', status='replace', form='formatted')
  write(21,'(a)') '# EPIC STAR frohlich q2d v1'
  write(21,'(i8,2f18.8)') nmodes, area_ang2, c_ang
  do i = 1, 3
    write(21,'(3f18.8)') (alpha_ang(i,j), j=1,3)
  end do
  do na = 1, nmodes
    imode = order(na)
    w2mode = w2s(imode)
    if (w2mode > eps8) then
      freq_cm = sqrt(w2mode) * RY_TO_CMM1
    else
      freq_cm = 0.0d0
    end if
    write(21,'(4f18.8)') freq_cm, c2in(imode), c2out(imode), q2d_s2
  end do
  close(21)

  write(6,'(/5x,a)') 'Q2D polar table written: '//trim(fildyn)//'.froh.q2d'
  write(6,'(5x,a,f14.6,a,f14.6,a,f14.6)') 'area = ', area_ang2, &
       ' Ang^2, c = ', c_ang, ' Ang, eps_plane(avg) = ', eps_avg
  write(6,'(5x,a,f14.6,a)') 'alpha2D trace = ', alpha_ang(1,1)+alpha_ang(2,2)+alpha_ang(3,3), ' Ang'
  if (abs(q2d_s2) <= 1.0d-12) then
    write(6,'(5x,a)') 'Q2D out-of-plane S contribution is disabled (q2d_s2=0); set q2d_s2 or a wavefunction S table for a quantitative out-of-plane model'
  end if
  deallocate(w2, w2s, c2in, c2out, meffcs, order, z)
end subroutine write_q2d_table

!----------------------------------------------------------------------
! polar_mode_vertex_samp: compute the mode-resolved long-range Frohlich
! vertex |q|^2 |g^L|^2 using mode effective charges and the angularly
! averaged inverse dielectric dyadic.  Inputs use QE Rydberg/atomic units;
! q2gl2 is accumulated before the outer spherical average.
!----------------------------------------------------------------------
subroutine polar_mode_vertex_samp( nat, inveps, z, zstar, w2, omega, q2gl2)
  !----------------------------------------------------------------------

  !
  ! Algorithm from Fennie and Rabe, Phys. Rev. B 68, 184111 (2003)
  !
  USE kinds, ONLY: DP
  USE constants, ONLY :fpi, eps8, e2, &
                       AMU_RY, RY_TO_CMM1, &
                       RYTOEV, BOHR_RADIUS_ANGS
  implicit none
  !number of atoms
  integer, intent(in) :: nat
 
  !angular averaged dyadic \hat{q}\hat{q} / (\hat{q} \cdot \epsilon^\inf \cdot \hat{q})
  real(DP), intent(in) :: inveps(3,3)
 
  !displacement eigenvectors
  complex(DP), intent(in) :: z(3*nat,3*nat)
 
  !born effective charges
  real(DP), intent(in) :: zstar(3,3,nat)
 
  !square of the phonon frequencies
  real(DP), intent(in) :: w2(3*nat)
 
  !cell volume
  real(DP), intent(in) :: omega
 
  !angular average times |q|^2
  ! |q|^2 (4 \pi)^{-1} \int d\theta d\phi sin(\phi) |g^L|^2
  real(DP), intent(out) :: q2gl2(3*nat)
 
  !mode index
  integer :: imode
 
  !atom index
  integer :: iat
 
  !atom vector component index
  integer :: iat_component
 
  !Cartesian direction indices
  integer :: i, j
 
  !mode effective charge
  real(DP) :: meffc(3)

  !Calculate contributions by mode
  DO imode = 1,3*nat
   
     ! Calculate the mode effective charge
     meffc = 0.0d0
     DO i = 1 , 3
        DO iat = 1 , nat
           DO j = 1, 3
              iat_component = 3*(iat-1) + j
 
              ! Equation (3) of Finnie and Rabe
              ! Rydberg units = (e / sqrt(2)) * Bohr
              meffc(i) = meffc(i) + zstar(i,j,iat)*z(iat_component,imode)* &
                                    sqrt(AMU_RY)
 
           END DO
        END DO
     END DO

     ! Calculate the spherical averaged Frohlich vertex
     q2gl2(imode) = 0.0d0
     IF (w2(imode) > eps8) THEN
        DO i = 1 , 3
           DO j = 1 , 3
              q2gl2(imode) = q2gl2(imode) + meffc(j) * inveps(j,i) * meffc(i)
           END DO
        END DO
        q2gl2(imode) = q2gl2(imode) * (fpi * e2 / omega)**2 / AMU_RY / 2.0 / sqrt(w2(imode))
     END IF
  END DO
  
end subroutine polar_mode_vertex_samp
!----------------------------------------------------------------------
! polar_mode_vertex_prt: print the mode effective charges and long-range
! Frohlich vertex for a specified q direction; this is the diagnostic
! counterpart of polar_mode_vertex_samp when q is not the angular average.
!----------------------------------------------------------------------
subroutine polar_mode_vertex_prt( nat, inveps, z, zstar, w2, omega)
  !----------------------------------------------------------------------

  !
  ! Algorithm from Fennie and Rabe, Phys. Rev. B 68, 184111 (2003)
  !
  USE kinds, ONLY: DP
  USE constants, ONLY :fpi, eps8, e2, &
                       AMU_RY, RY_TO_CMM1, &
                       RYTOEV, BOHR_RADIUS_ANGS
  implicit none
  !number of atoms
  integer, intent(in) :: nat
 
  !angular averaged dyadic \hat{q}\hat{q} / (\hat{q} \cdot \epsilon^\inf \cdot \hat{q})
  real(DP), intent(in) :: inveps(3,3)
 
  !displacement eigenvectors
  complex(DP), intent(in) :: z(3*nat,3*nat)
 
  !born effective charges
  real(DP), intent(in) :: zstar(3,3,nat)
 
  !square of the phonon frequencies
  real(DP), intent(in) :: w2(3*nat)
 
  !cell volume
  real(DP), intent(in) :: omega
 
  !mode index
  integer :: imode
 
  !atom index
  integer :: iat
 
  !atom vector component index
  integer :: iat_component
 
  !Cartesian direction indices
  integer :: i, j
 
  !mode effective charge
  real(DP) :: meffc(3)

  !frequency
  real(DP) :: freq
 
  !angular average times |q|^2
  ! |q|^2 (4 \pi)^{-1} \int d\theta d\phi sin(\phi) |g^L|^2
  real(DP) :: q2gl2(3*nat)
 
  WRITE(6,*)
  WRITE(6,'("# mode    freq           Z~*_x         Z~*_y         Z~*_z      &
            &   |q|^2|g^l|^2")')
  WRITE(6,'("#        [cm^-1]                  [e*Bohr/sqrt(2)]              &
            &  [eV^2 Ang^{-2}]")')
  
  !Calculate contributions by mode
  DO imode = 1,3*nat
   
     ! Calculate the mode effective charge
     meffc = 0.0d0
     DO i = 1 , 3
        DO iat = 1 , nat
           DO j = 1, 3
              iat_component = 3*(iat-1) + j
 
              ! Equation (3) of Finnie and Rabe
              ! Rydberg units = (e / sqrt(2)) * Bohr
              meffc(i) = meffc(i) + zstar(i,j,iat)*z(iat_component,imode)* &
                                    sqrt(AMU_RY)
 
           END DO
        END DO
     END DO

     ! Calculate the spherical averaged Frohlich vertex
     q2gl2(imode) = 0.0d0
     IF (w2(imode) > eps8) THEN
        DO i = 1 , 3
           DO j = 1 , 3
              q2gl2(imode) = q2gl2(imode) + meffc(j) * inveps(j,i) * meffc(i)
           END DO
        END DO
        q2gl2(imode) = q2gl2(imode) * (fpi * e2 / omega)**2 / AMU_RY  / 2.0 / sqrt(w2(imode))
     END IF
    
     !Mode frequency [units of sqrt(Ry)])
     freq = sqrt(abs(w2(imode)))
     IF (w2(imode) < 0.0_DP) freq = -freq
 
     !write out mode index, mode effective charges, 
     !          mode Frohlich vertex
     WRITE(6,'(i5,5f14.6)') imode,freq*RY_TO_CMM1,meffc(1),meffc(2),meffc(3), &
            (q2gl2(imode)) * RYTOEV**2 / BOHR_RADIUS_ANGS**2 
  END DO
  
end subroutine polar_mode_vertex_prt
!-----------------------------------------------------------------------
SUBROUTINE simp2(nlead, mesh1, mesh2, func, dx, dy, asum)
  !-----------------------------------------------------------------------
  ! simp2: two-dimensional Simpson integration over an odd-by-odd angular
  ! mesh.  func is sampled on (mesh1,mesh2); dx and dy are the theta/phi
  ! spacings.  The caller ensures nmesh is odd in the main program.
  !-----------------------------------------------------------------------
  !
  !     simpson's rule integration. 
  !
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER, INTENT(in) :: nlead, mesh1, mesh2
  real(DP), INTENT(in) :: dx, dy, func (nlead,mesh1,mesh2)
  real(DP), INTENT(out):: asum(nlead)
  !
  INTEGER :: i, j, k
  real(DP):: tmp_sum(nlead,mesh2)
  !
  asum = 0.0d0

  tmp_sum = 0.0d0
  DO i = 1, mesh2
     DO j = 2, mesh1 - 1, 2
        DO k = 1, nlead
           tmp_sum(k,i) = tmp_sum(k,i) + func(k,j-1,i) + 4.0d0 * func(k,j,i) + func(k,j+1,i)
        ENDDO
     ENDDO
  ENDDO
  DO i = 2, mesh2 - 1, 2
     DO k = 1, nlead
        asum(k) = asum(k) + tmp_sum(k,i-1) + 4.0d0 * tmp_sum(k,i) + tmp_sum(k,i+1)
     ENDDO
  ENDDO

  asum = asum * dx *dy / 9.0d0

  RETURN
END SUBROUTINE simp2
