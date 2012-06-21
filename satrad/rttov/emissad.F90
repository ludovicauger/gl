!+ adjoint of surface emissivity for *rt* calculation.
!
SUBROUTINE EMISSAD &
     !
  (knchpf, kchan, kprof, tausfc, tausfc_d, pems, pref, ksat,nstype_d,&
  xpath,snad2,cnad2,czen,czen2,szen2,surfw,surfw_d,ts,emis,ts_d,emis1_d,&
  PLANDFASTEM)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
  ! 
  ! Description:
  ! adjoint of:
  ! To set up surface emissivities for all channels and all
  ! profiles and compute microwave if desired
  !
  ! Method:
  ! ECMWF TECH MEM 176 + FASTEM REPORT
  ! RTTOV-6 IR surface emissivity report, V. Sherlock
  ! No adjoint for SSIREM as there is no tangent linear 
  !  (depend only on geometry)
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  ! 1         01/05/2000  Original code.
  ! 2         21/08/2000  Fastem v2 and Fastem-land added (Stephen English)
  !
  ! Code Description:
  !   Language:          Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
use yomlun2 , only : nulout
  USE CPARAM , ONLY : &
  ! Imported Parameter:
  jppf     ,&   ! Max no. profiles
  jplev  ,&     ! No. of pressure levels
  jpchpf ,&     ! Max no. of profs * chans used
  pi       ,&   ! Pi constant
  deg2rad  ! Degrees to radians conversion factor

  USE EMISMW , ONLY : &       
  ! Imported Array Variables with intent (in):
  emc,  &		! Emissivity model data
  mpol                  ! Polarisation of each channel       

  USE tovchn , ONLY : &
  ! imported arrays with intent (in):
  wvnum                 ! wavenumber in cm**-1

  USE MSUFRQ , ONLY : &
  ! Imported Array Variables with intent (in):
  freq                  ! Channel frequencies in ghz

  USE GRODY , ONLY : &
  ! Imported Array Variables with intent (in):
  plandfastem_d => plandfastem           ! Fastem microwave surface emissivity coefficients

  IMPLICIT NONE

  ! Subroutine arguments
  !       Scalar arguments with intent in:
  INTEGER(KIND=JPIM), INTENT(IN) :: knchpf       ! Number of processed radiances.
  INTEGER(KIND=JPIM), INTENT(IN) :: ksat         ! Satellite index

  !       Array arguments with intent in:
  INTEGER(KIND=JPIM),INTENT(IN)  :: kchan(knchpf)! Array of channel indices.
  INTEGER(KIND=JPIM),INTENT(IN)  :: kprof(knchpf)! Array of profile indices for each rad
  REAL(KIND=JPRB), INTENT(IN)    :: tausfc_d(knchpf)    ! Transmittances from surface to
                                              ! space
  REAL(KIND=JPRB), INTENT(INOUT) :: tausfc(knchpf)      ! Transmittances from surface to
                                              ! space
  REAL(KIND=JPRB),INTENT(INOUT)     :: pref(knchpf) ! Tangent linear of surface reflectivity
  REAL(KIND=JPRB),INTENT(INOUT)     :: pems(knchpf) ! increment of surface emissivities

 REAL(KIND=JPRB) :: xpath(jppf)  ! Secant of viewing path angle at surface
 REAL(KIND=JPRB) :: snad2(jppf)  ! Sine nadir angle squared
 REAL(KIND=JPRB) :: cnad2(jppf)  ! Cos nadir angle squared
 REAL(KIND=JPRB) :: czen(jppf)   ! Cosine zenith angle
 REAL(KIND=JPRB) :: czen2(jppf)  ! Cos zenith angle squared
 REAL(KIND=JPRB) :: szen2(jppf)  ! Sine zenith angle squared
 INTEGER(KIND=JPIM) :: nstype_d(jppf)   ! Surface type index; 1=sea, 2=land.
 REAL(KIND=JPRB)    :: surfw(jppf)    ! Surface windspeed m/s
 REAL(KIND=JPRB)    :: surfw_d(jppf)    ! Surface windspeed m/s
 REAL(KIND=JPRB) :: ts(jppf)          ! Surface skin temperature in K.
 REAL(KIND=JPRB) :: emis(jpchpf)      ! Surface emissivity
 REAL(KIND=JPRB) :: ts_d(jppf)          ! Surface skin temperature in K.
 REAL(KIND=JPRB) :: emis1_d(jpchpf)      ! Surface emissivity

  REAL(KIND=JPRB), INTENT(INOUT), DIMENSION(6,jppf) :: plandfastem

  ! Local parameters:
  REAL(KIND=JPRB), DIMENSION(3,5) ::  zvpol      ! zvpol and zhpol tell emiss
  REAL(KIND=JPRB), DIMENSION(3,5) ::  zhpol      ! how much v and h pol to use

  DATA zvpol / 0.5, 0.0, 0.0, &
               0.0, 0.0, 1.0, &
               0.0, 1.0, 0.0, &
               1.0, 0.0, 0.0, &
               0.0, 0.0, 0.0 /
  DATA zhpol / 0.5, 0.0, 0.0, &
               0.0, 1.0, 0.0, &
               0.0, 0.0, 1.0, &
               0.0, 0.0, 0.0, &
               1.0, 0.0, 0.0 /
  ! Local scalars:
  INTEGER(KIND=JPIM)   :: j	        ! channel loop indice
  INTEGER(KIND=JPIM)   :: jcof	        ! coefficient loop indice
  INTEGER(KIND=JPIM)   :: jcofm1	        ! coefficient loop indice - 1
  INTEGER(KIND=JPIM)   :: ichan		! channel number
  INTEGER(KIND=JPIM)   :: iprof		! profile number
  INTEGER(KIND=JPIM)   :: istype		! surface type  (=1 over ocean)
  INTEGER(KIND=JPIM)   :: ipol		! polarisation indice for zvpol and zhpol
				! == mpol +1
				!   1 average of vertical and horizontal
  				!   2 nominal vertical at nadir, rotating 
				!      with view angle
				!   3 nominal horizontal at nadir, rotating 
				!      with view angle
				!   4 vertical
  				!   5 horizontal
  INTEGER(KIND=JPIM)   :: ifastem_version  ! = 0 for fastem v2, 36 for fastem v1.
  REAL(KIND=JPRB)      :: wvnmcm1		! central wavenumber of channel
  REAL(KIND=JPRB)      :: freqghz2		! square of frequency
  REAL(KIND=JPRB)      :: sec		! secant angle (1/pcc)
  REAL(KIND=JPRB)      :: sec2		! square of ...

  ! forward model
  REAL(KIND=JPRB)      :: pts_d		! surface temp
  REAL(KIND=JPRB)      :: u10mps_d		! 10m wind speed
  REAL(KIND=JPRB)      :: tc_d		! surface tem. in Celsius
  REAL(KIND=JPRB)      :: tc2_d		! tc square
  REAL(KIND=JPRB)      :: tc3_d		! tc cubic
  REAL(KIND=JPRB)      :: u10mps2_d		! square of 10m wind speed
  REAL(KIND=JPRB)      :: usec_d		! u10mps*sec
  ! adjoint
  REAL(KIND=JPRB)      :: pts		! surface temp
  REAL(KIND=JPRB)      :: u10mps		! 10m wind speed
  REAL(KIND=JPRB)      :: tc		! surface tem. in Celsius
  REAL(KIND=JPRB)      :: tc2		! tc square
  REAL(KIND=JPRB)      :: tc3		! tc cubic
  REAL(KIND=JPRB)      :: u10mps2		! square of 10m wind speed

  ! double Debye formula variables
  ! forward model
  REAL(KIND=JPRB)      :: tau1_d		! 1st relaxation frequency
  REAL(KIND=JPRB)      :: tau2_d		! 2nd relaxation frequency
  REAL(KIND=JPRB)      :: del1_d		! intermediate Debye variable
  REAL(KIND=JPRB)      :: del2_d		! intermediate Debye variable
  REAL(KIND=JPRB)      :: einf_real_d	! Debye parameter Epsilon infinity
  REAL(KIND=JPRB)      :: den1_d		! intermediate Debye variable
  REAL(KIND=JPRB)      :: den2_d		! intermediate Debye variable
  REAL(KIND=JPRB)      :: den21_d		! intermediate Debye variable
  REAL(KIND=JPRB)      :: den22_d		! intermediate Debye variable
  REAL(KIND=JPRB)      :: perm_real_d	! permittivity (real part)
  REAL(KIND=JPRB)      :: perm_imag_d	! permittivity (imaginary part)
  REAL(KIND=JPRB)      :: perm_real1_d	!    .... real part
  REAL(KIND=JPRB)      :: perm_real2_d	!    .... real part
  REAL(KIND=JPRB)      :: perm_imag1_d	!    .... imaginary part
  REAL(KIND=JPRB)      :: perm_imag2_d	!    .... imaginary part
  REAL(KIND=JPRB)      :: rverts_d		! flat specular reflectivity (vertical)
  REAL(KIND=JPRB)      :: rhorzs_d		! flat specular reflectivity (horizontal)
  REAL(KIND=JPRB)      :: rvertsr_d		!    .... real part
  REAL(KIND=JPRB)      :: rvertsi_d		!    .... imaginary part
  REAL(KIND=JPRB)      :: rhorzsr_d		!    .... real part
  REAL(KIND=JPRB)      :: rhorzsi_d		!    .... imaginary part
  !
  REAL(KIND=JPRB)      :: expu_d           ! wind term for small scale corr.
  REAL(KIND=JPRB)      :: xcorr1_d		! correction small scale (Bragg scattering)
  REAL(KIND=JPRB)      :: rv_d		! modifyed reflectivity
  REAL(KIND=JPRB)      :: rh_d		! modifyed reflectivity
  REAL(KIND=JPRB)      :: evert_d		! vertical emissivity
  REAL(KIND=JPRB)      :: ehorz_d		! horizontal emissivity
  REAL(KIND=JPRB)      :: evertr_d		! effective rough ocean emissivity (vert.)
  REAL(KIND=JPRB)      :: ehorzr_d		! effective rough ocean emissivity (horiz.)
  REAL(KIND=JPRB)      :: ffoam_d		! fractional foam coverage
  REAL(KIND=JPRB)      :: opdpsfc_d        ! surface to space optical depth
  REAL(KIND=JPRB)      :: zroughv_d        ! ratio of cos of effective to zenith angles (vert) 
  REAL(KIND=JPRB)      :: zroughh_d        ! ratio of cos of effective to zenith angles (horz) 
  REAL(KIND=JPRB)      :: rvert_d		! reflectivity (vert.)
  REAL(KIND=JPRB)      :: rhorz_d		! reflectivity (horiz.)
  REAL(KIND=JPRB)      :: zreflmodv_d	! reflectivity decrease factor (horiz.)
  REAL(KIND=JPRB)      :: zreflmodh_d	! reflectivity decrease factor (vert.)
  REAL(KIND=JPRB)      :: variance_d       ! wave slope variance
  REAL(KIND=JPRB)      :: variance_s       ! stored value of unnormalised variance
  REAL(KIND=JPRB)      :: varm_d		! maximum wave slope variance
  ! additional land surface emissivity model parameters
  REAL(KIND=JPRB)      :: perm_static_d    ! static land permittivity
  REAL(KIND=JPRB)      :: perm_infinite_d  ! infinite frequency land permittivity
  REAL(KIND=JPRB)      :: freqr_d          ! relaxation frequency land
  REAL(KIND=JPRB)      :: small_rough_d    ! small scale roughness
  REAL(KIND=JPRB)      :: large_rough_d    ! large scale roughness
  REAL(KIND=JPRB)      :: qdepol_d         ! depolarisation
  REAL(KIND=JPRB)      :: delta_d          ! intermediate roughness parameter
  REAL(KIND=JPRB)      :: delta2_d         ! intermediate roughness parameter
  REAL(KIND=JPRB)      :: frat_d           ! ratio of frequency to relaxation frequency
  REAL(KIND=JPRB)      :: frat2_d          ! frat squared

  ! adjoint
  REAL(KIND=JPRB)      :: tau1		! 1st relaxation frequency
  REAL(KIND=JPRB)      :: tau2		! 2nd relaxation frequency
  REAL(KIND=JPRB)      :: del1		! intermediate Debye variable
  REAL(KIND=JPRB)      :: del2		! intermediate Debye variable
  REAL(KIND=JPRB)      :: einf_real	! Debye parameter Epsilon infinity
  REAL(KIND=JPRB)      :: fen		! intermediate Debye variable
  REAL(KIND=JPRB)      :: fen2		! intermediate Debye variable
  REAL(KIND=JPRB)      :: perm_real	! permittivity (real part)
  REAL(KIND=JPRB)      :: perm_imag	! permittivity (imaginary part)
  REAL(KIND=JPRB)      :: perm_real1	!    .... real part
  REAL(KIND=JPRB)      :: perm_real2	!    .... real part
  REAL(KIND=JPRB)      :: perm_imag1	!    .... imaginary part
  REAL(KIND=JPRB)      :: perm_imag2	!    .... imaginary part
  REAL(KIND=JPRB)      :: rverts		! flat specular reflectivity (vertical)
  REAL(KIND=JPRB)      :: rhorzs		! flat specular reflectivity (horizontal)
  REAL(KIND=JPRB)      :: rvertsr		!    .... real part
  REAL(KIND=JPRB)      :: rvertsi		!    .... imaginary part
  REAL(KIND=JPRB)      :: rhorzsr		!    .... real part
  REAL(KIND=JPRB)      :: rhorzsi		!    .... imaginary part
  !
  REAL(KIND=JPRB)      :: xcorr1		! correction small scale (Bragg scattering)
  REAL(KIND=JPRB)      :: rv		! modifyed reflectivity
  REAL(KIND=JPRB)      :: rh		! modifyed reflectivity
  REAL(KIND=JPRB)      :: evertr		! effective rough ocean emissivity (vert.)
  REAL(KIND=JPRB)      :: ehorzr		! effective rough ocean emissivity (horiz.)
  REAL(KIND=JPRB)      :: evert		! polarised emissivity (vert.)
  REAL(KIND=JPRB)      :: ehorz		! polarised emissivity (horiz.)
  REAL(KIND=JPRB)      :: ffoam		! fractional foam coverage
  REAL(KIND=JPRB)      :: opdpsfc		! surface to space optical depth
  REAL(KIND=JPRB)      :: zroughv          ! ratio of cos of effective to zenith angles (vert) 
  REAL(KIND=JPRB)      :: zroughh          ! ratio of cos of effective to zenith angles (horz) 
  REAL(KIND=JPRB)      :: rvert		! reflectivity (vert.)
  REAL(KIND=JPRB)      :: rhorz		! reflectivity (horiz.)
  REAL(KIND=JPRB)      :: zreflmodv	! reflectivity decrease factor (horiz.)
  REAL(KIND=JPRB)      :: zreflmodh	! reflectivity decrease factor (vert.)
  REAL(KIND=JPRB)      :: variance		! wave slope variance
  REAL(KIND=JPRB)      :: varm		! maximum wave slope variance
  ! additional land surface emissivity model parameters
  REAL(KIND=JPRB)      :: perm_static      ! static land permittivity
  REAL(KIND=JPRB)      :: perm_infinite    ! infinite frequency land permittivity
  REAL(KIND=JPRB)      :: freqr            ! relaxation frequency land
  REAL(KIND=JPRB)      :: small_rough      ! small scale roughness
  REAL(KIND=JPRB)      :: large_rough      ! large scale roughness
  REAL(KIND=JPRB)      :: qdepol           ! depolarisation
  REAL(KIND=JPRB)      :: den1             ! fen2 plus one
  REAL(KIND=JPRB)      :: delta            ! intermediate roughness parameter
  REAL(KIND=JPRB)      :: delta2           ! intermediate roughness parameter
  REAL(KIND=JPRB)      :: frat             ! ratio of frequency to relaxation frequency
  REAL(KIND=JPRB)      :: frat2            ! frat squared

  REAL(KIND=JPRB) :: freqghz     ! Observation frequency in ghz
  REAL(KIND=JPRB) :: pcc         ! Cosine of zenith angle
  REAL(KIND=JPRB) :: pc2         ! Square cosine of zenith angle
  REAL(KIND=JPRB) :: ps2         ! Square sine of zenith angle

  ! FASTEM complex variables
  ! forward model
  COMPLEX :: xperm_d		! permittivity
  COMPLEX :: perm1_d		! Fresnel reflectivity complex variables
  COMPLEX :: perm2_d		! ..
  COMPLEX :: rvth_d		! ..
  COMPLEX :: rhth_d		! ..
  ! adjoint
  COMPLEX :: xperm		! permittivity
  COMPLEX :: perm1		! Fresnel reflectivity complex variables
  COMPLEX :: perm2		! ..
  COMPLEX :: rvth		! ..
  COMPLEX :: rhth		! ..

  ! Local arrays:
  REAL(KIND=JPRB), DIMENSION(9)          :: zx_d	!  ..........
  REAL(KIND=JPRB), DIMENSION(9)          :: zx	!  ..........
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc1	! large scale correction 
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc2	! intermediate arrays
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc3	!  .. 1 to 12 ........
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc4
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc5
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc6
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc7
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc8
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc9
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc10
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc11
  REAL(KIND=JPRB), DIMENSION(knchpf) :: zc12	!  ..........
  ! forward model
  REAL(KIND=JPRB), DIMENSION(knchpf) :: xcorr21_d	! large scale correction
  REAL(KIND=JPRB), DIMENSION(knchpf) :: xcorr22_d	! large scale correction
  ! adjoint
  REAL(KIND=JPRB), DIMENSION(knchpf) :: xcorr21	! large scale correction
  REAL(KIND=JPRB), DIMENSION(knchpf) :: xcorr22	! large scale correction
  !- End of header ------------------------------------------------------
  !

  ! Variables 
  ! External : emis, pems, ts
  !   pems is initialized in rtintad
  !   ts  is initialized in rttovad
  !   emis is initialized in that subroutine
  ! Internal : all defined in local scalars or arrays
  !
  !     -----------------------------------------------------------------
  !        1  Perform fastem calculation if required.
  !
  DO j=1,knchpf
     ichan  = kchan(j)
     iprof  = kprof(j)
     istype = nstype_d(iprof)
     ! Set mwave emissivity increment over land /ice to input or fastem
     IF(mpol(ichan,ksat) > 0 .AND. (emis1_d(j) == 0. .OR. emis1_d(j) > 1.5)) THEN
        ipol  = mpol(ichan,ksat)+1
        pcc   = czen(iprof)
        pc2   = czen2(iprof)
        ps2   = szen2(iprof)
        ! Get amsu frequency and wavenumber
        freqghz  = freq(ichan,ksat)
        wvnmcm1=wvnum(ichan,ksat)
        rvert  = (zvpol(1,ipol) + zvpol(2,ipol)*snad2(iprof)   &
                  + zvpol(3,ipol)*cnad2(iprof)) * pref(j)
        rhorz  = (zhpol(1,ipol) + zhpol(2,ipol)*snad2(iprof)   &
                  + zhpol(3,ipol)*cnad2(iprof)) * pref(j)
        evert  = (zvpol(1,ipol) + zvpol(2,ipol)*snad2(iprof)   &
                  + zvpol(3,ipol)*cnad2(iprof)) * pems(j)
        ehorz  = (zhpol(1,ipol) + zhpol(2,ipol)*snad2(iprof)   &
                  + zhpol(3,ipol)*cnad2(iprof)) * pems(j)
        IF(istype == 1)THEN
           !  we need to run FASTEM
           ifastem_version=0
           IF (emis1_d(j) == 0.) ifastem_version=36
           ! Get surface skin temperature
           pts   = 0.0
           pts_d = ts_d(iprof)
           ! Get windspeed
           u10mps   = 0.0
           u10mps_d = surfw_d(iprof)
           !
           !..Forward part...................................................
           tc_d   = pts_d - 273.15
           tc2_d  = tc_d*tc_d
           tc3_d  = tc2_d*tc_d
           ! Define two relaxation frequenpcces, tau1 and tau2
           tau1_d = emc(1) + emc(2)*tc_d + emc(3)*tc2_d
           tau2_d = emc(4) + emc(5)*tc_d + emc(6)*tc2_d + emc(7)*tc3_d
           ! static xperm estatic = del1+del2+einf
           del1_d = emc(8)  + emc(9)*tc_d  + emc(10)*tc2_d + emc(11)*tc3_d
           del2_d = emc(12) + emc(13)*tc_d + emc(14)*tc2_d + emc(15)*tc3_d
           einf_real_d = emc(18) + emc(19)*tc_d
           !...... einf_imag_d never used
           !einf_imag_d = 0.0
           ! Calculate xperm using double-debye formula
           fen          = 2.0*emc(20)*freqghz*0.001
           fen2         = fen*fen
           den1_d       = 1.0 + fen2*tau1_d*tau1_d
           den21_d      = 1.0/den1_d**2.0
           den2_d       = 1.0 + fen2*tau2_d*tau2_d
           den22_d      = 1.0/den2_d**2.0           
           perm_real1_d = del1_d/den1_d
           perm_real2_d = del2_d/den2_d
           perm_imag1_d = del1_d*fen*tau1_d/den1_d
           perm_imag2_d = del2_d*fen*tau2_d/den2_d
           perm_real_d  = perm_real1_d + perm_real2_d + einf_real_d
           perm_imag_d  = perm_imag1_d + perm_imag2_d
           xperm_d      = CMPLX(perm_real_d,perm_imag_d)
           !           
           ! Calculate complex fresnel reflection coefficients
           !        
           perm1_d   =  csqrt(xperm_d - CMPLX(ps2))
           perm2_d   =  xperm_d*pcc
           rhth_d    =  (    pcc - perm1_d)/(    pcc + perm1_d)
           rvth_d    =  (perm2_d - perm1_d)/(perm2_d + perm1_d)
           rvertsr_d = DBLE(rvth_d)
           rvertsi_d = AIMAG(rvth_d)
           rverts_d  = rvertsr_d*rvertsr_d + rvertsi_d*rvertsi_d
           rhorzsr_d = DBLE(rhth_d)
           rhorzsi_d = AIMAG(rhth_d)
           rhorzs_d  = rhorzsr_d*rhorzsr_d + rhorzsi_d*rhorzsi_d
           ! Calculate small scale xcorr to reflection coefficients
           !        
           !          if (freqghz.gt.0.1) then
           xcorr1_d = EXP(emc(21)*u10mps_d*pc2/(freqghz*freqghz))
           !          else
           !            xcorr1_d = 1.0
           !          endif
           rv_d = rverts_d*xcorr1_d
           rh_d = rhorzs_d*xcorr1_d
           ! Calculate large scale geometric correction
           ! effective specular emissivity calculated
           !
           ! Calculate frequency, windspeed and view angle squared for
           ! polynomials
           freqghz2  = freqghz*freqghz
           u10mps2_d = u10mps_d*u10mps_d
           sec       = 1.0/pcc
           sec2      = sec*sec
           usec_d    = u10mps_d*sec
           expu_d    = emc(21)*pc2/freqghz2           
           ! jp=1 => v pol, jp=2 => h pol 
           ! jp: two polaristions
           ! jc: six coefficients (constant, u, u^2, sec, sec^2, u*sec)    
           ! select element from data array emc elements 24-59 for this model
           ! coefficients 1-5 for this polarisation stored in zc
           zc1(j)  = emc(24+ifastem_version) + &
                     emc(25+ifastem_version)*freqghz + &
                     emc(26+ifastem_version)*freqghz2
           zc2(j)  = emc(27+ifastem_version) + &
                     emc(28+ifastem_version)*freqghz + &
                     emc(29+ifastem_version)*freqghz2
           zc3(j)  = emc(30+ifastem_version) + &
                     emc(31+ifastem_version)*freqghz + &
                     emc(32+ifastem_version)*freqghz2
           zc4(j)  = emc(33+ifastem_version) + &
                     emc(34+ifastem_version)*freqghz + &
                     emc(35+ifastem_version)*freqghz2
           zc5(j)  = emc(36+ifastem_version) + &
                     emc(37+ifastem_version)*freqghz + &
                     emc(38+ifastem_version)*freqghz2
           zc6(j)  = emc(39+ifastem_version) + &
                     emc(40+ifastem_version)*freqghz + &
                     emc(41+ifastem_version)*freqghz2
           zc7(j)  = emc(42+ifastem_version) + &
                     emc(43+ifastem_version)*freqghz + &
                     emc(44+ifastem_version)*freqghz2
           zc8(j)  = emc(45+ifastem_version) + &
                     emc(46+ifastem_version)*freqghz + &
                     emc(47+ifastem_version)*freqghz2
           zc9(j)  = emc(48+ifastem_version) + &
                     emc(49+ifastem_version)*freqghz + &
                     emc(50+ifastem_version)*freqghz2
           zc10(j) = emc(51+ifastem_version) + &
                     emc(52+ifastem_version)*freqghz + &
                     emc(53+ifastem_version)*freqghz2
           zc11(j) = emc(54+ifastem_version) + &
                     emc(55+ifastem_version)*freqghz + &
                     emc(56+ifastem_version)*freqghz2
           zc12(j) = emc(57+ifastem_version) + &
                     emc(58+ifastem_version)*freqghz + &
                     emc(59+ifastem_version)*freqghz2           ! Calculate correction for this polarisation
           xcorr21_d(j) = zc1(j) + zc2(j)*sec + zc3(j)*sec2                 &
                         +zc4(j)*u10mps_d + zc5(j)*u10mps2_d + zc6(j)*usec_d
           xcorr21_d(j) = xcorr21_d(j)/100.0
           xcorr22_d(j) = zc7(j) + zc8(j)*sec + zc9(j)*sec2           &
                         +zc10(j)*u10mps_d + zc11(j)*u10mps2_d        &
                         +zc12(j)*usec_d
           xcorr22_d(j) = xcorr22_d(j)/100.0
           evertr_d     = 1.0 - rv_d + xcorr21_d(j)
           ehorzr_d     = 1.0 - rh_d + xcorr22_d(j)
           ! Calculate foam emissivity correction
           ffoam_d      = emc(22)*(u10mps_d**emc(23))
           ! do not need the following 2 lines
           evert_d      = evertr_d - ffoam_d*evertr_d + ffoam_d
           ehorz_d      = ehorzr_d - ffoam_d*ehorzr_d + ffoam_d  
           IF (emis1_d(j) > 1.5 .AND. tausfc_d(j) < 0.9999 .AND. tausfc_d(j) > 0.00001) THEN
              ! convert windspeed to slope variance using the Cox and Munk model
              variance_d=0.00512*u10mps_d+0.0030      
              varm_d=variance_d*emc(138)
              variance_d=varm_d*(emc(139)*freqghz+emc(140))
              variance_s=variance_d
              IF (variance_d.GT.varm_d) variance_d=varm_d
              IF (variance_d.LT.0.0) variance_d=0.0            
              ! compute surface to space optical depth
              opdpsfc_d=-log(tausfc_d(j))/xpath(iprof)
              zx_d(1)=1.0
              zx_d(2)=variance_d
              zx_d(4)=1.0/pcc
              zx_d(3)=zx_d(2)*zx_d(4)
              zx_d(5)=zx_d(3)*zx_d(3)
              zx_d(6)=zx_d(4)*zx_d(4)
              zx_d(7)=zx_d(2)*zx_d(2)
              zx_d(8)=log(opdpsfc_d)
              zx_d(9)=zx_d(8)*zx_d(8)
              zroughv_d=1.0
              zroughh_d=1.0
              DO jcof=1,7 
                 jcofm1=jcof-1
                 zroughh_d=zroughh_d+ &
                         zx_d(jcof)*(emc(96+jcofm1*3) &
                                   + zx_d(8)*emc(97+jcofm1*3)   & 
                                   + zx_d(9)*emc(98+jcofm1*3))
                 zroughv_d=zroughv_d+ &
                         zx_d(jcof)*(emc(117+jcofm1*3) &
                                   + zx_d(8)*emc(118+jcofm1*3)   & 
                                   + zx_d(9)*emc(119+jcofm1*3))
              ENDDO
              zreflmodv_d=(1.0-tausfc_d(j)**zroughv_d)/(1.0-tausfc_d(j))
              zreflmodh_d=(1.0-tausfc_d(j)**zroughh_d)/(1.0-tausfc_d(j))
              rvert_d=zreflmodv_d*(1.0-evert_d)
              rhorz_d=zreflmodh_d*(1.0-ehorz_d)
           ELSE
              rvert_d=1.0-evert_d
              rhorz_d=1.0-ehorz_d
           ENDIF
           !.......end of forward part....................................
           !
           ! * Now run adjoint code of fastem
           !
           ! foam emissivity correction
           IF(emis1_d(j) > 1.5 .AND. tausfc_d(j) < 0.9999 .AND. tausfc_d(j) > 0.00001)THEN
              ehorz=ehorz-zreflmodh_d*rhorz
              evert=evert-zreflmodv_d*rvert
              zreflmodh=rhorz*(1.0-ehorz_d)
              zreflmodv=rvert*(1.0-evert_d)
              zroughh=-zreflmodh*(-opdpsfc_d*xpath(iprof)     &
                                  *exp(-opdpsfc_d*xpath(iprof)*zroughh_d))         &
                                  /(1.0-tausfc_d(j))
              tausfc(j)=tausfc(j)-zreflmodh*((1.0-tausfc_d(j))                   & 
                                  *zroughh_d*tausfc_d(j)**(zroughh_d-1) &
                                  -(1.0-tausfc_d(j)**zroughh_d))         &
                                  /((1.0-tausfc_d(j))*(1.0-tausfc_d(j)))
              zroughv=-zreflmodv*(-opdpsfc_d*xpath(iprof)     &
                                  *exp(-opdpsfc_d*xpath(iprof)*zroughv_d))         &
                                  /(1.0-tausfc_d(j))
              tausfc(j)=tausfc(j)-zreflmodv*((1.0-tausfc_d(j))                   & 
                                  *zroughv_d*tausfc_d(j)**(zroughv_d-1) &
                                  -(1.0-tausfc_d(j)**zroughv_d))         &
                                  /((1.0-tausfc_d(j))*(1.0-tausfc_d(j)))
              zx(9)=0.0
              zx(8)=0.0
              DO jcof=1,7 
                 jcofm1=jcof-1
                 zx(9)=zx(9)+zroughv*emc(119+jcofm1*3)*zx_d(jcof)
                 zx(8)=zx(8)+zroughv*emc(118+jcofm1*3)*zx_d(jcof)
                 zx(jcof)=zroughv*(emc(117+jcofm1*3)             &
                                   + zx_d(8)*emc(118+jcofm1*3)   & 
                                   + zx_d(9)*emc(119+jcofm1*3))
                 zx(9)=zx(9)+zroughh*emc(98+jcofm1*3)*zx_d(jcof)
                 zx(8)=zx(8)+zroughh*emc(97+jcofm1*3)*zx_d(jcof)
                 zx(jcof)=zx(jcof)+zroughh*(emc(96+jcofm1*3)             &
                                   + zx_d(8)*emc(97+jcofm1*3)   & 
                                   + zx_d(9)*emc(98+jcofm1*3))
              ENDDO
              zx(8)=zx(8)+2.0*zx(9)*zx_d(8)
              opdpsfc=zx(8)/opdpsfc_d
              zx(2)=zx(2)+2.0*zx(7)*zx_d(2)
              zx(4)=zx(4)+2.0*zx(6)*zx_d(4)
              zx(3)=zx(3)+2.0*zx(5)*zx_d(3)
              zx(2)=zx(2)+zx(3)*zx_d(4)
              variance=zx(2)
              tausfc(j)=tausfc(j)-opdpsfc/(tausfc_d(j)*xpath(iprof))
              if (variance_s < varm_d) then
                 varm=variance*(emc(139)*freqghz+emc(140))
              else
                 varm=variance
              endif
              variance=varm*emc(138)
              u10mps=u10mps+0.00512*variance
           ELSE
              evert=evert-rvert
              ehorz=ehorz-rhorz
           ENDIF
           ehorzr = ehorz - ffoam_d*ehorz
           ffoam  = -ehorzr_d*ehorz + ehorz   
           evertr = evert - ffoam_d*evert
           ffoam  = ffoam - evertr_d*evert + evert
           u10mps = u10mps + emc(22)*emc(23)*u10mps_d**(emc(23)-1.0)*ffoam
           ! large scale geometric correction
           rv         = -evertr
           xcorr21(j) =  evertr
           rh         = -ehorzr
           xcorr22(j) =  ehorzr
           ! Calculate correction for this polarisation
           u10mps  = u10mps + zc12(j)*sec*xcorr22(j)/100.0
           u10mps  = u10mps + zc10(j)*xcorr22(j)/100.0
           u10mps2 = zc11(j)*xcorr22(j)/100.0
           u10mps  = u10mps + 2.0*u10mps_d*u10mps2
           u10mps  = u10mps + zc6(j)*sec*xcorr21(j)/100.0
           u10mps  = u10mps + zc4(j)*xcorr21(j)/100.0
           u10mps2 = zc5(j)*xcorr21(j)/100.0
           u10mps  = u10mps + 2.0*u10mps_d*u10mps2
           ! small scale xcorr to reflection coefficients
           rhorzs = rh*xcorr1_d
           xcorr1 = rh*rhorzs_d
           rverts = rv*xcorr1_d
           xcorr1 = xcorr1 + rv*rverts_d
           u10mps = u10mps + expu_d*xcorr1_d*xcorr1
           ! Complex fresnel reflection coefficients
           xperm   = CMPLX(0.0,0.0)
           rvertsr = 2.0*rvertsr_d*rverts
           rhorzsr = 2.0*rhorzsr_d*rhorzs
           rvertsi = 2.0*rvertsi_d*rverts
           rhorzsi = 2.0*rhorzsi_d*rhorzs
           rhth    = CMPLX(rhorzsr,-rhorzsi)
           rvth    = CMPLX(rvertsr,-rvertsi)
           perm2   =  2.0*perm1_d*rvth/(perm1_d + perm2_d)**2.0
           perm1   = -2.0*perm2_d*rvth/(perm1_d + perm2_d)**2.0
           perm1   = perm1 - 2.0*pcc*rhth/(pcc + perm1_d)**2.0
           xperm   = perm2*pcc
           xperm   = xperm + 0.5*perm1/perm1_d
           ! NOTE minus sign in line below is very important
           perm_imag  = -AIMAG(xperm)
           perm_real  = DBLE(xperm)
           perm_imag1 = perm_imag
           perm_imag2 = perm_imag
           perm_real1 = perm_real
           perm_real2 = perm_real
           einf_real  = perm_real
           ! einf_imag = perm_imag
           del2 = fen*den2_d*tau2_d*perm_imag2*den22_d
           del2 = del2 + den2_d*perm_real2*den22_d
           tau2 = (fen*den2_d*del2_d - 2.0*fen*del2_d*tau2_d*tau2_d*fen2) &
                  *perm_imag2*den22_d
           tau2 = tau2 - del2_d*2.0*fen2*tau2_d*perm_real2*den22_d
           del1 = fen*den1_d*tau1_d*perm_imag1*den21_d
           del1 = del1 + den1_d*perm_real1*den21_d
           tau1 = (fen*den1_d*del1_d - 2.0*fen*del1_d*tau1_d* tau1_d*fen2) &
                  *perm_imag1*den21_d
           tau1 = tau1 - del1_d*2.0*fen2*tau1_d*perm_real1*den21_d
           tc   = emc(19)*einf_real 
           tc   = tc + emc(13)*del2
           tc2  = emc(14)*del2
           tc3  = emc(15)*del2
           tc   = tc  + emc(9)*del1
           tc2  = tc2 + emc(10)*del1
           tc3  = tc3 + emc(11)*del1
           tc   = tc  + emc(5)*tau2
           tc2  = tc2 + emc(6)*tau2
           tc3  = tc3 + emc(7)*tau2
           tc   = tc  + emc(2)*tau1
           tc2  = tc2 + emc(3)*tau1
           !
           pts  = pts + 3.0*tc2_d*tc3
           pts  = pts + 2.0*tc_d*tc2
           pts  = pts + tc
           !
           surfw(iprof) = surfw(iprof) + u10mps
           ts(iprof)    = ts(iprof) + pts
           plandfastem(1,iprof)  = 0.0
           plandfastem(2,iprof)  = 0.0
           plandfastem(3,iprof)  = 0.0
           plandfastem(4,iprof)  = 0.0
           plandfastem(5,iprof)  = 0.0
        ELSE
           ! Land fastem code coherent surface scattering model coefficients
           perm_static_d   = plandfastem_d(1,iprof)
           perm_infinite_d = plandfastem_d(2,iprof)
           freqr_d         = plandfastem_d(3,iprof)
           small_rough_d   = plandfastem_d(4,iprof)
           large_rough_d   = plandfastem_d(5,iprof)
           ! simple debye + fresnel model gives reflectivities
           frat_d       = freqghz/freqr_d
           frat2_d      = frat_d**2.0
           den1_d       = 1.0+frat2_d
           perm_real_d  = (perm_static_d+perm_infinite_d*frat2_d)/den1_d
           perm_imag_d  = frat_d*(perm_static_d-perm_infinite_d)/den1_d
           xperm_d      = CMPLX(perm_real_d,perm_imag_d)
           perm1_d      = CSQRT(xperm_d - CMPLX(ps2))
           perm2_d      = xperm_d*pcc
           rhth_d       = (    pcc - perm1_d)/(    pcc + perm1_d)                     
           rvth_d       = (perm2_d - perm1_d)/(perm2_d + perm1_d)
           rvertsr_d    = DBLE(rvth_d)
           rvertsi_d    = AIMAG(rvth_d)
           rverts_d     = rvertsr_d*rvertsr_d+rvertsi_d*rvertsi_d  
           rhorzsr_d    = DBLE(rhth_d) 
           rhorzsi_d    = AIMAG(rhth_d)
           rhorzs_d     = rhorzsr_d*rhorzsr_d+rhorzsi_d*rhorzsi_d
           ! apply small_rough scale roughness correction
           delta_d      = 4.0*pi*wvnmcm1*0.1*small_rough_d
           delta2_d     = delta_d*delta_d
           xcorr1_d     = exp(-delta2_d*pc2)
           evertr_d     = 1.0-rverts_d*xcorr1_d
           ehorzr_d     = 1.0-rhorzs_d*xcorr1_d
           ! apply large scale roughness correction
           qdepol_d     = 0.35-0.35*EXP(-0.60*freqghz*large_rough_d**2.)
           evert_d      = evertr_d*(1.0-qdepol_d)+ehorzr_d*qdepol_d
           ehorz_d      = ehorzr_d*(1.0-qdepol_d)+evertr_d*qdepol_d
           rvert_d      = 1.0-evert_d
           rhorz_d      = 1.0-ehorz_d
           !.......end of forward part....................................
           !
           ! Now run AD code
           evert=evert-rvert
           ehorz=ehorz-rhorz
           qdepol  = -ehorzr_d*ehorz+evertr_d*ehorz
           qdepol  = qdepol-evertr_d*evert+ehorzr_d*evert
           large_rough = 0.35*0.60*freqghz*2.0*large_rough_d*&
                         EXP(-0.60*freqghz*large_rough_d**2.)*qdepol
           ehorzr  = ehorz*(1.0-qdepol_d)
           evertr  = ehorz*qdepol_d
           ehorzr  = ehorzr+evert*qdepol_d
           evertr  = evertr+evert*(1.0-qdepol_d)
           rhorzs  = -ehorzr*xcorr1_d
           xcorr1  = -ehorzr*rhorzs_d
           rverts  = -evertr*xcorr1_d
           xcorr1  = xcorr1-evertr*rverts_d
           delta2  = -pc2*xcorr1_d*xcorr1
           delta   = 2.0*delta_d*delta2
           small_rough  = 4.0*pi*wvnmcm1*0.1*delta
           rvertsr = 2.0*rvertsr_d*rverts
           rhorzsr = 2.0*rhorzsr_d*rhorzs
           rvertsi = 2.0*rvertsi_d*rverts
           rhorzsi = 2.0*rhorzsi_d*rhorzs
           rhth    = CMPLX(rhorzsr,-rhorzsi)
           rvth    = CMPLX(rvertsr,-rvertsi)
           perm2   = 2.0*perm1_d*rvth/(perm1_d+perm2_d)**2.0
           perm1   = -2.0*perm2_d*rvth/(perm1_d+perm2_d)**2.0
           perm1   = perm1-2.0*pcc*rhth/(pcc+perm1_d)**2.0
           xperm   = perm2*pcc
           xperm   = xperm+0.5*perm1/perm1_d
           perm_imag  = -AIMAG(xperm)
           perm_real  = DBLE(xperm)
           den1       = -perm_imag*frat_d*(perm_static_d-perm_infinite_d)/(den1_d*den1_d)
           perm_infinite  = -perm_imag*frat_d/den1_d
           perm_static    = perm_imag*frat_d/den1_d
           frat     = perm_imag*(perm_static_d-perm_infinite_d)/den1_d
           den1     = den1-perm_real*(perm_static_d+perm_infinite_d*frat2_d)/(den1_d*den1_d)
           perm_infinite  = perm_infinite+perm_real*frat2_d/den1_d
           perm_static    = perm_static+perm_real/den1_d
           frat2    = perm_infinite_d*perm_real/den1_d
           frat2    = frat2+den1
           frat     = frat+2.0*frat_d*frat2
           freqr    = -frat_d*frat/freqr_d
           plandfastem(1,iprof)  = plandfastem(1,iprof) + perm_static
           plandfastem(2,iprof)  = plandfastem(2,iprof) + perm_infinite
           plandfastem(3,iprof)  = plandfastem(3,iprof) + freqr
           plandfastem(4,iprof)  = plandfastem(4,iprof) + small_rough
           plandfastem(5,iprof)  = plandfastem(5,iprof) + large_rough
           surfw(iprof) = 0.
           ts(iprof)    = 0.
        ENDIF
     ENDIF
     !
     !     -----------------------------------------------------------------
     !*         1.   SET UP SURFACE EMISSIVITIES.
     !               --- -- ------- ------------
     emis(j)  = pems(j) - pref(j)
!     emis(j)  =  emis(j) + pems(j) - pref(j) 

  ENDDO
  !
  RETURN
END SUBROUTINE EMISSAD
