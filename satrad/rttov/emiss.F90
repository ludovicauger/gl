!+ Set up surface emissivity for *rt* calculation.
!
SUBROUTINE EMISS &
     !
  (knchpf, kchan, kprof, tausfc, pems, pref, ksat,nstype,&
  xpath,snad2,cnad2,czen,czen2,szen2,surfw,ts,emis,emis1)
#include "tsmbkind.h" 
  ! 
  ! Description:
  ! To set up surface emissivities for all channels and all
  ! profiles and compute microwave if desired
  !
  ! Method:
  ! ECMWF TECH MEM 176 + FASTEM REPORT
  ! RTTOV-6 IR surface emissivity report, V. Sherlock
  !   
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
  USE YOMLUN2 , ONLY : NULOUT  
  USE CPARAM  , ONLY : &
  ! Imported Parameter:
  jppf     ,&   ! Max no. profiles
  jpchpf ,&     ! Max no. of profs * chans used
  jplev  ,&     ! No. of pressure levels
  pi       ,&   ! Pi constant
  deg2rad  ! Degrees to radians conversion factor

  USE EMISIR , ONLY : &
  ! Imported Array Variables with intent (in):
  emcir                 ! Satellite and Ir channel for
                        ! surf. emissivity model ssirem

  USE EMISMW , ONLY : &       
  ! Imported Array Variables with intent (in):
  emc,  &		! Emissivity model data
  mpol, &               ! Polarisation of each channel       
  ! Imported Scalars Variables with intent (out):
  pcc ,&		! Cosine of zenith angle
  pc2 ,&		! Square cosine of zenith angle
  ps2 ,&		! Square sine of zenith angle     
  ! Imported Array Variables with intent (out):
  freqghz               ! Observation frequency in ghz

  USE tovchn , ONLY : &
  ! imported arrays with intent (in):
  wvnum                 ! wavenumber in cm**-1

  USE MSUFRQ , ONLY : &
  ! Imported Array Variables with intent (in):
  freq                  ! Channel frequencies in ghz

  USE GRODY , ONLY : &
  ! Imported Array Variables with intent (in):
  plandfastem           ! Microwave surface emissivity coefficients

  IMPLICIT NONE

  ! Subroutine arguments
  !       Scalar arguments with intent in:
  INTEGER_M, INTENT(IN) :: knchpf       ! Number of processed radiances.
  INTEGER_M, INTENT(IN) :: ksat         ! Satellite index

  !       Array arguments with intent in:
  INTEGER_M,INTENT(IN)  :: kchan(knchpf)! Array of channel indices.
  INTEGER_M,INTENT(IN)  :: kprof(knchpf)! Array of profile indices for each rad
  REAL_B, INTENT(in)    :: tausfc(knchpf)      ! Transmittances from surface to
                                               ! space

  !       Array arguments with intent out:
  REAL_B,INTENT(OUT)    :: pems(knchpf) ! Surface emissivities (chans * profs).
  REAL_B,INTENT(OUT)    :: pref(knchpf) ! Surface reflectivities (chans * profs).

 INTEGER_M :: nstype(jppf)   ! Surface type index; 1=sea, 2=land.

 REAL_B :: xpath(jppf)  ! Secant of viewing path angle at surface
 REAL_B :: snad2(jppf)  ! Sine nadir angle squared
 REAL_B :: cnad2(jppf)  ! Cos nadir angle squared
 REAL_B :: czen(jppf)   ! Cosine zenith angle
 REAL_B :: czen2(jppf)  ! Cos zenith angle squared
 REAL_B :: szen2(jppf)  ! Sine zenith angle squared
 REAL_B :: surfw(jppf)    ! Surface windspeed m/s
 REAL_B :: ts(jppf)          ! Surface skin temperature in K.
 REAL_B :: emis(jpchpf)      ! Surface emissivity
 REAL_B :: emis1(jpchpf)     ! Copy of input surface emissivity



  ! Local parameters:
  REAL_B, DIMENSION(3,5) ::  zvpol      ! zvpol and zhpol tell emiss
  REAL_B, DIMENSION(3,5) ::  zhpol      ! how much v and h pol to use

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
  LOGICAL   :: lssirem          ! TRUE if need to run SsirM for that channel
  LOGICAL   :: lfastem          ! TRUE if need to run FASTEM for that channel
  LOGICAL   :: locean1fastem    ! TRUE if need to run ocean FASTEM v1 for that channel
  LOGICAL   :: locean2fastem    ! TRUE if need to run ocean FASTEM v2 for that channel
  LOGICAL   :: lland1fastem     ! TRUE if need to run land FASTEM v1 for that channel
  INTEGER_M   :: j	        ! channel loop indice
  INTEGER_M   :: jcof	        ! coefficient loop indice
  INTEGER_M   :: jcofm1	        ! coefficient loop indice - 1
  INTEGER_M   :: ichan		! channel number
  INTEGER_M   :: ifastem_version  ! = 0 for fastem v2, 36 for fastem v1.
  INTEGER_M   :: iprof		! profile number
  INTEGER_M   :: istype		! surface type  (=1 over ocean)
  INTEGER_M   :: ipol		! polarisation indice for zvpol and zhpol
				! == mpol +1
				!   1 average of vertical and horizontal
  				!   2 nominal vertical at nadir, rotating 
				!      with view angle
				!   3 nominal horizontal at nadir, rotating 
				!      with view angle
				!   4 vertical
  				!   5 horizontal
  REAL_B      :: pts		! surface temp
  REAL_B      :: u10mps		! 10m wind speed
  REAL_B      :: tc		! surface tem. in Celsius
  REAL_B      :: tc2		! tc square
  REAL_B      :: tc3		! tc cubic
  REAL_B      :: freqghz2		! square of frequency
  REAL_B      :: wvnmcm1		! central wavenumber of channel
  REAL_B      :: u10mps2		! square of 10m wind speed
  REAL_B      :: sec		! secant angle (1/pcc)
  REAL_B      :: sec2		! square of ...
  REAL_B      :: usec		! u10mps*sec
  ! double Debye formula variables
  REAL_B      :: tau1		! 1st relaxation frequency
  REAL_B      :: tau2		! 2nd relaxation frequency
  REAL_B      :: del1		! intermediate Debye variable
  REAL_B      :: del2		! intermediate Debye variable
  REAL_B      :: einf		! Debye parameter Epsilon infinity
  REAL_B      :: fen		! intermediate Debye variable
  REAL_B      :: fen2		! intermediate Debye variable
  REAL_B      :: den1		! intermediate Debye variable
  REAL_B      :: den2		! intermediate Debye variable
  REAL_B      :: perm_real	! permittivity (real part)
  REAL_B      :: perm_imag	! permittivity (imaginary part)
  REAL_B      :: perm_real1	!    .... real part
  REAL_B      :: perm_real2	!    .... real part
  REAL_B      :: perm_imag1	!    .... imaginary part
  REAL_B      :: perm_imag2	!    .... imaginary part
  REAL_B      :: rverts		! flat specular reflectivity (vertical)
  REAL_B      :: rhorzs		! flat specular reflectivity (horizontal)
  REAL_B      :: rvertsr		!    .... real part
  REAL_B      :: rvertsi		!    .... imaginary part
  REAL_B      :: rhorzsr		!    .... real part
  REAL_B      :: rhorzsi		!    .... imaginary part
  !
  REAL_B      :: xcorr1		! correction small scale (Bragg scattering)
  REAL_B      :: rv		! modifyed reflectivity
  REAL_B      :: rh		! modifyed reflectivity
  REAL_B      :: evertr		! effective rough ocean emissivity (vert.)
  REAL_B      :: ehorzr		! effective rough ocean emissivity (horiz.)
  REAL_B      :: evert		! polarised emissivity (vert.)
  REAL_B      :: ehorz		! polarised emissivity (horiz.)
  REAL_B      :: ffoam		! fractional foam coverage
  REAL_B      :: opdpsfc		! surface to space optical depth
  REAL_B      :: zroughv          ! ratio of cos of effective to zenith angles (vert) 
  REAL_B      :: zroughh          ! ratio of cos of effective to zenith angles (horz) 
  REAL_B      :: rvert		! reflectivity (vert.)
  REAL_B      :: rhorz		! reflectivity (horiz.)
  REAL_B      :: zreflmodv	! reflectivity decrease factor (horiz.)
  REAL_B      :: zreflmodh	! reflectivity decrease factor (vert.)
  REAL_B      :: variance		! wave slope variance
  REAL_B      :: varm		! maximum wave slope variance
  ! additional land surface emissivity model parameters
  REAL_B      :: perm_static      ! static land permittivity
  REAL_B      :: perm_infinite    ! infinite frequency land permittivity
  REAL_B      :: freqr            ! relaxation frequency land
  REAL_B      :: small_rough      ! small scale roughness
  REAL_B      :: large_rough      ! large scale roughness
  REAL_B      :: qdepol           ! depolarisation
  REAL_B      :: delta            ! intermediate roughness parameter
  REAL_B      :: delta2           ! intermediate roughness parameter

  ! SsirEM scalars
  REAL_B :: a0			! emissivity epsilon0 coefficient
  REAL_B :: a1			! emissivity epsilon1 coefficient
  REAL_B :: a2			! emissivity epsilon2 coefficient
  REAL_B :: xzn1			! polynomial basis function
  REAL_B :: xzn2			! polynomial basis function
  REAL_B :: xza			! normalized satellite zenith angle
 
  ! FASTEM complex variables
  COMPLEx :: xperm		! permittivity
  COMPLEx :: perm1		! Fresnel reflectivity complex variables
  COMPLEx :: perm2		! ..
  COMPLEx :: rvth		! ..
  COMPLEx :: rhth		! ..

  ! Local arrays:
  REAL_B, DIMENSION(knchpf) :: zc1	! large scale correction 
  REAL_B, DIMENSION(knchpf) :: zc2	! intermediate arrays
  REAL_B, DIMENSION(knchpf) :: zc3	!  .. 1 to 12 ........
  REAL_B, DIMENSION(knchpf) :: zc4
  REAL_B, DIMENSION(knchpf) :: zc5
  REAL_B, DIMENSION(knchpf) :: zc6
  REAL_B, DIMENSION(knchpf) :: zc7
  REAL_B, DIMENSION(knchpf) :: zc8
  REAL_B, DIMENSION(knchpf) :: zc9
  REAL_B, DIMENSION(knchpf) :: zc10
  REAL_B, DIMENSION(knchpf) :: zc11
  REAL_B, DIMENSION(knchpf) :: zc12	!  ..........
  REAL_B, DIMENSION(9)      :: zx         ! effective path coefficients
  REAL_B, DIMENSION(knchpf) :: xcorr21	! large scale correction
  REAL_B, DIMENSION(knchpf) :: xcorr22	! large scale correction

  !- End of header ------------------------------------------------------
  !

  !
  !     -----------------------------------------------------------------
  !*         1.   SET UP DEFAULT SURFACE EMISSIVITIES.
  !               --- -- ------- ------- ------------
  !
  locean1fastem =.FALSE.
  locean2fastem =.FALSE.
  lland1fastem =.FALSE.
  lfastem =.FALSE.
  lssirem =.FALSE.
  pems(1:knchpf)  = emis(1:knchpf)
  pref(1:knchpf)  = 1.0 - emis(1:knchpf)
  emis1(1:knchpf) = emis(1:knchpf)
  DO j = 1, knchpf
     ichan  = kchan(j)
     iprof  = kprof(j)
     istype = nstype(iprof)
     ! Set default Ir channel emissivities             
     IF(mpol(ichan,ksat) == 0 .AND. emis1(j) == 0.) THEN
        ! Set default Ir channel emissivity depending on surface type
        IF(istype == 1)THEN
           ! Set default Ir channel emissivity over the ocean using SsirEM
           lssirem = .TRUE.  
        ELSEIF(istype == 0)THEN
              ! Set default Ir channel emissivity to 0.98 over land
           pems(j) = 0.98   
           pref(j) = 1.00 - pems(j)
        ELSEIF(istype == 2)THEN
              ! Set default Ir channel emissivity to 0.99 over sea ice/snow
           pems(j) = 0.99 
           pref(j) = 1.00 - pems(j)
        ENDIF
     ENDIF
     ! Calculate SSIREM emissivities if required
     ! Note for SSU channels the default surface emissivity is 1.0 
     !          ------------------------
     IF (lssirem) THEN
        ! Calculate the satellite zenith angle in degrees 
        xza = ACOS(czen(iprof))/deg2rad
        ! Calculate the normalized satellite zenith angle (regression variable)
        xza     = xza/60.
        a0      = emcir(ksat,ichan,1)
        a1      = emcir(ksat,ichan,2)
        a2      = emcir(ksat,ichan,3)
        xzn1    = emcir(ksat,ichan,4)
        xzn2    = emcir(ksat,ichan,5)
        pems(j) = a0 - a1*(xza**xzn1) - a2*(xza**xzn2)
        pref(j) = 1.00 - pems(j)
        lssirem = .FALSE.
     ENDIF
     !          --------------------------
     ! Set mwave emissivity over land /ice to 0.9             
     ! Set mwave emissivity using the Fastem model           
     IF(mpol(ichan,ksat) > 0 .AND. emis1(j) == 0.)THEN
        IF(istype == 1)THEN
           !  we need to run ocean FASTEM version 1
           locean1fastem =.TRUE.
           pems(j) = 0.00001        ! Set to  value
           ifastem_version=36
        ELSE
           !  we need to run land FASTEM version 1
           lland1fastem =.TRUE.
           pems(j) = 0.00001        ! Set to  value
        ENDIF
     ENDIF

     IF(mpol(ichan,ksat) > 0 .AND. emis1(j) < 0.)THEN
        IF(istype == 1)THEN
           !  we need to run ocean FASTEM version 2
           locean2fastem =.TRUE.
           pems(j) = 0.00001        ! Set to  value
           ifastem_version=0
        ELSE
           !  we need to run land FASTEM version 1
           lland1fastem =.TRUE.
           pems(j) = 0.00001        ! Set to  value
        ENDIF
     ENDIF
  END DO
  ! 
  !
  !-------------------------------------------------------------------
  !        2. Perform fastem calculation if required.
  !        -- ------- ------ ----------- -- ---------
  ! Ocean fastem code
  IF(locean1fastem .OR. locean2fastem)THEN
     DO j=1,knchpf
        IF(pems(j) == 0.00001)THEN
           ichan = kchan(j)
           iprof = kprof(j)
           ipol  = mpol(ichan,ksat)+1
           pcc = czen(iprof)
           pc2 = czen2(iprof)
           ps2 = szen2(iprof)
           ! Get surface skin temperature
           pts = ts(iprof)
           ! Get windspeed
           u10mps = surfw(iprof)
           ! Get amsu frequency 
           freqghz = freq(ichan,ksat)
           ! Calculate piom (ELLISON et al.) xperm
           ! Convert from kelvin to centigrate and define quadratic and
           ! Cubic functions for later polynomials
           tc  = pts-273.15
           tc2 = tc*tc
           tc3 = tc2*tc
           ! Define two relaxation frequencees, tau1 and tau2
           tau1 = emc(1) + emc(2)*tc + emc(3)*tc2
           tau2 = emc(4) + emc(5)*tc + emc(6)*tc2 + emc(7)*tc3
           ! static xperm estatic=del1+del2+einf
           del1 = emc(8)  + emc(9)*tc  + emc(10)*tc2 + emc(11)*tc3
           del2 = emc(12) + emc(13)*tc + emc(14)*tc2 + emc(15)*tc3
           einf = emc(18) + emc(19)*tc
           ! Calculate xperm using double-debye formula
           fen        = 2.0*emc(20)*freqghz*0.001
           fen2       = fen*fen
           den1       = 1.0 + fen2*tau1*tau1
           den2       = 1.0 + fen2*tau2*tau2
           perm_real1 = del1/den1
           perm_real2 = del2/den2
           perm_imag1 = del1*fen*tau1/den1
           perm_imag2 = del2*fen*tau2/den2
           perm_real  = perm_real1 + perm_real2 + einf
           perm_imag  = perm_imag1 + perm_imag2
           xperm      = CMPLx(perm_real,perm_imag)
           !           
           ! Calculate complex fresnel reflection coefficients
           !        
           perm1   = csqrt(xperm - CMPLx(ps2))
           perm2   = xperm*pcc
           rhth    = (  pcc - perm1)/(  pcc + perm1)                     
           rvth    = (perm2 - perm1)/(perm2 + perm1)
           rvertsr = DBLE(rvth)
           rvertsi = Aimag(rvth)
           rverts  = rvertsr*rvertsr + rvertsi*rvertsi
           rhorzsr = DBLE(rhth)
           rhorzsi = Aimag(rhth)
           rhorzs  = rhorzsr*rhorzsr + rhorzsi*rhorzsi
           ! Calculate small scale xcorr to reflection coefficients
           !        
           !          if (freqghz.gt.0.1) then
           xcorr1  = exp(emc(21)*u10mps*pc2/(freqghz*freqghz))
           !          else
           !            xcorr1=1.0
           !          endif
           rv = rverts*xcorr1
           rh = rhorzs*xcorr1
           ! Calculate large scale geometric correction
           ! effective specular emissivity calculated
           !
           ! Calculate frequency, windspeed and view angle squared for
           ! polynomials
           freqghz2 = freqghz*freqghz
           u10mps2  = u10mps*u10mps
           sec      = 1.0/pcc
           sec2     = sec*sec
           usec     = u10mps*sec
           ! jp=1 => v pol, jp=2 => h pol 
           ! jp: two polaristions
           ! jc: six coefficients (constant, u, u^2, sec, sec^2, u*sec)	
           ! Select element from data array emc elements 24-59 for this model
           ! Coefficients 1-5 for this polarisation stored in zc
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
                     emc(59+ifastem_version)*freqghz2
           ! Calculate correction for this polarisation
           xcorr21(j) =   zc1(j)                      &
                        + zc2(j)*sec                  &
                        + zc3(j)*sec2                 &
                        + zc4(j)*u10mps               &
                        + zc5(j)*u10mps2+zc6(j)*usec
           xcorr21(j) = xcorr21(j)/100.0
           xcorr22(j) =   zc7(j)                      &
                        + zc8(j)*sec                  &
                        + zc9(j)*sec2                 &
                        + zc10(j)*u10mps              &
                        + zc11(j)*u10mps2             &
                        + zc12(j)*usec
           xcorr22(j) = xcorr22(j)/100.0
           evertr     = 1.0 - rv + xcorr21(j)
           ehorzr     = 1.0 - rh + xcorr22(j)
           ! Calculate foam emissivity correction
           ffoam     = emc(22)*(u10mps**emc(23))
           evert     = evertr - ffoam*evertr + ffoam
           ehorz     = ehorzr - ffoam*ehorzr + ffoam   
           IF(locean2fastem .AND. tausfc(j) < 0.9999 .AND. tausfc(j) > 0.00001)THEN
              ! convert windspeed to slope variance using the Cox and Munk model
              variance=0.00512*u10mps+0.0030      
              varm=variance*emc(138)
              variance=varm*(emc(139)*freqghz+emc(140))
              IF (variance.GT.varm) variance=varm
              IF (variance.LT.0.0) variance=0.0            
              ! compute surface to space optical depth
              opdpsfc=-log(tausfc(J))/xpath(iprof)
              ! define nine predictors for the effective angle calculation
              zx(1)=1.0
              zx(2)=variance
              zx(4)=1.0/pcc
              zx(3)=zx(2)*zx(4)
              zx(5)=zx(3)*zx(3)
              zx(6)=zx(4)*zx(4)
              zx(7)=zx(2)*zx(2)
              zx(8)=log(opdpsfc)
              zx(9)=zx(8)*zx(8)
              zroughv=1.0
              zroughh=1.0
              DO jcof=1,7 
                 jcofm1=jcof-1
                 zroughh=zroughh+ &
                         zx(jcof)*(emc(96+jcofm1*3) &
                                   + zx(8)*emc(97+jcofm1*3)   & 
                                   + zx(9)*emc(98+jcofm1*3))
                 zroughv=zroughv+ &
                         zx(jcof)*(emc(117+jcofm1*3) &
                                   + zx(8)*emc(118+jcofm1*3)   & 
                                   + zx(9)*emc(119+jcofm1*3))
              ENDDO
              zreflmodv=(1.0-tausfc(j)**zroughv)/(1.0-tausfc(j))
              zreflmodh=(1.0-tausfc(j)**zroughh)/(1.0-tausfc(j))
              rvert=zreflmodv*(1-evert)
              rhorz=zreflmodh*(1-ehorz)
           ELSE
              rvert=1.0-evert
              rhorz=1.0-ehorz
           ENDIF
           ! Calculate emissivity
           pems(j) =  evert  *                         &
                      (zvpol(1,ipol)                   &
                       + zvpol(2,ipol)*snad2(iprof)    &
                       + zvpol(3,ipol)*cnad2(iprof))   &
                    + ehorz *                          &
                      (zhpol(1,ipol)                   &
                       + zhpol(2,ipol)*snad2(iprof)    &
                       + zhpol(3,ipol)*cnad2(iprof))
           pref(j) =  rvert  *                         &
                      (zvpol(1,ipol)                   &
                       + zvpol(2,ipol)*snad2(iprof)    &
                       + zvpol(3,ipol)*cnad2(iprof))   &
                    + rhorz *                          &
                      (zhpol(1,ipol)                   &
                       + zhpol(2,ipol)*snad2(iprof)    &
                       + zhpol(3,ipol)*cnad2(iprof))
!	   write (nulout,"(a9,30f5.2)") 'fastem-2:', pems (1:knchpf)
        ENDIF
     END DO
  ENDIF
  ! Land fastem code
  IF(lland1fastem)THEN
     DO j=1,knchpf
        IF (pems(J) == 0.00001) THEN
           ichan=kchan(J)
           iprof=kprof(J)
           ipol=mpol(ichan,ksat)+1
           pcc = czen(iprof)
           pc2 = czen2(iprof)
           ps2 = szen2(iprof)
           ! coherent surface scattering model coefficients
           perm_static=plandfastem(1,iprof)
           perm_infinite=plandfastem(2,iprof)
           freqr=plandfastem(3,iprof)
           small_rough=plandfastem(4,iprof)
           large_rough=plandfastem(5,iprof)
           freqghz=freq(ichan,ksat)
           wvnmcm1=wvnum(ichan,ksat)
           ! simple debye + fresnel model gives reflectivities
           fen=freqghz/freqr
           fen2=fen**2.0
           den1=1.0+fen2
           perm_real=(perm_static+perm_infinite*fen2)/den1
           perm_imag=fen*(perm_static-perm_infinite)/den1
           xperm=CMPLX(perm_real,perm_imag)
           perm1 = CSQRT(xperm - CMPLX(ps2))
           perm2  = xperm*PCC
           rhth = (  pcc - perm1)/(  pcc + perm1)                     
           rvth = (perm2 - perm1)/(perm2 + perm1)
           rvertsr=DBLE(rvth)
           rvertsi=Aimag(rvth)
           rverts=rvertsr*rvertsr+rvertsi*rvertsi  
           rhorzsr=DBLE(rhth) 
           rhorzsi=Aimag(rhth)
           rhorzs=rhorzsr*rhorzsr+rhorzsi*rhorzsi
           ! apply small_rough scale roughness correction
           delta = 4.0*pi*wvnmcm1*0.1*small_rough
           delta2=delta*delta
           xcorr1=exp(-delta2*pc2)
           evertr=1.0-rverts*xcorr1
           ehorzr=1.0-rhorzs*xcorr1
           ! apply large scale roughness correction
           qdepol = 0.35 - 0.35*EXP(-0.60*freqghz*large_rough**2.)
           evert=evertr*(1.0-qdepol)+ehorzr*qdepol
           ehorz=ehorzr*(1.0-qdepol)+evertr*qdepol
           rvert=1.0-evert
           rhorz=1.0-ehorz
           pems(j) =  evert  *                         &
                      (zvpol(1,ipol)                   &
                       + zvpol(2,ipol)*snad2(iprof)    &
                       + zvpol(3,ipol)*cnad2(iprof))   &
                    + ehorz *                          &
                      (zhpol(1,ipol)                   &
                       + zhpol(2,ipol)*snad2(iprof)    &
                       + zhpol(3,ipol)*cnad2(iprof))
           pref(j) =  rvert  *                         &
                      (zvpol(1,ipol)                   &
                       + zvpol(2,ipol)*snad2(iprof)    &
                       + zvpol(3,ipol)*cnad2(iprof))   &
                    + rhorz *                          &
                      (zhpol(1,ipol)                   &
                       + zhpol(2,ipol)*snad2(iprof)    &
                       + zhpol(3,ipol)*cnad2(iprof))
        ENDIF
     ENDDO
  ENDIF
  !
  !     -----------------------------------------------------------------
  !
  !
  RETURN
END SUBROUTINE EMISS
