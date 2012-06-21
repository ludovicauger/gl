!+ Calculate optical depths
!
SUBROUTINE OPDEP &
(knpf, kchan, kprof, knchpf, ksat, opdp, opdpref, sqq, &
sqqa, sqqo, xxm, xxw, xxo, xxc, debyeprof,sqtpth)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
! Description:
!  To calculate optical depths for a number of channels
!  and profiles from every pressure level to space.
!
! Method:
!          for gases: ECMWF TECH MEM 176.
!          for cloud liquid water: see comments in the code
!   
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
!          04/03/92.    Change to +ve opt dep and add traps
!          04/09/92.    For version 2. move io to arguments, add sat index,
!                         change inner loops (faster).
!            7/7/97     Added ozone, extended water vapour 
!           15/8/97     Correct bug in adjoint of OPDEP (Erik)
!            6/7/98     Improved vectorisation of routines (Roger)
!            7/9/99     Added LWP + SSM/I logic (English/Saunders)
!        01/05/2000     F90 code 
!
! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
!
  USE CPARAM , ONLY : &
  ! Imported Scalar Variables with intent (in):
  jppf    ,&    ! Max no. profiles
  jplev   ,&    ! No. of pressure levels
  jphir   ,&    ! Max. no. of hirs channels
  jpmsu   ,&    ! Max. no. of msu channels
  njplev  ,&    ! No. of pressure levels
  njpcofm ,&    ! Mixed gas coeffs (max
  njpcofw ,&    ! Water vapour coeffs (max
  njpcofo ,&    ! Ozone coeffs
  nmwcldtop     ! Upper level for lwp calcs

  USE TOVCHN , ONLY : &
  ! Imported Array Variables with intent (in):
  gamma         ! "gamma factor" transmittance corrections

  USE PRFCON , ONLY : &
  ! Imported Scalar Variables with intent (in):
  nrttov,  &    ! RTTOV version number
  advsnd        ! Advanced sounders flag

  USE TAUCFN , ONLY : &
  ! Imported Array Variables with intent (in):
  cf

  USE EMISMW , ONLY : &
  ! Imported Array Variables with intent (in):
  mpol          ! Polarisation of each channel

  USE MSUFRQ , ONLY : &
  ! Imported Array Variables with intent (in):
  freq          ! Channel frequencies in ghz

  IMPLICIT NONE
  
  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER(KIND=JPIM) , INTENT(in) :: knpf   ! Number of profiles
  INTEGER(KIND=JPIM) , INTENT(in) :: knchpf ! Number of radiances (chans * profs).
  INTEGER(KIND=JPIM) , INTENT(in) :: ksat   ! Satellite index.

  ! Array  arguments with intent(in):
  INTEGER(KIND=JPIM) , INTENT(in) :: kchan(knchpf) ! Channel indices for each rad
  INTEGER(KIND=JPIM) , INTENT(in) :: kprof(knchpf) ! Profile indices for each rad
  REAL(KIND=JPRB), INTENT(in) :: sqq(njplev,knpf)  ! SQRT of secant(view path at surface)
  REAL(KIND=JPRB), INTENT(in) :: sqqa(njplev,knpf) ! SQWVAP*PATH  (used for amsu channels)
  REAL(KIND=JPRB), INTENT(in) :: sqqo(njplev,knpf) ! SQOZON * SQRT of secant
  REAL(KIND=JPRB), INTENT(in) :: xxm(njplev,knpf,njpcofm) ! Func. of profile for mixed gas
  REAL(KIND=JPRB), INTENT(in) :: xxw(njplev,knpf,njpcofw) ! ...... for water vapour
  REAL(KIND=JPRB), INTENT(in) :: xxo(njplev,knpf,njpcofo) ! ...... for ozone 
  REAL(KIND=JPRB), INTENT(in) :: xxc(njplev,knpf,1)       ! ...... for cloud liquid water 
  REAL(KIND=JPRB), INTENT(in) :: debyeprof(5,njplev,knpf) ! Functions of debye terms of 
                                               !   profile for cloud calc

  ! Array  arguments with intent(out):
  REAL(KIND=JPRB), INTENT(out) :: opdp(knchpf,njplev)    ! Optical depth from press 
                                              !    level to space
  REAL(KIND=JPRB), INTENT(out) :: opdpref(knchpf,njplev) ! same as OPDP but without 
                                              !   control check

  REAL(KIND=JPRB) :: sqtpth(jppf) ! Sqrt of XPATH

  ! Local parameters:
  INTEGER(KIND=JPIM), PARAMETER :: j183ghz = 45

  ! Local scalars:
  INTEGER(KIND=JPIM) :: j		! channel indice
  INTEGER(KIND=JPIM) :: jl		! level indice
  INTEGER(KIND=JPIM) :: ich	! channel number
  INTEGER(KIND=JPIM) :: ipf	! profile number
  REAL(KIND=JPRB) :: zxxw8, zxxw9	! Infrared functions 8 and 9 for Water Vapor
  REAL(KIND=JPRB) :: zxxo8, zxxo9	! Infrared functions 8 and 9 for Ozone
  LOGICAL :: linfrd     ! True if channel is Infrared
  LOGICAL :: l183ghz    ! True if channel is in the 183GHz band (AMSU-B)

  ! Cloud Liquid Water local variables
  REAL(KIND=JPRB) :: zf, zfsq, z34dif, z45dif, z1sq, z2sq, z1div, z2div
  REAL(KIND=JPRB) :: z1den, z2den, zastar, z1prod, z2prod, z3prod, z4prod
  REAL(KIND=JPRB) :: zbstar, zbstarsq, za2star, za2starsq, zdiv, zgstar
  REAL(KIND=JPRB) :: z1fsqz1sq, z2fsqz2sq
  REAL(KIND=JPRB) :: recip
  
  ! Local arrays:
  REAL(KIND=JPRB) :: opdpa(knchpf)        ! Workspace used in calculating opdp
  REAL(KIND=JPRB) :: zopdp(njplev,knchpf) ! Workspace used in calculating opdp

  !- End of header ------------------------------------------------------
  !
  !
  opdp(:,:) = 0.0
  opdpa(:)  = 0.0
  !     -----------------------------------------------------------------
  !*         1.   Calculate layer gaseous optical depths (* -1).
  !               --------- ----- ------- ------- ------ -------
  DO j = 1, knchpf
     ich     = kchan(j)
     ipf     = kprof(j)
     recip   = 1.0/sqtpth(ipf)
     l183ghz = .FALSE.
     !
     IF(ich >= j183ghz) l183ghz=.TRUE.
     ! To enable model comparison ... 
     IF(nrttov .LT. 6)  l183ghz=.FALSE.
     !
     linfrd = .TRUE.        
     IF(mpol(ich,ksat) > 0 .AND. &
          (ich <= jphir .OR. ich > (jphir+jpmsu)))linfrd = .FALSE.
     !
     DO jl = 1, jplev
        !
        !*         1.1  Uniformly mixed gases
        !
        ! All channels: use predictors from Matricardi 2000 
        zopdp(jl,j)=                             &
             cf(ksat)%m(jl,ich,1)*xxm(jl,ipf,1)+   &
             cf(ksat)%m(jl,ich,2)*xxm(jl,ipf,2)+   &
             cf(ksat)%m(jl,ich,3)*xxm(jl,ipf,3)+   &
             cf(ksat)%m(jl,ich,4)*xxm(jl,ipf,4)+   &
             cf(ksat)%m(jl,ich,5)*xxm(jl,ipf,5)+   &
             cf(ksat)%m(jl,ich,6)*xxm(jl,ipf,6)+   &
             cf(ksat)%m(jl,ich,7)*xxm(jl,ipf,7)+   &
             cf(ksat)%m(jl,ich,8)*xxm(jl,ipf,8)+   &
             cf(ksat)%m(jl,ich,9)*xxm(jl,ipf,9)+   &
             cf(ksat)%m(jl,ich,10)*xxm(jl,ipf,10)
     ENDDO
     !
     !*         1.2  Water vapour
     !
     IF(linfrd)THEN
        ! HIRS 1-20 & MSU:  Use predictors from Matricardi 2000 
        DO jl = 1, jplev
           zopdp(jl,j)=zopdp(jl,j)+                 &
                cf(ksat)%w(jl,ich,1)*xxw(jl,ipf,1)+   &
                cf(ksat)%w(jl,ich,2)*xxw(jl,ipf,2)+   &
                cf(ksat)%w(jl,ich,3)*xxw(jl,ipf,3)+   &
                cf(ksat)%w(jl,ich,4)*xxw(jl,ipf,4)+   &
                cf(ksat)%w(jl,ich,5)*xxw(jl,ipf,5)+   &
                cf(ksat)%w(jl,ich,6)*xxw(jl,ipf,6)+   &
                cf(ksat)%w(jl,ich,7)*xxw(jl,ipf,7)+   &
                cf(ksat)%w(jl,ich,8)*xxw(jl,ipf,8)+   &
                cf(ksat)%w(jl,ich,9)*xxw(jl,ipf,9)+   &
                cf(ksat)%w(jl,ich,10)*xxw(jl,ipf,10)+ & 
                cf(ksat)%w(jl,ich,11)*xxw(jl,ipf,11)+   &  
                cf(ksat)%w(jl,ich,12)*xxw(jl,ipf,12)+   & 
                cf(ksat)%w(jl,ich,13)*xxw(jl,ipf,13)+   & 
                cf(ksat)%w(jl,ich,14)*xxw(jl,ipf,14)+   & 
                cf(ksat)%w(jl,ich,15)*xxw(jl,ipf,15) 

           !
        ENDDO
     ELSEIF(.NOT. l183ghz) THEN
        ! Use AMSU predictors from Matricardi 2000 
        DO jl = 1, jplev
           zopdp(jl,j)=zopdp(jl,j)+                 &
                cf(ksat)%w(jl,ich,1)*xxw(jl,ipf,1)+   &
                cf(ksat)%w(jl,ich,2)*xxw(jl,ipf,2)+   &
                cf(ksat)%w(jl,ich,3)*xxw(jl,ipf,3)+   &
                cf(ksat)%w(jl,ich,4)*xxw(jl,ipf,4)+   &
                cf(ksat)%w(jl,ich,5)*xxw(jl,ipf,5)+   &
                cf(ksat)%w(jl,ich,6)*xxw(jl,ipf,6)+   &
                cf(ksat)%w(jl,ich,7)*xxw(jl,ipf,7)+   &
                cf(ksat)%w(jl,ich,8)*xxw(jl,ipf,8)+   &
                cf(ksat)%w(jl,ich,9)*xxw(jl,ipf,9)+   &
                cf(ksat)%w(jl,ich,10)*xxw(jl,ipf,10)+ &
                cf(ksat)%w(jl,ich,11)*xxw(jl,ipf,11)+   &
                cf(ksat)%w(jl,ich,12)*xxw(jl,ipf,12)+   &
                cf(ksat)%w(jl,ich,13)*xxw(jl,ipf,13)+   &
                cf(ksat)%w(jl,ich,14)*xxw(jl,ipf,14)+   &
                cf(ksat)%w(jl,ich,15)*xxw(jl,ipf,15)
        ENDDO
        !
     ELSE
        ! Use amsu predictors from Matricardi 2000 
        DO jl = 1, jplev
           zopdp(jl,j)=zopdp(jl,j)+                 &
                cf(ksat)%w(jl,ich,1)*xxw(jl,ipf,1)+   &
                cf(ksat)%w(jl,ich,2)*xxw(jl,ipf,2)+   &
                cf(ksat)%w(jl,ich,3)*xxw(jl,ipf,3)+   &
                cf(ksat)%w(jl,ich,4)*xxw(jl,ipf,4)+   &
                cf(ksat)%w(jl,ich,5)*xxw(jl,ipf,5)+   &
                cf(ksat)%w(jl,ich,6)*xxw(jl,ipf,6)+   &
                cf(ksat)%w(jl,ich,7)*xxw(jl,ipf,7)+   &
                cf(ksat)%w(jl,ich,8)*xxw(jl,ipf,8)+   &
                cf(ksat)%w(jl,ich,9)*xxw(jl,ipf,9)+   &
                cf(ksat)%w(jl,ich,10)*xxw(jl,ipf,10)+ &
                cf(ksat)%w(jl,ich,11)*xxw(jl,ipf,11)+   &
                cf(ksat)%w(jl,ich,12)*xxw(jl,ipf,12)+   &
                cf(ksat)%w(jl,ich,13)*xxw(jl,ipf,13)+   &
                cf(ksat)%w(jl,ich,14)*xxw(jl,ipf,14)+   &
                cf(ksat)%w(jl,ich,15)*xxw(jl,ipf,15)
        ENDDO
        !
     ENDIF
     !
     IF((linfrd .AND. ich < jphir).OR.(advsnd)) THEN
        ! All ozone channels:  use predictors from Matricardi 2000 
        DO jl = 1, jplev
           !*         1.3  Ozone  (only for IR channels)
           !
           zopdp(jl,j)=zopdp(jl,j)+                 &
                cf(ksat)%o(jl,ich,1)*xxo(jl,ipf,1)+   &
                cf(ksat)%o(jl,ich,2)*xxo(jl,ipf,2)+   &
                cf(ksat)%o(jl,ich,3)*xxo(jl,ipf,3)+   &
                cf(ksat)%o(jl,ich,4)*xxo(jl,ipf,4)+   &
                cf(ksat)%o(jl,ich,5)*xxo(jl,ipf,5)+   &
                cf(ksat)%o(jl,ich,6)*xxo(jl,ipf,6)+   &
                cf(ksat)%o(jl,ich,7)*xxo(jl,ipf,7)+   &
                cf(ksat)%o(jl,ich,8)*xxo(jl,ipf,8)+   &
                cf(ksat)%o(jl,ich,9)*xxo(jl,ipf,9)+   &
                cf(ksat)%o(jl,ich,10)*xxo(jl,ipf,10)  +  &
                cf(ksat)%o(jl,ich,11)*xxo(jl,ipf,11) 
        ENDDO
     ENDIF
     DO jl = 1, jplev
        !   
        !*         1.4   Cloud liquid water  (only for MW channels)
        !   
        IF(nrttov < 6) THEN
           zopdp(jl,j)    = zopdp(jl,j)
        ELSE
           IF (linfrd .OR. jl < nmwcldtop .OR. xxc(1,ipf,1) < -1.0) THEN
              zopdp(jl,j) = zopdp(jl,j)
           ELSE

 ! Calculate imaginary part of complex refractive index without using 
 ! complex Fortran as this is computationally expensive to run.
 !
 ! The refractive index is based on Liebe, Hufford and Manabe (1991) Int. J.
 ! Infrared and Millimeter Waves, 12, 659-671 except that for cloud
 ! with T>273.15 K the coefficients for this model have been recalculated to
 ! fit the measurements made at PIOM laboratory (Lamkaouchi, Balana and Ellison
 ! (1997) New permittivity data for sea water (30-100 GHz), Extension of ESA
 ! report 11197/94/NL/CN. The new model is described in English, Poulsen and
 ! Smith (1999), Proceedings of ATOVS workshop at ECMWF 2-5/9/99.
 !
 ! The code is written in a step by step format to ease interpretation of
 ! tangent-linear and adjoint code.

              zf       = freq(ich,ksat)
              zfsq     = zf*zf
              z34dif   = debyeprof(3,jl,ipf) - debyeprof(4,jl,ipf)
              z45dif   = debyeprof(4,jl,ipf) - debyeprof(5,jl,ipf)
              z1sq     = debyeprof(1,jl,ipf)*debyeprof(1,jl,ipf)
              z2sq     = debyeprof(2,jl,ipf)*debyeprof(2,jl,ipf)
              z1fsqz1sq= zfsq + z1sq
              z2fsqz2sq= zfsq + z2sq
              z1div    = 1.0/z1fsqz1sq
              z2div    = 1.0/z2fsqz2sq
              z1den    = z34dif*z1div
              z2den    = z45dif*z2div
              zastar   = debyeprof(3,jl,ipf) - zfsq*(z1den+z2den)
              z1prod   = z34dif*debyeprof(1,jl,ipf)
              z2prod   = z1prod*z1div
              z3prod   = z45dif*debyeprof(2,jl,ipf)
              z4prod   = z3prod*z2div
              zbstar   = -zf*(z2prod + z4prod)
              zbstarsq = zbstar*zbstar
              za2star  = zastar + 2.0
              za2starsq= za2star*za2star
              zdiv     = za2starsq + zbstarsq
              zgstar   = -3.0*zbstar/zdiv
              zopdp(jl,j) = zopdp(jl,j) - 1.5*zf*zgstar*xxc(jl,ipf,1) 
           ENDIF
        ENDIF
     ENDDO! End of level loop
  ENDDO! End of channel/profile loop

  DO jl = 1, jplev
     DO j = 1, knchpf
        ich = kchan(j)
        !     -----------------------------------------------------------------
        !          2.   Compute layer to space optical depths
        !               ------- ----- -- ----- ------- ------
        opdpa(j)   = opdpa(j)   + zopdp(jl,j)
        opdp(j,jl) = opdp(j,jl) + opdpa(j)
        !     -----------------------------------------------------------------
        !*         3.   Apply gamma corrections and change to +ve opt depth.
        !               ----- ----- ----------- --- ------ -- --- --- ------
        opdp(j,jl) = -opdp(j,jl)*gamma(ich,ksat)
        !               save old opdp-value in opdpref for use in ad,k,tl
        opdpref(j,jl) = opdp(j,jl)
        !     ------------------------------------------------------------------
        !          4.  Check for reasonable value
        !              ----- --- ---------- -----
        IF(jl == 1) THEN
           opdp(j,jl) = MAX(0._JPRB,opdp(j,jl))
        ELSE
           opdp(j,jl) = MAX(opdp(j,jl-1),opdp(j,jl))
        ENDIF
        !
     ENDDO! End of channel/profile loop
  ENDDO! End of level loop
  ! 
  RETURN
END SUBROUTINE OPDEP
