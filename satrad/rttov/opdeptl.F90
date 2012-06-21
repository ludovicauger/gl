!+ Tangent linear of calculation of optical depths
!
SUBROUTINE OPDEPTL &
     (knpf, kchan, kprof, knchpf, ksat,                              &
     opdp,  sqq, sqqa, sqqo, xxm, xxw, xxo, xxc, debyeprof ,         &
     opdp_d, opdpref_d, sqq_d, sqqa_d, sqqo_d,                       &
     xxm_d, xxw_d, xxo_d, xxc_d, debyeprof_d,sqtpth )
USE PARKIND1  ,ONLY : JPIM     ,JPRB

  !
  ! Description:
  !  TL of routine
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
  nrttov, &     ! RTTOV version number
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
  ! Forward model
  REAL(KIND=JPRB), INTENT(in) :: sqq_d(njplev,knpf)  ! SQRT of secant
  REAL(KIND=JPRB), INTENT(in) :: sqqa_d(njplev,knpf) ! SQWVAP*PATH 
  REAL(KIND=JPRB), INTENT(in) :: sqqo_d(njplev,knpf) ! SQOZON * SQRT of secant
  REAL(KIND=JPRB), INTENT(in) :: xxm_d(njplev,knpf,njpcofm) ! Func. of profile for MxG
        !xxm_d is not used but kept for similarity with other variables
  REAL(KIND=JPRB), INTENT(in) :: xxw_d(njplev,knpf,njpcofw) ! ..... for water vapour
  REAL(KIND=JPRB), INTENT(in) :: xxo_d(njplev,knpf,njpcofo) ! ..... for ozone 
  REAL(KIND=JPRB), INTENT(in) :: xxc_d(njplev,knpf,1)       ! ..... for cloud liquid water
  REAL(KIND=JPRB), INTENT(in) :: debyeprof_d(5,njplev,knpf) ! Functions of debye terms of 
                                                 !   profile for cloud calc
  REAL(KIND=JPRB), INTENT(in) :: opdp_d(knchpf,njplev)      ! Optical depth from press 
                                                 !    level to space
  REAL(KIND=JPRB), INTENT(in) :: opdpref_d(knchpf,njplev)   ! same as OPDP but without 
                                                 !   control check
  ! Tangent linear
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
  ! Tangent linear
  REAL(KIND=JPRB), INTENT(out) :: opdp(knchpf,njplev)    ! Optical depth from press 
                                              !    level to space

  REAL(KIND=JPRB) :: sqtpth(jppf) ! Sqrt of XPATH

  ! Local parameters:
  INTEGER(KIND=JPIM), PARAMETER :: j183ghz = 45

  ! Local scalars:
  INTEGER(KIND=JPIM) :: j
  INTEGER(KIND=JPIM) :: jl
  INTEGER(KIND=JPIM) :: ich
  INTEGER(KIND=JPIM) :: ipf

  ! forward model
  REAL(KIND=JPRB)  :: z34dif_d, z45dif_d, z1sq_d, z2sq_d, z1div_d, z2div_d
  REAL(KIND=JPRB)  :: z1den_d, z2den_d, zastar_d, z1prod_d, z2prod_d, z3prod_d, z4prod_d
  REAL(KIND=JPRB)  :: zbstar_d, zbstarsq_d, za2star_d, za2starsq_d, zdiv_d, zgstar_d
  REAL(KIND=JPRB)  :: z1fsqz1sq_d, z2fsqz2sq_d

  REAL(KIND=JPRB)  :: zf, zfsq, z34dif, z45dif, z1sq, z2sq, z1div, z2div
  REAL(KIND=JPRB)  :: z1den, z2den, zastar, z1prod, z2prod, z3prod, z4prod
  REAL(KIND=JPRB)  :: zbstar, zbstarsq, za2star, za2starsq, zdiv, zgstar
  REAL(KIND=JPRB)  :: z1fsqz1sq, z2fsqz2sq
  REAL(KIND=JPRB)  :: recip

  REAL(KIND=JPRB)  :: zxxw8, zxxw9
  REAL(KIND=JPRB)  :: zxxo8, zxxo9
  LOGICAL :: linfrd
  LOGICAL :: l183ghz
  
  ! Local arrays:
  REAL(KIND=JPRB)  :: opdpa(knchpf)      ! Workspace used in calculating opdp
  REAL(KIND=JPRB)  :: zopdp(njplev,knchpf)
  !- End of header ------------------------------------------------------
  !

  !
  !
  opdp(:,:)   = 0.0
  opdpa(:)    = 0.0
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
     DO jl = 1, njplev
        !
        !*         1.1  Uniformly mixed gases
        !
        ! All channels: use predictors from EYRE 1991 
        ! All terms have the XXMs as the linearized variables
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
        ! InfraRed
        ! HIRS 1-20 & MSU:  Use predictors from RAYER 1995 
        ! For terms with SQQ as the linearized variable
        DO jl = 1, njplev
           zopdp(jl,j)=zopdp(jl,j)+                   &
                 cf(ksat)%w(jl,ich,1)*xxw(jl,ipf,1)+  &
                 cf(ksat)%w(jl,ich,2)*xxw(jl,ipf,2)+  &
                 cf(ksat)%w(jl,ich,3)*xxw(jl,ipf,3)+  &
                 cf(ksat)%w(jl,ich,4)*xxw(jl,ipf,4)+  &
                 cf(ksat)%w(jl,ich,5)*xxw(jl,ipf,5)+  &
                 cf(ksat)%w(jl,ich,6)*xxw(jl,ipf,6)+  &
                 cf(ksat)%w(jl,ich,7)*xxw(jl,ipf,7)+  &
                 cf(ksat)%w(jl,ich,8)*xxw(jl,ipf,8)+  &
                 cf(ksat)%w(jl,ich,9)*xxw(jl,ipf,9)+  &
                 cf(ksat)%w(jl,ich,10)*xxw(jl,ipf,10)+  &
                 cf(ksat)%w(jl,ich,11)*xxw(jl,ipf,11)+  &
                 cf(ksat)%w(jl,ich,12)*xxw(jl,ipf,12)+  &
                 cf(ksat)%w(jl,ich,13)*xxw(jl,ipf,13)+  &
                 cf(ksat)%w(jl,ich,14)*xxw(jl,ipf,14)+  &
                 cf(ksat)%w(jl,ich,15)*xxw(jl,ipf,15)  


           !
        ENDDO
     ELSEIF(.NOT. l183ghz) THEN
        ! Use AMSU predictors from SAUNDERS et al. 1999  
        ! For terms with SQQA as the linearized variable
        DO jl = 1, njplev
           zopdp(jl,j)=zopdp(jl,j)+                     &
                 cf(ksat)%w(jl,ich,1)*xxw(jl,ipf,1)+  &
                 cf(ksat)%w(jl,ich,2)*xxw(jl,ipf,2)+  &
                 cf(ksat)%w(jl,ich,3)*xxw(jl,ipf,3)+  &
                 cf(ksat)%w(jl,ich,4)*xxw(jl,ipf,4)+  &
                 cf(ksat)%w(jl,ich,5)*xxw(jl,ipf,5)+  &
                 cf(ksat)%w(jl,ich,6)*xxw(jl,ipf,6)+  &
                 cf(ksat)%w(jl,ich,7)*xxw(jl,ipf,7)+  &
                 cf(ksat)%w(jl,ich,8)*xxw(jl,ipf,8)+  &
                 cf(ksat)%w(jl,ich,9)*xxw(jl,ipf,9)+  &
                 cf(ksat)%w(jl,ich,10)*xxw(jl,ipf,10)+  &
                 cf(ksat)%w(jl,ich,11)*xxw(jl,ipf,11)+  &
                 cf(ksat)%w(jl,ich,12)*xxw(jl,ipf,12)+  &
                 cf(ksat)%w(jl,ich,13)*xxw(jl,ipf,13)+  &
                 cf(ksat)%w(jl,ich,14)*xxw(jl,ipf,14)+  &
                 cf(ksat)%w(jl,ich,15)*xxw(jl,ipf,15)

        ENDDO
     ELSE
        ! Use amsu predictors from DEBLONDE 1999 
        ! For terms with SQQ as the linearized variable
        DO jl = 1, njplev
                zopdp(jl,j)=zopdp(jl,j)+                     &
                 cf(ksat)%w(jl,ich,1)*xxw(jl,ipf,1)+  &
                 cf(ksat)%w(jl,ich,2)*xxw(jl,ipf,2)+  &
                 cf(ksat)%w(jl,ich,3)*xxw(jl,ipf,3)+  &
                 cf(ksat)%w(jl,ich,4)*xxw(jl,ipf,4)+  &
                 cf(ksat)%w(jl,ich,5)*xxw(jl,ipf,5)+  &
                 cf(ksat)%w(jl,ich,6)*xxw(jl,ipf,6)+  &
                 cf(ksat)%w(jl,ich,7)*xxw(jl,ipf,7)+  &
                 cf(ksat)%w(jl,ich,8)*xxw(jl,ipf,8)+  &
                 cf(ksat)%w(jl,ich,9)*xxw(jl,ipf,9)+  &
                 cf(ksat)%w(jl,ich,10)*xxw(jl,ipf,10)+  &
                 cf(ksat)%w(jl,ich,11)*xxw(jl,ipf,11)+  &
                 cf(ksat)%w(jl,ich,12)*xxw(jl,ipf,12)+  &
                 cf(ksat)%w(jl,ich,13)*xxw(jl,ipf,13)+  &
                 cf(ksat)%w(jl,ich,14)*xxw(jl,ipf,14)+  &
                 cf(ksat)%w(jl,ich,15)*xxw(jl,ipf,15)
        ENDDO
     ENDIF
     !*         1.3  Ozone  (only for IR channels)
     !
     IF((linfrd .AND. ich < jphir).OR.(advsnd)) THEN
        ! All ozone channels:  use predictors from RAYER 1995 
        ! For terms with SQQO as the linearized variable
        DO jl = 1, njplev
           zopdp(jl,j)=zopdp(jl,j)+ &
                 cf(ksat)%o(jl,ich,1)*xxo(jl,ipf,1)+   &
                 cf(ksat)%o(jl,ich,2)*xxo(jl,ipf,2)+   &
                 cf(ksat)%o(jl,ich,3)*xxo(jl,ipf,3)+   &
                 cf(ksat)%o(jl,ich,4)*xxo(jl,ipf,4)+   &
                 cf(ksat)%o(jl,ich,5)*xxo(jl,ipf,5)+   &
                 cf(ksat)%o(jl,ich,6)*xxo(jl,ipf,6)+   &
                 cf(ksat)%o(jl,ich,7)*xxo(jl,ipf,7)+   &
                 cf(ksat)%o(jl,ich,8)*xxo(jl,ipf,8)+   &
                 cf(ksat)%o(jl,ich,9)*xxo(jl,ipf,9)+   &
                 cf(ksat)%o(jl,ich,10)*xxo(jl,ipf,10)+   &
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
              ! Repeat direct code  (see comments in opdep.f)

              zf       = freq(ich,ksat)
              zfsq     = zf*zf
              z34dif_d   = debyeprof_d(3,jl,ipf) - debyeprof_d(4,jl,ipf)
              z45dif_d   = debyeprof_d(4,jl,ipf) - debyeprof_d(5,jl,ipf)
              z1sq_d     = debyeprof_d(1,jl,ipf)*debyeprof_d(1,jl,ipf)
              z2sq_d     = debyeprof_d(2,jl,ipf)*debyeprof_d(2,jl,ipf)
              z1fsqz1sq_d= zfsq + z1sq_d
              z2fsqz2sq_d= zfsq + z2sq_d
              z1div_d    = 1.0/z1fsqz1sq_d
              z2div_d    = 1.0/z2fsqz2sq_d
              z1den_d    = z34dif_d*z1div_d
              z2den_d    = z45dif_d*z2div_d
              zastar_d   = debyeprof_d(3,jl,ipf) - zfsq*(z1den_d+z2den_d)
              z1prod_d   = z34dif_d*debyeprof_d(1,jl,ipf)
              z2prod_d   = z1prod_d*z1div_d
              z3prod_d   = z45dif_d*debyeprof_d(2,jl,ipf)
              z4prod_d   = z3prod_d*z2div_d
              zbstar_d   = -zf*(z2prod_d + z4prod_d)
              zbstarsq_d = zbstar_d*zbstar_d
              za2star_d  = zastar_d + 2.0
              za2starsq_d= za2star_d*za2star_d
              zdiv_d     = za2starsq_d + zbstarsq_d
              zgstar_d   = -3.0*zbstar_d/zdiv_d

              ! Now compute tangent-linear code

              z34dif     = debyeprof(3,jl,ipf) - debyeprof(4,jl,ipf)
              z45dif     = debyeprof(4,jl,ipf) - debyeprof(5,jl,ipf)
              z1sq       = 2.0*debyeprof_d(1,jl,ipf)*debyeprof(1,jl,ipf)
              z2sq       = 2.0*debyeprof_d(2,jl,ipf)*debyeprof(2,jl,ipf)
              z1fsqz1sq  = z1sq
              z2fsqz2sq  = z2sq
              z1div      = -z1fsqz1sq/(z1fsqz1sq_d*z1fsqz1sq_d)
              z2div      = -z2fsqz2sq/(z2fsqz2sq_d*z2fsqz2sq_d)
              z1den      = z34dif_d*z1div + z34dif*z1div_d
              z2den      = z45dif_d*z2div + z45dif*z2div_d
              zastar     = debyeprof(3,jl,ipf) - zfsq*(z1den+z2den)
              z1prod     = z34dif*debyeprof_d(1,jl,ipf)                 &
                           + z34dif_d*debyeprof(1,jl,ipf)
              z2prod     = z1prod*z1div_d + z1prod_d*z1div
              z3prod     = z45dif*debyeprof_d(2,jl,ipf)                 &
                           + z45dif_d*debyeprof(2,jl,ipf)
              z4prod     = z3prod*z2div_d + z3prod_d*z2div
              zbstar     = -zf*(z2prod + z4prod)
              zbstarsq   = 2.0*zbstar_d*zbstar
              za2star    = zastar
              za2starsq  = 2.0*za2star_d*za2star
              zdiv       = za2starsq + zbstarsq
              zgstar     = -3.0*(zdiv_d*zbstar - zdiv*zbstar_d)/(zdiv_d*zdiv_d)
              zopdp(jl,j)= zopdp(jl,j) - 1.5*zf*(zgstar*xxc_d(jl,ipf,1)  &
                           + zgstar_d*xxc(jl,ipf,1))   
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
        !     ------------------------------------------------------------------
        !          4.  Check for reasonable value
        !              ----- --- ---------- -----
        IF(jl == 1) THEN
           IF(opdpref_d(j,jl) < 0.) opdp(j,jl)=0.
        ELSE
           IF(opdpref_d(j,jl) < opdp_d(j,jl)) THEN
              opdp(j,jl) = opdp(j,jl-1)
           ENDIF
        ENDIF
        !
     ENDDO! End of channel/profile loop
  ENDDO! End of level loop
  ! 
  RETURN
END SUBROUTINE OPDEPTL
