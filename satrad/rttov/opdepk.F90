!+ K of calculation of optical depths
!
SUBROUTINE OPDEPK &
     (knpf, kchan, kprof, knchpf, ksat,                              &
     opdp,  sqq, sqqa, sqqo, xxm, xxw, xxo, xxc, debyeprof ,         &
     opdp_d, opdpref_d, sqq_d, sqqa_d, sqqo_d,                       &
     xxm_d, xxw_d, xxo_d, xxc_d, debyeprof_d ,sqtpth)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

  !
  ! Description:
  !  K of routine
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
  nrttov, &        ! RTTOV version number
  advsnd           ! Advanced sounders flag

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
  REAL(KIND=JPRB), INTENT(inout) :: opdp_d(knchpf,njplev)   ! Optical depth from press 
                                                 !    level to space
  REAL(KIND=JPRB), INTENT(in) :: opdpref_d(knchpf,njplev)   ! same as OPDP but without 
                                                 !   control check

  ! Array  arguments with intent(inout):
  ! K
  REAL(KIND=JPRB), INTENT(inout) :: opdp(knchpf,njplev) ! Optical depth from press 
                                             !    level to space
  REAL(KIND=JPRB), INTENT(inout) :: sqq(njplev,knchpf)  ! SQRT of secant
  REAL(KIND=JPRB), INTENT(inout) :: sqqa(njplev,knchpf) ! SQWVAP*PATH  
  REAL(KIND=JPRB), INTENT(inout) :: sqqo(njplev,knchpf) ! SQOZON * SQRT of secant
  REAL(KIND=JPRB), INTENT(inout) :: xxm(njplev,knchpf,njpcofm) ! Func. of profile for MxG
  REAL(KIND=JPRB), INTENT(inout) :: xxw(njplev,knchpf,njpcofw) ! .... for water vapour
  REAL(KIND=JPRB), INTENT(inout) :: xxo(njplev,knchpf,njpcofo) ! .... for ozone 
  REAL(KIND=JPRB), INTENT(inout) :: xxc(njplev,knchpf,1)       ! .... for CLW
  REAL(KIND=JPRB), INTENT(inout) :: debyeprof(5,njplev,knchpf) ! Functions of debye terms 

  REAL(KIND=JPRB) :: sqtpth(jppf) ! Sqrt of XPATH

  ! Local parameters:
  INTEGER(KIND=JPIM), PARAMETER :: j183ghz = 45

  ! Local scalars:
  INTEGER(KIND=JPIM) :: j
  INTEGER(KIND=JPIM) :: jl
  INTEGER(KIND=JPIM) :: ich
  INTEGER(KIND=JPIM) :: ipf

  ! forward model
  real  :: zdivsqr_d
  REAL(KIND=JPRB)  :: z34dif_d, z45dif_d, z1sq_d, z2sq_d, z1div_d, z2div_d
  REAL(KIND=JPRB)  :: z1den_d, z2den_d, zastar_d, z1prod_d, z2prod_d, z3prod_d, z4prod_d
  REAL(KIND=JPRB)  :: zbstar_d, zbstarsq_d, za2star_d, za2starsq_d, zdiv_d, zgstar_d
  REAL(KIND=JPRB)  :: z1fsqz1sq_d, z2fsqz2sq_d
  REAL(KIND=JPRB)  :: zopdp_d(njplev,knchpf)

  ! K
  real  :: zcl
  REAL(KIND=JPRB)  :: zf, zfsq, z34dif, z45dif, z1sq, z2sq, z1div, z2div
  REAL(KIND=JPRB)  :: z1den, z2den, zastar, z1prod, z2prod, z3prod, z4prod
  REAL(KIND=JPRB)  :: zbstar, zbstarsq, za2star, za2starsq, zdiv, zgstar
  REAL(KIND=JPRB)  :: z1fsqz1sq, z2fsqz2sq
  REAL(KIND=JPRB)  :: recip

  REAL(KIND=JPRB)  :: zxxw8, zxxw9
  real :: zok, zok8, zok9
  real :: zook
  real :: zwk, zwk8, zwk9
  real :: zwwk, zwwk1, zwwk2
  real :: zmk
  LOGICAL :: linfrd
  LOGICAL :: l183ghz
  
  ! Local arrays:
  REAL(KIND=JPRB)  :: opdpa(knchpf)      ! Workspace used in calculating opdp
  REAL(KIND=JPRB)  :: zopdp(njplev,knchpf)
  !- End of header ------------------------------------------------------
  !

  !
  !
  opdpa(:)    = 0.0
  zopdp_d(:,:)= 0.0
  
  
  do jl = njplev, 1, -1
     do j = 1, knchpf
        ich = kchan(j)
        ipf = kprof(j)
        !         
        ! 4.   Check for reasonable value
        ! ----- --- ---------- -----
        if(jl == 1) then
           if (opdpref_d(j,jl) < 0.) opdp(j,jl)=0.
        else
           if (opdpref_d(j,jl) < opdp_d(j,jl)) then
              opdp(j,jl-1) = opdp(j,jl-1)+opdp(j,jl)
              opdp(j,jl)   = 0.
           endif
        endif

        ! Reset opdep_d in case it is going to be used again
        ! -------------------------------------------------
        opdp_d(j,jl) = opdpref_d(j,jl)
        !
        !* 3.   Apply gamma corrections and change to +ve opt depth.
        ! ----- ----- ----------- --- ------ -- --- --- ------
        opdp(j,jl)  = -opdp(j,jl)*gamma(ich,ksat)
        opdpa(j)    = opdpa(j) + opdp(j,jl)
        zopdp(jl,j) = opdpa(j)
     ENDDO
  ENDDO

  !
  ! -----------------------------------------------------------------
  !* 1.   Calculate gaseous optical depths (* -1).
  ! --------- ------- ------- ------ -------
  do j=1,knchpf
     ich = kchan(j)
     ipf = kprof(j)
     !
     recip   = 1.0/sqtpth(ipf)
     l183ghz = .false.
     if(ich >= j183ghz) l183ghz = .true.
     ! To enable model comparison ... 
     if(nrttov < 6)  l183ghz=.false.
     !
     linfrd = .true.
     if(mpol(ich,ksat) > 0 .and.       &
          (ich <= jphir .or. ich > (jphir+jpmsu))) linfrd = .false. 
     !
     !*  1.4  Cloud liquid water (microwave channels only)
     do jl = njplev, 1, -1
        !
        if(nrttov < 6) then
           zopdp(jl,j) = zopdp(jl,j)
        else
           if (linfrd .or. jl < nmwcldtop .or. xxc(1,ipf,1) < -1.0) then
              zopdp(jl,j) = zopdp(jl,j) 
           else
              ! Repeat direct code
              zf          = freq(ich,ksat)
              zfsq        = zf*zf
              z34dif_d    = debyeprof_d(3,jl,ipf) - debyeprof_d(4,jl,ipf)
              z45dif_d    = debyeprof_d(4,jl,ipf) - debyeprof_d(5,jl,ipf)
              z1sq_d      = debyeprof_d(1,jl,ipf)*debyeprof_d(1,jl,ipf)
              z2sq_d      = debyeprof_d(2,jl,ipf)*debyeprof_d(2,jl,ipf)
              z1fsqz1sq_d = zfsq + z1sq_d
              z2fsqz2sq_d = zfsq + z2sq_d
              z1div_d     = 1.0/z1fsqz1sq_d
              z2div_d     = 1.0/z2fsqz2sq_d
              z1den_d     = z34dif_d*z1div_d
              z2den_d     = z45dif_d*z2div_d
              zastar_d    = debyeprof_d(3,jl,ipf) - zfsq*(z1den_d + z2den_d)
              z1prod_d    = z34dif_d*debyeprof_d(1,jl,ipf)
              z2prod_d    = z1prod_d*z1div_d
              z3prod_d    = z45dif_d*debyeprof_d(2,jl,ipf)
              z4prod_d    = z3prod_d*z2div_d
              zbstar_d    = -zf*(z2prod_d + z4prod_d)
              zbstarsq_d  = zbstar_d*zbstar_d
              za2star_d   = zastar_d + 2.0
              za2starsq_d = za2star_d*za2star_d
              zdiv_d      = za2starsq_d + zbstarsq_d
              zgstar_d    = -3.0*zbstar_d/zdiv_d
              zopdp_d(jl,j) = zopdp_d(jl,j) - 1.5*zf*zgstar_d*xxc_d(jl,ipf,1) 
              ! Now do K code            
              zcl         = -zopdp(jl,j)
              zgstar      = 1.5*zf*zcl*xxc_d(jl,ipf,1)
              zdivsqr_d   = 1.0/(zdiv_d*zdiv_d)
              zdiv        = 3.0*(zgstar*zbstar_d)*zdivsqr_d
              zbstar      = -3.0*(zdiv_d*zgstar)*zdivsqr_d
              za2starsq   = zdiv
              zbstarsq    = zdiv
              za2star     = 2.0*za2star_d*za2starsq
              zastar      = za2star
              zbstar      = zbstar + 2.0*zbstar_d*zbstarsq
              z4prod      = -zf*zbstar
              z2prod      = -zf*zbstar
              z3prod      = z2div_d*z4prod
              z2div       = z3prod_d*z4prod
              z45dif      = z3prod*debyeprof_d(2,jl,ipf)
              debyeprof(2,jl,j) = debyeprof(2,jl,j) + z45dif_d*z3prod
              z1prod      = z1div_d*z2prod
              z1div       = z1prod_d*z2prod
              z34dif      = z1prod*debyeprof_d(1,jl,ipf)
              debyeprof(1,jl,j) = debyeprof(1,jl,j) + z34dif_d*z1prod
              debyeprof(3,jl,j) = debyeprof(3,jl,j) + zastar
              z1den       = -zfsq*zastar
              z2den       = -zfsq*zastar
              z2div       = z2div + z45dif_d*z2den
              z45dif      = z45dif + z2div_d*z2den
              z1div       = z1div + z34dif_d*z1den
              z34dif      = z34dif + z1div_d*z1den
              z2fsqz2sq   = -z2div/(z2fsqz2sq_d*z2fsqz2sq_d)
              z1fsqz1sq   = -z1div/(z1fsqz1sq_d*z1fsqz1sq_d)
              z2sq        = z2fsqz2sq           
              z1sq        = z1fsqz1sq 
              debyeprof(2,jl,j) = debyeprof(2,jl,j)                   &
                                    + 2.0*debyeprof_d(2,jl,ipf)*z2sq        
              debyeprof(1,jl,j) = debyeprof(1,jl,j)                   &
                                    + 2.0*debyeprof_d(1,jl,ipf)*z1sq
              debyeprof(4,jl,j) = debyeprof(4,jl,j) + z45dif
              debyeprof(5,jl,j) = debyeprof(5,jl,j) - z45dif
              debyeprof(3,jl,j) = debyeprof(3,jl,j) + z34dif
              debyeprof(4,jl,j) = debyeprof(4,jl,j) - z34dif
              xxc(jl,j,1)       = xxc(jl,j,1)   + 1.5*zf*zgstar_d*zcl
           ENDIF
        ENDIF
     ENDDO
     !               
     !* 1.3  Ozone (for HIRS channels only)
     !
     if((linfrd .and. ich < jphir).OR.(advsnd)) then
        ! All ozone channels: use predictors from Matricardi 2000 
        do jl = njplev, 1, -1
              XXO(JL,J,11)=XXO(JL,J,11)+CF(KSAT)%O(JL,ICH,11) *ZOPDP(JL,J)
              XXO(JL,J,10)=XXO(JL,J,10)+CF(KSAT)%O(JL,ICH,10) *ZOPDP(JL,J)
              XXO(JL,J,9) =XXO(JL,J,9) +CF(KSAT)%O(JL,ICH,9)  *ZOPDP(JL,J)
              XXO(JL,J,8) =XXO(JL,J,8) +CF(KSAT)%O(JL,ICH,8)  *ZOPDP(JL,J)
              XXO(JL,J,7) =XXO(JL,J,7) +CF(KSAT)%O(JL,ICH,7)  *ZOPDP(JL,J)
              XXO(JL,J,6) =XXO(JL,J,6) +CF(KSAT)%O(JL,ICH,6)  *ZOPDP(JL,J)
              XXO(JL,J,5) =XXO(JL,J,5) +CF(KSAT)%O(JL,ICH,5)  *ZOPDP(JL,J)
              XXO(JL,J,4) =XXO(JL,J,4) +CF(KSAT)%O(JL,ICH,4)  *ZOPDP(JL,J)
              XXO(JL,J,3) =XXO(JL,J,3) +CF(KSAT)%O(JL,ICH,3)  *ZOPDP(JL,J)
              XXO(JL,J,2) =XXO(JL,J,2) +CF(KSAT)%O(JL,ICH,2)  *ZOPDP(JL,J)
              XXO(JL,J,1) =XXO(JL,J,1) +CF(KSAT)%O(JL,ICH,1)  *ZOPDP(JL,J)
        enddo
     ENDIF
     !
     !* 1.2  Water vapour
     !
     if(linfrd) then
        ! HIRS 1-20 & MSU: use predictors from Matricardi 2000 
        do jl = njplev, 1, -1
           XXW(JL,J,15)=XXW(JL,J,15)+CF(KSAT)%W(JL,ICH,15) *ZOPDP(JL,J)
          XXW(JL,J,14)=XXW(JL,J,14)+CF(KSAT)%W(JL,ICH,14) *ZOPDP(JL,J)
          XXW(JL,J,13)=XXW(JL,J,13)+CF(KSAT)%W(JL,ICH,13) *ZOPDP(JL,J)
          XXW(JL,J,12)=XXW(JL,J,12)+CF(KSAT)%W(JL,ICH,12) *ZOPDP(JL,J)
          XXW(JL,J,11)=XXW(JL,J,11)+CF(KSAT)%W(JL,ICH,11) *ZOPDP(JL,J)
          XXW(JL,J,10)=XXW(JL,J,10)+CF(KSAT)%W(JL,ICH,10) *ZOPDP(JL,J)
          XXW(JL,J,9) =XXW(JL,J,9) +CF(KSAT)%W(JL,ICH,9)  *ZOPDP(JL,J)
          XXW(JL,J,8) =XXW(JL,J,8) +CF(KSAT)%W(JL,ICH,8)  *ZOPDP(JL,J)
          XXW(JL,J,7) =XXW(JL,J,7) +CF(KSAT)%W(JL,ICH,7)  *ZOPDP(JL,J)
          XXw(JL,J,6) =XXW(JL,J,6) +CF(KSAT)%W(JL,ICH,6)  *ZOPDP(JL,J)
          XXW(JL,J,5) =XXW(JL,J,5) +CF(KSAT)%W(JL,ICH,5)  *ZOPDP(JL,J)
          XXw(JL,J,4) =XXW(JL,J,4) +CF(KSAT)%W(JL,ICH,4)  *ZOPDP(JL,J)
          XXW(JL,J,3) =XXW(JL,J,3) +CF(KSAT)%W(JL,ICH,3)  *ZOPDP(JL,J)
          XXW(JL,J,2) =XXW(JL,J,2) +CF(KSAT)%W(JL,ICH,2)  *ZOPDP(JL,J)
          XXW(JL,J,1) =XXW(JL,J,1) +CF(KSAT)%W(JL,ICH,1)  *ZOPDP(JL,J)
        enddo
     elseif(.not. l183ghz) then
        ! Use AMSU predictors from Matricardi 2000 
        do jl = njplev,1,-1
        XXW(JL,J,15)=XXW(JL,J,15)+CF(KSAT)%W(JL,ICH,15) *ZOPDP(JL,J)
          XXW(JL,J,14)=XXW(JL,J,14)+CF(KSAT)%W(JL,ICH,14) *ZOPDP(JL,J)
          XXW(JL,J,13)=XXW(JL,J,13)+CF(KSAT)%W(JL,ICH,13) *ZOPDP(JL,J)
          XXW(JL,J,12)=XXW(JL,J,12)+CF(KSAT)%W(JL,ICH,12) *ZOPDP(JL,J)
          XXW(JL,J,11)=XXW(JL,J,11)+CF(KSAT)%W(JL,ICH,11) *ZOPDP(JL,J)
          XXW(JL,J,10)=XXW(JL,J,10)+CF(KSAT)%W(JL,ICH,10) *ZOPDP(JL,J)
          XXW(JL,J,9) =XXW(JL,J,9) +CF(KSAT)%W(JL,ICH,9)  *ZOPDP(JL,J)
          XXW(JL,J,8) =XXW(JL,J,8) +CF(KSAT)%W(JL,ICH,8)  *ZOPDP(JL,J)
          XXW(JL,J,7) =XXW(JL,J,7) +CF(KSAT)%W(JL,ICH,7)  *ZOPDP(JL,J)
          XXw(JL,J,6) =XXW(JL,J,6) +CF(KSAT)%W(JL,ICH,6)  *ZOPDP(JL,J)
          XXW(JL,J,5) =XXW(JL,J,5) +CF(KSAT)%W(JL,ICH,5)  *ZOPDP(JL,J)
          XXw(JL,J,4) =XXW(JL,J,4) +CF(KSAT)%W(JL,ICH,4)  *ZOPDP(JL,J)
          XXW(JL,J,3) =XXW(JL,J,3) +CF(KSAT)%W(JL,ICH,3)  *ZOPDP(JL,J)
          XXW(JL,J,2) =XXW(JL,J,2) +CF(KSAT)%W(JL,ICH,2)  *ZOPDP(JL,J)
          XXW(JL,J,1) =XXW(JL,J,1) +CF(KSAT)%W(JL,ICH,1)  *ZOPDP(JL,J)

        ENDDO
     ELSE
        ! use AMSU predictors from Matricardi 2000 
        do jl = jplev,1,-1
         XXW(JL,J,15)=XXW(JL,J,15)+CF(KSAT)%W(JL,ICH,15) *ZOPDP(JL,J)
          XXW(JL,J,14)=XXW(JL,J,14)+CF(KSAT)%W(JL,ICH,14) *ZOPDP(JL,J)
          XXW(JL,J,13)=XXW(JL,J,13)+CF(KSAT)%W(JL,ICH,13) *ZOPDP(JL,J)
          XXW(JL,J,12)=XXW(JL,J,12)+CF(KSAT)%W(JL,ICH,12) *ZOPDP(JL,J)
          XXW(JL,J,11)=XXW(JL,J,11)+CF(KSAT)%W(JL,ICH,11) *ZOPDP(JL,J)
          XXW(JL,J,10)=XXW(JL,J,10)+CF(KSAT)%W(JL,ICH,10) *ZOPDP(JL,J)
          XXW(JL,J,9) =XXW(JL,J,9) +CF(KSAT)%W(JL,ICH,9)  *ZOPDP(JL,J)
          XXW(JL,J,8) =XXW(JL,J,8) +CF(KSAT)%W(JL,ICH,8)  *ZOPDP(JL,J)
          XXW(JL,J,7) =XXW(JL,J,7) +CF(KSAT)%W(JL,ICH,7)  *ZOPDP(JL,J)
          XXw(JL,J,6) =XXW(JL,J,6) +CF(KSAT)%W(JL,ICH,6)  *ZOPDP(JL,J)
          XXW(JL,J,5) =XXW(JL,J,5) +CF(KSAT)%W(JL,ICH,5)  *ZOPDP(JL,J)
          XXw(JL,J,4) =XXW(JL,J,4) +CF(KSAT)%W(JL,ICH,4)  *ZOPDP(JL,J)
          XXW(JL,J,3) =XXW(JL,J,3) +CF(KSAT)%W(JL,ICH,3)  *ZOPDP(JL,J)
          XXW(JL,J,2) =XXW(JL,J,2) +CF(KSAT)%W(JL,ICH,2)  *ZOPDP(JL,J)
          XXW(JL,J,1) =XXW(JL,J,1) +CF(KSAT)%W(JL,ICH,1)  *ZOPDP(JL,J)

        enddo
     ENDIF
     !
     !* 1.1  Uniformly mixed gases
     !
     ! all channels: use predictors from Matricardi 2000 
     do jl = njplev,1,-1
       XXM(JL,J,10)=XXM(JL,J,10)+CF(KSAT)%M(JL,ICH,10)*ZOPDP(JL,J)
          XXM(JL,J,9) =XXM(JL,J,9)+CF(KSAT)%M(JL,ICH,9)*ZOPDP(JL,J)
          XXM(JL,J,8) =XXM(JL,J,8)+CF(KSAT)%M(JL,ICH,8)*ZOPDP(JL,J)
          XXM(JL,J,7) =XXM(JL,J,7)+CF(KSAT)%M(JL,ICH,7)*ZOPDP(JL,J)
          XXM(JL,J,6) =XXM(JL,J,6)+CF(KSAT)%M(JL,ICH,6)*ZOPDP(JL,J)
          XXM(JL,J,5) =XXM(JL,J,5)+CF(KSAT)%M(JL,ICH,5)*ZOPDP(JL,J)
          XXM(JL,J,4) =XXM(JL,J,4)+CF(KSAT)%M(JL,ICH,4)*ZOPDP(JL,J)
          XXM(JL,J,3) =XXM(JL,J,3)+CF(KSAT)%M(JL,ICH,3)*ZOPDP(JL,J)
          XXM(JL,J,2) =XXM(JL,J,2)+CF(KSAT)%M(JL,ICH,2)*ZOPDP(JL,J)
          XXM(JL,J,1) =XXM(JL,J,1)+CF(KSAT)%M(JL,ICH,1)*ZOPDP(JL,J)
     enddo
  ENDDO
  RETURN
END SUBROUTINE OPDEPK
