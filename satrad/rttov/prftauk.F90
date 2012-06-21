!+ adjoint to store profile variables for transmittance calc.
!
SUBROUTINE PRFTAUK &
 (knpf, kprof, knchpf,                                                  &
 sqwvap,   sqozon,   sqq,   sqqa,   sqqo,   xxm,   xxw,   xxo,   xxc,   &
 sqwvap_d, sqozon_d, sqq_d, sqqa_d, sqqo_d, xxm_d, xxw_d, xxo_d, xxc_d, ksat, &
 xpath,temp,temp_d,wmix,wmix_d,ozon,ozon_d,cldw)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
! Description:
! AD of routine to
! To calculate and store the profile variables required
! in subsequent transmittance calculations.
!
! Method:
!          J.R.EYRE       *ECMWF*        09/04/91.
!   
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
!          13/8/92.  FOR VERSION 2.  MOVE OUTPUTS TO ARGUMENTS.
!          7/1/97    FOR VERSION 3. MODIFY WATER VAPOUR PREDICTORS
!          2/7/97    FOR VERSION 4. INCLUDE OZONE IN FULL
!         20/6/97    FOR VERSION 4  Modify for full ozone 
!         9/7/98     FOR version 5
!         20/8/99    Addedcloud liquid water (S. English)
!         18/8/99    Set top wv layer to ref profile (R. Saunders)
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
  ! Imported Paramters:
  jplev    ,&   ! No. of pressure levels
  jppf     ,&   ! Max no. profiles
  jpchpf ,&     ! Max no. of profs * chans used
  gravity  ,&   ! G (m/s^2)
  ! Imported Scalar Variables with intent (in):
  njplev   ,&   ! No. of pressure levels
  njpcofm  ,&   ! Mixed gas coeffs (max)
  njpcofw  ,&   ! Water vapour coeffs (max)
  njpcofo       ! Ozone coeffs (max)

  USE PRFCON , ONLY : &
  ! Imported Scalar Variables with intent (in):
  nlevw   ,&     ! Upper level for water vapour transmittance 
                 ! calculation (assumed transmittance=1. above this).
! Imported Array Variables with intent (in):
  xpres   ,&     ! Standard pressure levels for transmittance
                 ! (and, currently, radiative transfer)
                 ! calculation; from top down; in mb=hpa.
  xpres2  ,&     ! XPRES**2; in mb^2.
  dpres          ! Intervals between standard pressure levels in mb. 

  USE PRFREF , ONLY : &
  ! Imported Array Variables with intent (in):
  tref   ,&     ! Ref. temperature profile for humidity in K
  wref   ,&     ! Ref. specific humidity profile in kg/kg
  tozref ,&     ! Ref. temperature profile for ozone in K
  ozref         ! Reference ozone profile in ppmv

  IMPLICIT NONE

  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: knpf         ! number of profiles
  INTEGER(KIND=JPIM), INTENT(in) :: knchpf 
  ! Array  arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: kprof(knchpf)! Profile indices for each rad
  ! Forward model
  REAL(KIND=JPRB), INTENT(in) :: sqwvap_d(njplev,knpf)! SQRT of total column water
                                          !     vapour above each level
  REAL(KIND=JPRB), INTENT(in) :: sqozon_d(njplev,knpf)! SQRT of total column ozone 
                                          !     above each level
  REAL(KIND=JPRB), INTENT(in) :: sqq_d(njplev,knpf)  ! SQRT of secant
  REAL(KIND=JPRB), INTENT(in) :: sqqa_d(njplev,knpf) ! SQWVAP*PATH 
        !sqqa_d is not used but kept for similarity with other variables
  REAL(KIND=JPRB), INTENT(in) :: sqqo_d(njplev,knpf) ! SQOZON * SQRT of secant
  REAL(KIND=JPRB), INTENT(in) :: xxm_d(njplev,knpf,njpcofm) ! Func. of profile for MxG
  REAL(KIND=JPRB), INTENT(in) :: xxw_d(njplev,knpf,njpcofw) ! ..... for water vapour
  REAL(KIND=JPRB), INTENT(in) :: xxo_d(njplev,knpf,njpcofo) ! ..... for ozone 
  REAL(KIND=JPRB), INTENT(in) :: xxc_d(njplev,knpf,1)       ! ..... for cloud liquid water
  INTEGER(KIND=JPIM), INTENT(in) :: KSAT
        !xxc_d is not used but kept for similarity with other variables
  ! adjoint
  REAL(KIND=JPRB), INTENT(inout) :: xxm(njplev,knchpf,njpcofm) ! Func. of profile for MxG
  REAL(KIND=JPRB), INTENT(inout) :: xxw(njplev,knchpf,njpcofw) ! ...... for water vapour
  REAL(KIND=JPRB), INTENT(inout) :: xxo(njplev,knchpf,njpcofo) ! ...... for ozone 
  REAL(KIND=JPRB), INTENT(inout) :: xxc(njplev,knchpf,1)       ! ...... for cloud liquid water

  ! Array  arguments with intent(inout):
  ! adjoint
  REAL(KIND=JPRB), INTENT(inout) :: sqwvap(njplev,knpf)! SQRT of total column water
                                          !     vapour above each level
  REAL(KIND=JPRB), INTENT(inout) :: sqozon(njplev,knpf)! SQRT of total column ozone 
                                          !     above each level
  REAL(KIND=JPRB), INTENT(inout) :: sqq(njplev,knpf)   ! SQRT of secant
  REAL(KIND=JPRB), INTENT(inout) :: sqqa(njplev,knpf)  ! SQWVAP*PATH  (used for amsu)
  REAL(KIND=JPRB), INTENT(inout) :: sqqo(njplev,knpf)  ! SQOZON * SQRT of secant

 REAL(KIND=JPRB) :: xpath(jppf)  ! Secant of viewing path angle at surface
 REAL(KIND=JPRB) :: temp(jplev,jpchpf)  ! Temperature profile in K.
 REAL(KIND=JPRB) :: temp_d(jplev,jppf)  ! Temperature profile in K.
 REAL(KIND=JPRB) :: wmix(jplev,jpchpf)  ! Specific humidity profile in g/kg
 REAL(KIND=JPRB) :: wmix_d(jplev,jppf)  ! Specific humidity profile in g/kg
 REAL(KIND=JPRB) :: ozon(jplev,jpchpf)  ! Ozone profile in ppmv
 REAL(KIND=JPRB) :: ozon_d(jplev,jppf)  ! Ozone profile in ppmv
 REAL(KIND=JPRB) :: cldw(jplev,jpchpf)  ! Cloud liquid water in kg/kg

  ! Local scalars:
  INTEGER(KIND=JPIM) :: jk
  integer :: jpk
  INTEGER(KIND=JPIM) :: jl
  REAL(KIND=JPRB) :: DPPRT
  REAL(KIND=JPRB) :: DPPWP
  REAL(KIND=JPRB) :: DPPWR
  REAL(KIND=JPRB) :: DPPO
  REAL(KIND=JPRB) :: DPPOR
  REAL(KIND=JPRB) :: OU
  REAL(KIND=JPRB) :: OUR
  REAL(KIND=JPRB)    :: DPPRORT
  REAL(KIND=JPRB)    :: DPPWP_D (NJPLEV,KNPF)
  REAL(KIND=JPRB)    :: DPPWR_D (NJPLEV,KNPF)
  REAL(KIND=JPRB)    :: OU_D    (NJPLEV,KNPF)
  REAL(KIND=JPRB)    :: OUR_D   (NJPLEV,KNPF)
  REAL(KIND=JPRB)    :: DPPO_D  (NJPLEV,KNPF)
  REAL(KIND=JPRB)    :: DPPOR_D (NJPLEV,KNPF)

  ! Local arrays:
  REAL(KIND=JPRB) :: DELT   (NJPLEV,KNCHPF)
  REAL(KIND=JPRB) :: DELTO  (NJPLEV,KNCHPF)
  REAL(KIND=JPRB) :: RATW   (NJPLEV,KNCHPF)
  REAL(KIND=JPRB) :: RATO   (NJPLEV,KNCHPF)
  REAL(KIND=JPRB) :: RATT   (NJPLEV,KNCHPF)
  REAL(KIND=JPRB) :: RATTO  (NJPLEV,KNCHPF)
  REAL(KIND=JPRB) :: PWTR   (NJPLEV,KNCHPF)
  REAL(KIND=JPRB) :: PWWR   (NJPLEV,KNCHPF)
  REAL(KIND=JPRB) :: PUWOR  (NJPLEV,KNCHPF)
  REAL(KIND=JPRB) :: PWOR   (NJPLEV,KNCHPF)
  REAL(KIND=JPRB) :: PWORTR (NJPLEV,KNCHPF)
  REAL(KIND=JPRB) :: DPP    (NJPLEV)
  REAL(KIND=JPRB) :: SUM1   (KNCHPF)
  REAL(KIND=JPRB) :: SUM2   (KNCHPF)
  REAL(KIND=JPRB) :: SUM3   (KNCHPF)
  REAL(KIND=JPRB) :: SUM4   (KNCHPF)
  REAL(KIND=JPRB) :: SUM5   (KNCHPF)
  REAL(KIND=JPRB) :: SUM6   (KNCHPF)
  REAL(KIND=JPRB) :: SUM7   (KNCHPF)
  REAL(KIND=JPRB) :: SUM8   (KNCHPF)
  REAL(KIND=JPRB) :: SUM2_D (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: SUM3_D (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: SUM4_D (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: SUM5_D (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: SUM6_D (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: SUM7_D (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: DELT_D (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: RATO_D (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: DELTO_D(NJPLEV,KNPF)
  REAL(KIND=JPRB) :: zdc(njplev)

!- End of header ------------------------------------------------------

  ! -----------------------------------------------------------------
  !* 2.   Calculate variables for transmittance calculation.
  ! --------- --------- --- ------------- -----------
  ! for each profile

      SUM2_D(:,:)=0.
      SUM3_D(:,:)=0.
      SUM4_D(:,:)=0.
      SUM5_D(:,:)=0.
      SUM6_D(:,:)=0.
      SUM7_D(:,:)=0.

      SUM1(:)=0.
      SUM2(:)=0.
      SUM3(:)=0.
      SUM4(:)=0.
      SUM5(:)=0.
      SUM6(:)=0.
      SUM7(:)=0.
      SUM8(:)=0.

      PWWR(:,:)  =0.
      RATO(:,:)  =0.
      PWORTR(:,:)=0.
      PUWOR(:,:) =0.
      PWOR(:,:)  =0.
      DELTO(:,:) =0.
      RATW(:,:)  =0.
      DELT(:,:)  =0.
      PWTR(:,:)  =0.
      RATT(:,:)  =0.
      DPPRORT    =0.
      DPPOR      =0.
      DPPO       =0.
      OUR        =0.
      OU         =0.
      DPPWR      =0.
      DPPWP      =0.
      DPPRT      =0.
      RATTO(:,:) =0.

  DO JL=1,JPLEV
    IF(JL == 1 )THEN
      DPP(JL)=(XPRES(1)-0.004985)*0.004985
    ELSE IF(JL == 2)THEN
      DPP(JL)=(XPRES(1)-0.004985)*XPRES(1)
    ELSE
      DPP(JL)=(XPRES(JL-1)-XPRES(JL-2))*XPRES(JL-1)
    END IF
  ENDDO

  DO JL=1,JPLEV
        DO JK=1,KNPF
          IF(JL == 1)THEN

            DPPWP_D(JL,JK)=(DPP(JL)*WMIX_D(JL,JK))
            DPPWR_D(JL,JK)=(DPP(JL)*WREF(JL,KSAT))
            SUM2_D(JL,JK)=DPPWP_D(JL,JK)
            SUM3_D(JL,JK)=DPPWR_D(JL,JK)

            DPPO_D(JL,JK)=DPP(JL)*OZON_D(JL,JK)
            DPPOR_D(JL,JK)=DPP(JL)*OZREF(JL,KSAT)
            OU_D(JL,JK)=OZON_D(JL,JK)
            OUR_D(JL,JK)=OZREF(JL,KSAT)
            SUM4_D(JL,JK)=OU_D(JL,JK)
            SUM5_D(JL,JK)=OUR_D(JL,JK)
            SUM6_D(JL,JK)=DPPO_D(JL,JK)
            SUM7_D(JL,JK)=DPPOR_D(JL,JK)

            DELT_D(JL,JK) =TEMP_D(JL,JK)-TREF  (JL,KSAT)
            RATO_D (JL,JK) = OZON_D(JL,JK)/OZREF(JL,KSAT)
            DELTO_D(JL,JK) = TEMP_D(JL,JK)-TOZREF(JL,KSAT)

          ELSE IF(JL > 1)THEN

            DPPWP_D(JL,JK)=DPP(JL)*0.5*(WMIX_D(JL,JK)+WMIX_D(JL-1,JK))
            DPPWR_D(JL,JK)=DPP(JL)*0.5*(WREF(JL,KSAT)+WREF(JL-1,KSAT))
            SUM2_D(JL,JK)=SUM2_D(JL-1,JK)+DPPWP_D(JL,JK)
            SUM3_D(JL,JK)=SUM3_D(JL-1,JK)+DPPWR_D(JL,JK)

            DPPO_D(JL,JK)=DPP(JL)*0.5*(OZON_D(JL,JK)+OZON_D(JL-1,JK))
            DPPOR_D(JL,JK)=DPP(JL)*0.5*(OZREF(JL,KSAT)+OZREF(JL-1,KSAT))
            OU_D(JL,JK)=0.5*(OZON_D(JL,JK)+OZON_D(JL-1,JK))
            OUR_D(JL,JK)=0.5*(OZREF(JL,KSAT)+OZREF(JL-1,KSAT))
            SUM4_D(JL,JK)=SUM4_D(JL-1,JK)+OU_D(JL,JK)
            SUM5_D(JL,JK)=SUM5_D(JL-1,JK)+OUR_D(JL,JK)
            SUM6_D(JL,JK)=SUM6_D(JL-1,JK)+DPPO_D(JL,JK)
            SUM7_D(JL,JK)=SUM7_D(JL-1,JK)+DPPOR_D(JL,JK)

            DELT_D(JL,JK) =0.5*(TEMP_D(JL,JK)+TEMP_D(JL-1,JK)-TREF(JL,KSAT)-TREF  (JL-1,KSAT))
            RATO_D(JL,JK) =(OZON_D(JL,JK)+OZON_D(JL-1,JK))/(OZREF(JL,KSAT) +OZREF(JL-1,KSAT))
            DELTO_D(JL,JK)=0.5*(TEMP_D(JL,JK)+TEMP_D(JL-1,JK)-TOZREF(JL,KSAT)-TOZREF(JL-1,KSAT))
          END IF
        ENDDO
      ENDDO

  ! 
  do jl  =  jplev, 1, -1
     zdc(jl) = 0.1820*100.0*dpres(jl)/(4.3429*gravity)
     do jk  =  1, knchpf
       JPK=KPROF(JK)

        ! Cloud liquid water transmittance            
        if (jl > 1) then
           cldw(jl-1,jk) = cldw(jl-1,jk) + 0.5*zdc(jl)*xxc(jl,jk,1)*xpath(jpk)
        endif
        cldw(jl,jk) = cldw(jl,jk) + 0.5*zdc(jl)*xxc(jl,jk,1)*xpath(jpk)

        ! Variables for ozone transmittance
        PWOR(JL,JK)=PWOR(JL,JK)+2*XPATH(JPK)*XXO_D(JL,JPK,10)*XXO(JL,JK,11)
        PWOR(JL,JK)=PWOR(JL,JK)+XPATH(JPK)*XXO(JL,JK,10)
        RATO(JL,JK)=RATO(JL,JK)+XPATH(JPK)*SQRT(XXO_D(JL,JPK,10))*XXO(JL,Jk,9)
        PWOR(JL,JK)=PWOR(JL,JK)+0.5*XPATH(JPK)*XXO_D(JL,JPK,1)*XXO(JL,Jk,9)/SQRT(XXO_D(JL,JPK,10))
        RATO(JL,JK)=RATO(JL,JK)+XPATH(JPK)*XXO_D(JL,JPK,8)*XXO(JL,JK,8)/XXO_D(JL,JPK,1)
        PWOR(JL,JK)=PWOR(JL,JK)+XPATH(JPK)*XXO_D(JL,JPK,8)*XXO(JL,JK,8)/XXO_D(JL,JPK,10)
        PUWOR(JL,JK)=PUWOR(JL,JK)-XPATH(JPK)*XXO_D(JL,JPK,8)**2*XXO(JL,JK,8)/(XXO_D(JL,JPK,1)*XXO_D(JL,JPK,10))
        RATO(JL,JK)=RATO(JL,JK)+1.5*XPATH(JPK)*XXO_D(JL,JPK,2)*XXO(JL,JK,7)/XXO_D(JL,JPK,10)
        PWOR(JL,JK)=PWOR(JL,JK)-XPATH(JPK)*XXO_D(JL,JPK,2)**3*XXO(JL,JK,7)/XXO_D(JL,JPK,10)**2
        PWOR(JL,JK)=PWOR(JL,JK)+XXO_D(JL,JPK,1)**2*XXO(JL,JK,6)/XPATH(JPK)
        RATO(JL,JK)=RATO(JL,JK)+2*XXO_D(JL,JPK,1)*XXO_D(JL,JPK,10)*XXO(JL,JK,6)/XPATH(JPK)
        DELTO(JL,JK)=DELTO(JL,JK)+XXO_D(JL,JPK,2)*XXO(JL,JK,5)
        RATO(JL,JK)=RATO(JL,JK)+0.5*XPATH(JPK)*XXO_D(JL,JPK,3)*XXO(JL,JK,5)/(XXO_D(JL,JPK,2)**3)
        RATO(JL,JK)=RATO(JL,JK)+2*XPATH(JPK)*XXO_D(JL,JPK,1)*XXO(JL,JK,4)
        RATO(JL,JK)=RATO(JL,JK)+XPATH(JPK)*XXO_D(JL,JPK,3)*XXO(JL,JK,3)/XXO_D(JL,JPK,1)
        DELTO(JL,JK)=DELTO(JL,JK)+XXO_D(JL,JPK,1)*XXO(JL,JK,3)
        RATO(JL,JK)=RATO(JL,JK)+0.5*XPATH(JPK)*XXO(JL,JK,2)/XXO_D(JL,JPK,2)
        RATO(JL,JK)=RATO(JL,JK)+XPATH(JPK)*XXO(JL,JK,1)
        !
        ! Variables for water vapour transmittance
        RATW(JL,JK)=RATW(JL,JK)+2*XPATH(JPK)*XXW_D(JL,JPK,15)*XXW(JL,JK,15)/XXW_D(JL,JPK,1)
        RATT(JL,JK)=RATT(JL,JK)-4*XPATH(JPK)*XXW_D(JL,JPK,15)*XXW(JL,JK,15)*XXW_D(JL,JPK,14)/XXW_D(JL,JPK,1)**2
        RATW(JL,JK)=RATW(JL,JK)+2*XPATH(JPK)*XXW_D(JL,JPK,14)*XXW(JL,JK,14)/XXW_D(JL,JPK,1)
        RATT(JL,JK)=RATT(JL,JK)-XPATH(JPK)*XXW_D(JL,JPK,14)**2*XXW(JL,JK,14)/XXW_D(JL,JPK,1)**2
        PWWR(JL,JK)=PWWR(JL,JK)+2*XPATH(JPK)*SQRT(XXW_D(JL,JPK,13))*XXW(JL,JK,13)
        PWWR(JL,JK)=PWWR(JL,JK)+4*XPATH(JPK)*XXW_D(JL,JPK,12)*XXW(JL,JK,12)/SQRT(XXW_D(JL,JPK,13))
        IF ( DELT_D(JL,JPK) >= 0. ) THEN
          RATW(JL,JK)=RATW(JL,JK)+XPATH(JPK)*XXW(JL,JK,11)*DELT_D(JL,JPK)*DELT_D(JL,JPK)
          DELT(JL,JK)=DELT(JL,JK)+XXW_D(JL,JPK,1)*2*DELT_D(JL,JPK)*XXW(JL,JK,11)
        ELSE IF ( DELT_D(JL,JPK) < 0. ) THEN
          RATW(JL,JK)=RATW(JL,JK)+XPATH(JPK)*XXW(JL,JK,11)*DELT_D(JL,JPK)*ABS(DELT_D(JL,JPK))
          DELT(JL,JK)=DELT(JL,JK)+XXW_D(JL,JPK,1)*XXW(JL,JK,11)*ABS(DELT_D(JL,JPK))
          DELT(JL,JK)=DELT(JL,JK)-XXW_D(JL,JPK,1)*XXW(JL,JK,11)*DELT_D(JL,JPK)
        ENDIF
        RATW(JL,JK)=RATW(JL,JK)+4*XPATH(JPK)*XXW_D(JL,JPK,9)*XXW(JL,JK,10)
        RATW(JL,JK)=RATW(JL,JK)+3*XXW_D(JL,JPK,1)**2*XPATH(JPK)*XXW(JL,JK,9)
        RATW(JL,JK)=RATW(JL,JK)+1.5*XPATH(JPK)*XXW_D(JL,JPK,8)*XXW(JL,JK,8)/XXW_D(JL,JPK,1)
        PWWR(JL,JK)=PWWR(JL,JK)-XPATH(JPK)*XXW_D(JL,JPK,8)*XXW(JL,JK,8)/SQRT(XXW_D(JL,JPK,13))
        RATW(JL,JK)=RATW(JL,JK)+XPATH(JPK)*XXW(JL,JK,7)*0.25/XXW_D(JL,JPK,7)**3
        DELT(JL,JK)=DELT(JL,JK)+XXW_D(JL,JPK,2)*XXW(JL,JK,6)
        RATW(JL,JK)=RATW(JL,JK)+0.5*XPATH(JPK)*XXW_D(JL,JPK,6)*XXW(JL,JK,6)/XXW_D(JL,JPK,1)
        RATW(JL,JK)=RATW(JL,JK)+2*XPATH(JPK)*XXW_D(JL,JPK,1)*XXW(JL,JK,5)
        DELT(JL,JK)=DELT(JL,JK)+XXW_D(JL,JPK,1)*XXW(JL,JK,4)
        RATW(JL,JK)=RATW(JL,JK)+XPATH(JPK)*XXW_D(JL,JPK,4)*XXW(JL,JK,4)/XXW_D(JL,JPK,1)
        RATW(JL,JK)=RATW(JL,JK)+2*XPATH(JPK)*XXW_D(JL,JPK,3)*XXW(JL,JK,3)/XXW_D(JL,JPK,1)
        PWWR(JL,JK)=PWWR(JL,JK)-XPATH(JPK)*XXW_D(JL,JPK,3)**2*XXW(JL,JK,3)/XXW_D(JL,JPK,1)**2
        RATW(JL,JK)=RATW(JL,JK)+0.5*XPATH(JPK)*XXW(JL,JK,2)/XXW_D(JL,JPK,2)
        RATW(JL,JK)=RATW(JL,JK)+XPATH(JPK)*XXW(JL,JK,1)

        !
        ! Variables for mixed gas transmittances
        
        IF (JL == 1 ) THEN
            XXM(JL,JK,10) = 0.
          ELSE
            PWTR(JL,JK)=PWTR(JL,JK)+XPATH(JPK)**2*0.25*XXM(JL,JK,10)/(XXM_D(JL,JPK,10))**3
        ENDIF
        XXM(JL,JK,9)=0.
        PWTR(JL,JK)=PWTR(JL,JK)+XPATH(JPK)*XXM(JL,JK,8)/XXM_D(JL,JPK,5)
        RATT(JL,JK)=RATT(JL,JK)-XXM_D(JL,JPK,7)*XXM(JL,JK,8)/XXM_D(JL,JPK,5)**2
        PWTR(JL,JK)=PWTR(JL,JK)+XPATH(JPK)*XXM(JL,JK,7)
        RATT(JL,JK)=RATT(JL,JK)+ 2*XXM(JL,JK,6)*XXM_D(JL,JPK,5)
        RATT(JL,JK)=RATT(JL,JK)+XXM(JL,JK,5)
        RATT(JL,JK)=RATT(JL,JK)+2*XXM(JL,JK,4)*XXM_D(JL,JPK,3)
        RATT(JL,JK)=RATT(JL,JK)+XPATH(JPK)*XXM(JL,JK,3)
        XXM(JL,JK,2)=0.
        XXM(JL,JK,1)=0.

        IF(JL ==1 )THEN

!---------Set up profile variables for ozone----------------------------

          SUM8(JK)=SUM8(JK)+PWORTR(JL,JK)
          PWORTR(JL,JK)=0.

          DPPRORT=DPPRORT+SUM8(JK)

          SUM6(JK)=SUM6(JK)+PWOR(JL,JK)/SUM7_D(JL,JPK)
          SUM7(JK)=SUM7(JK)-SUM6_D(JL,JPK)*PWOR(JL,JK)/SUM7_D(JL,JPK)**2
          PWOR(JL,JK)=0

          DPPOR=DPPOR+SUM7(JK)
          DPPO=DPPO+SUM6(JK)

          SUM4(JK)=SUM4(JK)+PUWOR(JL,JK)/SUM5_D(JL,JPK)
          SUM5(JK)=SUM5(JK)-SUM4_D(JL,JPK)*PUWOR(JL,JK)/SUM5_D(JL,JPK)**2
          PUWOR(JL,JK)=0.

          OUR=OUR+SUM5(JK)
          OU=OU+SUM4(JK)

          DPPRORT=0.
          OUR=0.


          OZON(JL,JK)=OZON(JL,JK)+OU
          OU=0.
          DPPOR=0.
          OZON(JL,JK)=OZON(JL,JK)+DPP(JL)*DPPO
          DPPO=0.


          TEMP(JL,JK)=TEMP(JL,JK)+RATTO(JL,JK)/TOZREF(JL,KSAT)
          RATTO(JL,JK)=0.


          TEMP(JL,JK)=TEMP(JL,JK)+DELTO(JL,JK)
          DELTO(JL,JK)=0.

          OZON(JL,JK)=OZON(JL,JK)+RATO(JL,JK)/OZREF(JL,KSAT)
          RATO(JL,JK)=0.

!---------Set up profile variables for water vapour-------------------


          SUM2(JK)=SUM2(JK)+PWWR(JL,JK)/SUM3_D(JL,JPK)
          SUM3(JK)=SUM3(JK)-SUM2_D(JL,JPK)*PWWR(JL,JK)/SUM3_D(JL,JPK)**2
          PWWR(JL,JK)=0.

          DPPWR=DPPWR+SUM3(JK)

          DPPWP=DPPWP+SUM2(JK)

          DPPWR=0.

          WMIX(JL,JK)=WMIX(JL,JK)+DPP(JL)*DPPWP
          DPPWP=0.


          TEMP(JL,JK)=TEMP(JL,JK)+DELT(JL,JK)
          DELT(JL,JK)=0.

          WMIX(JL,JK)=WMIX(JL,JK)+RATW(JL,JK)/WREF(JL,KSAT)
          RATW(JL,JK)=0.

!---------Set up profile variables for mixed gases--------------------

          SUM1(JK)=SUM1(JK)+PWTR(JL,JK)
          PWTR(JL,JK)=0.

          DPPRT=DPPRT+SUM1(JK)
          DPPRT=0.

          TEMP(JL,JK)=TEMP(JL,JK)+RATT(JL,JK)/TREF(JL,KSAT)
          RATT(JL,JK)=0.

        ELSE IF(JL > 1)THEN

!---------Set up profile variables for ozone--------------------------



          SUM8(JK)=SUM8(JK)+PWORTR(JL,JK)
          PWORTR(JL,JK)=0.

          DPPRORT=DPPRORT+SUM8(JK)

          SUM6(JK)=SUM6(JK)+PWOR(JL,JK)/SUM7_D(JL,JPK)
          SUM7(JK)=SUM7(JK)+SUM6_D(JL,JPK)*PWOR(JL,JK)/SUM7_D(JL,JPK)**2
          PWOR(JL,JK)=0.

          DPPOR=DPPOR+SUM7(JK)

          DPPO=DPPO+SUM6(JK)

          SUM4(JK)=SUM4(JK)+PUWOR(JL,JK)/SUM5_D(JL,JPK)
          SUM5(JK)=SUM5(JK)+SUM4_D(JL,JPK)*PUWOR(JL,JK)/SUM5_D(JL,JPK)**2
          PUWOR(JL,JK)=0.

          OUR=OUR+SUM5(JK)

          OU=OU+SUM4(JK)

          DELTO(JL-1,JK)=DELTO(JL-1,JK)+DPP(JL)*DPPRORT*RATO_D(JL-1,JPK)
          RATO(JL-1,JK)=RATO(JL-1,JK)+DPP(JL)*DELTO_D(JL-1,JPK)*DPPRORT
          DPPRORT=0.
          OUR=0.

          OZON(JL,JK)=OZON(JL,JK)+0.5*OU
          OZON(JL-1,JK)=OZON(JL-1,JK)+0.5*OU
          OU=0.

          DPPOR=0.

          OZON(JL,JK)=OZON(JL,JK)+DPP(JL)*0.5*DPPO
          OZON(JL-1,JK)=OZON(JL-1,JK)+DPP(JL)*0.5*DPPO
          DPPO=0

          TEMP(JL,JK)=TEMP(JL,JK)+RATTO(JL,JK)/(TOZREF(JL,KSAT)+TOZREF(JL-1,KSAT))

          TEMP(JL-1,JK)=TEMP(JL-1,JK)+RATTO(JL,JK)/(TOZREF(JL,KSAT)+TOZREF(JL-1,KSAT))

          RATTO(JL,JK)=0.


          TEMP(JL,JK)=TEMP(JL,JK)+0.5*DELTO(JL,JK)
          TEMP(JL-1,JK)=TEMP(JL-1,JK)+0.5*DELTO(JL,JK)
          DELTO(JL,JK)=0.
          OZON(JL,JK)=OZON(JL,JK)+RATO(JL,JK)/(OZREF(JL,KSAT)+OZREF(JL-1,KSAT))
          OZON(JL-1,JK)=OZON(JL-1,JK)+RATO(JL,JK)/(OZREF(JL,KSAT)+OZREF(JL-1,KSAT))
          RATO(JL,JK)=0




!-----------SET UP PROFILE VARIABLES FOR WATER VAPOUR-------------------


            SUM2(JK)=SUM2(JK)+PWWR(JL,JK)/SUM3_D(JL,JPK)
            SUM3(JK)=SUM3(JK)-SUM2_D(JL,JPK)*PWWR(JL,JK)/SUM3_D(JL,JPK)**2
            PWWR(JL,JK)=0.

            DPPWR=DPPWR+SUM3(JK)

            DPPWP=DPPWP+SUM2(JK)

            DPPWR=0.


            WMIX(JL,JK)=WMIX(JL,JK)+DPP(JL)*0.5*DPPWP
            WMIX(JL-1,JK)=WMIX(JL-1,JK)+DPP(JL)*0.5*DPPWP
            DPPWP=0.

            TEMP(JL,JK)=TEMP(JL,JK)+0.5*DELT(JL,JK)
            TEMP(JL-1,JK)=TEMP(JL-1,JK)+0.5*DELT(JL,JK)
            DELT(JL,JK)=0.

            WMIX(JL,JK)=WMIX(JL,JK)+RATW(JL,JK)/(WREF(JL,KSAT)+WREF(JL-1,KSAT))
            WMIX(JL-1,JK)=WMIX(JL-1,JK)+RATW(JL,JK)/(WREF(JL,KSAT)+WREF(JL-1,KSAT))
            RATW(JL,JK)=0.

!-----------SET UP PROFILE VARIABLES FOR MIXED GASES--------------------

            SUM1(JK)=SUM1(JK)+PWTR(JL,JK)
            PWTR(JL,JK)=0.

            DPPRT=DPPRT+SUM1(JK)

            RATT(JL-1,JK)=RATT(JL-1,JK)+DPP(JL)*DPPRT
            DPPRT=0

            TEMP(JL,JK)=TEMP(JL,JK)+RATT(JL,JK)/(TREF(JL,KSAT)+TREF(JL-1,KSAT))
            TEMP(JL-1,JK)=TEMP(JL-1,JK)+RATT(JL,JK)/(TREF(JL,KSAT)+TREF(JL-1,KSAT))

            RATT(JL,JK)=0.


          ENDIF

        !---------
    enddo
  end do
  !
  ! -----------------------------------------------------------------
  !* 1.   INTERPOLATE PROFILE TO TRANSMITTANCE P-LEVELS.
  ! ----------- ------- -- ------------- --------
  ! NOT REQUIRED YET.  INPUT, TRANS AND RT P-LEVELS ALL SAME
  !
  ! -----------------------------------------------------------------
  RETURN
END SUBROUTINE PRFTAUK
