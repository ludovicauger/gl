SUBROUTINE OBSOP_COMPOSITION(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
  & YDGP5,LDSCREEN,LDFINAL,YDSET,PHOFX,YDGP_TL,YDGP_AD)

! Observation operator for composition

! MODIFICATIONS
! -------------

! A. Geer      23 July 2015  FIRST VERSION: code moved out of old "hop"
! O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! C. Payan     12 Nov 2015 : add call to TL/AD
! A. Geer      29 Dec 2015   Final removal of GEMSPROF and transition to PPNEW

! -------------------------------------------------------------------------

<<<<<<< HEAD
USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE YOMOBS   , ONLY : L_AOD_DUALCV_OP, L_ACOS_CO2
USE YOMANCS  , ONLY : RMDI
USE VARNO_MODULE  , ONLY : NVNUMAX
USE VARNO_MODULE, ONLY : VARNO
USE YOMCOCTP , ONLY : NISAC, NSTRESAT
USE YOEAERLID, ONLY : YREAERLID
USE YOMLUN   , ONLY : NULERR   , NULOUT
USE YOMSATS  , ONLY : SATGRP_TABLE, NSENSOR_MOPITT, MSENSOR_GOSAT, MSENSOR_OCO2
USE ENKF_MIX , ONLY : LENKF   ! AJGDB OOPS incompatible 
USE INTDYN_MOD,ONLY : YYTXYB  ! AJGDB OOPS incompatible
USE PARCMA   , ONLY : JPMX_AK
USE ODB_INTERFACE, ONLY: AVIEW
USE YOMCT0   , ONLY : LECMWF
USE OBSOP_SETS, ONLY: TYPE_SET_INFO
=======
USE PARKIND1      , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK       , ONLY : LHOOK, DR_HOOK
USE GOM_PLUS      , ONLY : TYPE_GOM_PLUS, IH
USE YOMOBS        , ONLY : L_AOD_DUALCV_OP, L_ACOS_CO2
USE YOMANCS       , ONLY : RMDI
USE VARNO_MODULE  , ONLY : NVNUMAX, VARNO
USE YOMCOCTP      , ONLY : NISAC, NSTRESAT
USE YOEAERLID     , ONLY : YREAERLID
USE YOMLUN        , ONLY : NULERR   , NULOUT
USE YOMSATS       , ONLY : SATGRP_TABLE, NSENSOR_MOPITT, MSENSOR_GOSAT, MSENSOR_OCO2
USE ENKF_MIX      , ONLY : LENKF   ! AJGDB OOPS incompatible 
USE PARCMA        , ONLY : JPMX_AK
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE YOMCT0        , ONLY : LECMWF
USE OBSOP_SETS    , ONLY : TYPE_SET_INFO
USE YOEPHLI       , ONLY : YREPHLI
>>>>>>> mf-CY46T1_bf.02

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT) :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP5     ! Model variables at observation locations
LOGICAL,             INTENT(IN) :: LDSCREEN  ! Indicates that one-off screening and other preparations should be done
LOGICAL,             INTENT(IN) :: LDFINAL   ! Final trajectory (not OOPS compliant)
TYPE(TYPE_SET_INFO) ,INTENT(IN) :: YDSET
REAL(KIND=JPRB),  INTENT(INOUT) :: PHOFX(YDGP5%NDLEN,YDSET%MXBDY)
TYPE(TYPE_GOM_PLUS), INTENT(IN),    OPTIONAL :: YDGP_TL ! Perturb of model variables at obs. locations - TL
TYPE(TYPE_GOM_PLUS), INTENT(INOUT), OPTIONAL :: YDGP_AD ! Perturb of model variables at obs. locations - AD

INTEGER(KIND=JPIM) :: IVNM, ISATID, ISENSOR, IGRIBC

INTEGER(KIND=JPIM) :: IVNMRQ(YDGP5%NDLEN,YDSET%MXBDY), IPNLV(YDGP5%NDLEN,YDSET%MXBDY)
INTEGER(KIND=JPIM) :: ICOUNT(YDGP5%NDLEN), IMXCOUNT

INTEGER(KIND=JPIM) :: JOBS,JBODY,IBODY,JVNM,JNLV,IBDY
!   ZVERTP  : Vertical position of obs datum (Pressure/Height/Channel)
!   ZVERTP_L: Vertical position of obs datum (Lower level)
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,YDSET%MXBDY) :: ZVERTP,ZVERTP_L
REAL(KIND=JPRB), ALLOCATABLE :: ZTAUC(:,:)
!BEN Extra variables for aerosol lidar backscattering
!   ZLIDPRES : Pressure levels for lidar backscattering calculations
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,YDSET%MXBDY) :: ZLIDPRES
! BEN - Extra variables for total cloud cover computation (for VARBC AOD)
REAL(KIND=JPRB), ALLOCATABLE :: ZPRESLID(:,:)
INTEGER(KIND=JPIM)              :: IMXCNTLID
REAL(KIND=JPRB), ALLOCATABLE :: ZCO2LID5(:,:), ZNO2LID5(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCO2LID(:,:), ZNO2LID(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGAUX(:,:,:), ZGAUX5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLISIS(:,:,:), ZLISIT(:,:,:)
INTEGER(KIND=JPIM) :: IDFS
REAL(KIND=JPRB), ALLOCATABLE :: ZTQOPP5(:,:,:), ZTQOPP(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZAERLID5(:,:,:), ZAERLID(:,:,:)
LOGICAL :: LLIDSAT
LOGICAL :: LL_LAYER, LL_AK, LL_GOSAT, LL_OCO2, LL_MOPITT, LL_ISAC, LLREO3_AK, LLREO3

INTEGER(KIND=JPIM), PARAMETER :: IDF=2
REAL(KIND=JPRB),    PARAMETER :: ZLAYL(IDF)=(/-1.0_JPRB,1.0_JPRB/)

!   Sensor for reo3 data
INTEGER(KIND=JPIM), ALLOCATABLE :: IO3SENSOR(:)

!   Solar elevation for ozone data
REAL(KIND=JPRB) :: ZSOLEL(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZSOL_ELEVATION

!   ZPRES_AK : Pressure levels for averaging kernel calculations
!   ZWEIGHT_AK: Weights for averaging kernel calculations
!   ZPRIOR_AK: Prior profile for averaging kernel calculations
!   ZPRIOR_TC: Prior total column for averaging kernel calculations
REAL(KIND=JPRB), ALLOCATABLE :: ZPRES_AK(:,:,:),ZWEIGHT_AK(:,:,:),ZPRIOR_AK(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPRIOR_TC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZDIF_SP(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: INAK(:,:)

!   IAK    : number of elements for averaging kernel calculations
INTEGER(KIND=JPIM), ALLOCATABLE :: IAK(:,:)

!   ZPAK    : List of pressures for averaging kernel calculations
!   ZWAK    : List of weights for averaging kernel calculations
!   ZAPAK   : List of prior values for averaging kernel calculations
!   ZAPTC   : List of total column prior values for averaging kernel calculations
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP(:,:,:),ZVPOBS(:,:),ZVPOBS_L(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPAK(:,:,:),ZWAK(:,:,:),ZAPAK(:,:,:), ZAPTC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCH4COR(:,:)

LOGICAL :: LLTL, LLAD, LLDIRECT
LOGICAL :: LLPHYLIN 

! Indices of first element of ODB array columns
INTEGER(KIND=JPIM) :: IDX_PAK_1
INTEGER(KIND=JPIM) :: IDX_WAK_1
INTEGER(KIND=JPIM) :: IDX_APAK_1

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "obsop_varno_subset.intfb.h"
#include "abor1.intfb.h"
#include "fcobs.func.h"
#include "aer_lidsimop.intfb.h"
#include "aer_lidsimtl.intfb.h"
#include "aer_lidsimad.intfb.h"
#include "acos_ak_op.intfb.h"
#include "acos_ak_tl.intfb.h"
#include "acos_ak_ad.intfb.h"
#include "aod_op.intfb.h"
#include "aod_tl.intfb.h"
#include "aod_ad.intfb.h"
#include "aod_dualcv_op.intfb.h"
#include "aod_dualcv_tl.intfb.h"
#include "aod_dualcv_ad.intfb.h"
#include "cod_op.intfb.h"
#include "cod_optl.intfb.h"
#include "cod_opad.intfb.h"
#include "rao_op.intfb.h"
#include "rao_tl.intfb.h"
#include "rao_ad.intfb.h"
#include "mopitt_ak_op.intfb.h"
#include "mopitt_ak_tl.intfb.h"
#include "mopitt_ak_ad.intfb.h"
#include "mopitt_profile_ak_op.intfb.h"
#include "mopitt_profile_ak_tl.intfb.h"
#include "mopitt_profile_ak_ad.intfb.h"
#include "ch4_tcmr.intfb.h"
#include "ch4_tcmr_tl.intfb.h"
#include "ch4_tcmr_ad.intfb.h"
#include "co2_tcmr.intfb.h"
#include "co2_tcmr_tl.intfb.h"
#include "co2_tcmr_ad.intfb.h"
#include "isac_grg.intfb.h"
#include "isac_grgtl.intfb.h"
#include "isac_grgad.intfb.h"
#include "ghg_ak_op.intfb.h"
#include "ghg_ak_tl.intfb.h"
#include "ghg_ak_ad.intfb.h"
#include "grg_ak_op.intfb.h"
#include "grg_ak_tl.intfb.h"
#include "grg_ak_ad.intfb.h"
#include "ppnew.intfb.h"
#include "reo3bcor.intfb.h"
#include "ch4bcor.intfb.h"

IF (LHOOK) CALL DR_HOOK('OBSOP_COMPOSITION',0,ZHOOK_HANDLE)

LLPHYLIN = YREPHLI%LPHYLIN

LLTL=PRESENT(YDGP_TL)
LLAD=PRESENT(YDGP_AD)
LLDIRECT=.NOT.(LLTL.OR.LLAD)

LLREO3    = YDSET%CODETYPE_SAT == NSTRESAT
LL_ISAC   = YDSET%OBSTYPE == NISAC 
LL_AK     = .FALSE.
LL_GOSAT  = .FALSE.
LL_OCO2   = .FALSE.
LL_MOPITT = .FALSE.

! One-off preparations
IF(LDSCREEN) THEN

  ! Thicknesses 
  IF(LECMWF .AND. LLREO3) THEN

    NEW_BODY_LOOP: DO IBODY=1,ROBODY%REPORT_END_ROW(YDGP5%NDLEN)
      JOBS = ROBODY%REPORT_NUMBER(IBODY)
      JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)

      IVNM=ROBODY%BODY%VARNO(IBODY)

      IF(ROBODY%BODY%OBSVALUE(IBODY) /= RMDI) THEN
        ! Missing observed value - do nothing
        IF(IVNM == VARNO%CHEM1 .OR. IVNM == VARNO%CHEM2 .OR.&
         & IVNM == VARNO%CHEM3 .OR. IVNM == VARNO%CHEM4 .OR.&
         & IVNM == VARNO%CHEM5 ) THEN

          ! Replace lower pressure of retrieved ozone layers
          ! by surface pressure if below surface. This is
          ! because the lowest retrieved layer (or total ozone)
          ! most of the time has a dummy lower pressure of 1013 hPa.
          ROBODY%BODY%VERTCO_REFERENCE_2(IBODY) = &
            & MIN(ROBODY%BODY%VERTCO_REFERENCE_2(IBODY),YDGP5%PRESH(JOBS,YDGP5%NFLEVG,IH))

        ENDIF
      ENDIF
    ENDDO NEW_BODY_LOOP

  ENDIF

  IF(LLREO3) THEN
    ISATID=SATGRP_TABLE(YDSET%GROUP)%BUFRID
    ISENSOR=SATGRP_TABLE(YDSET%GROUP)%SENSOR
    OBS_LOOP_O3: DO JOBS= 1, YDGP5%NDLEN
      ZSOL_ELEVATION  = SATHDR%RESAT%SOLAR_ELEVATION(JOBS)
      CALL REO3BCOR(ROBODY,&
                  & JOBS,ISATID,ISENSOR,ZSOL_ELEVATION)
    ENDDO OBS_LOOP_O3
  ENDIF

  ! Bias correction for SCIAMACHY CH4
  IF(LLREO3) THEN
    ISATID=SATGRP_TABLE(YDSET%GROUP)%BUFRID
    ISENSOR=SATGRP_TABLE(YDSET%GROUP)%SENSOR
    OBS_LOOP_CH4: DO JOBS= 1, YDGP5%NDLEN
      ZSOL_ELEVATION  = SATHDR%RESAT%SOLAR_ELEVATION(JOBS)
      CALL CH4BCOR (ROBODY,&
                  & JOBS,ISATID,ISENSOR,ZSOL_ELEVATION)
    ENDDO OBS_LOOP_CH4
  ENDIF

ENDIF

! Find the varnos & levels
IVNMRQ=0
ZVERTP=RMDI
ZVERTP_L=RMDI
DO JBODY=1,ROBODY%MAX_DATUM_PER_REPORT
  DO JOBS = 1,YDGP5%NDLEN
    IF(JBODY > ROBODY%REPORT_END_ROW(JOBS)+1-ROBODY%REPORT_START_ROW(JOBS)) CYCLE 
    IBODY = ROBODY%REPORT_START_ROW(JOBS)+(JBODY-1)

    IVNMRQ(JOBS,JBODY)  = ROBODY%BODY%VARNO(IBODY) 
    ZVERTP(JOBS,JBODY)  = ROBODY%BODY%VERTCO_REFERENCE_1(IBODY)
    ZVERTP_L(JOBS,JBODY)= ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)

    ! Do not consider obs with bad or mising pressures
    IF( ZVERTP(JOBS,JBODY) == RMDI .OR. ZVERTP(JOBS,JBODY) <= 0) IVNMRQ(JOBS,JBODY) = 0
    IF( (ZVERTP_L(JOBS,JBODY) == RMDI .OR. ZVERTP_L(JOBS,JBODY) <= 0) .AND. LL_ISAC .AND.&
      & ANY(IVNMRQ(JOBS,JBODY)==(/VARNO%CHEM1,VARNO%CHEM2,VARNO%CHEM3,VARNO%CHEM4,&
        & VARNO%CHEM5,VARNO%GHG1,VARNO%GHG2/) )) IVNMRQ(JOBS,JBODY) = 0

  ENDDO 
ENDDO 

! Preparations for LLREO3 obs
IF (LLREO3) THEN

  ALLOCATE(IO3SENSOR(YDGP5%NDLEN))
  DO JOBS = 1,YDGP5%NDLEN
    IO3SENSOR(JOBS)= ROBHDR%HDR%SENSOR(JOBS)

    ! only MOPITT data should be in this set sorted by ecset.F90
    IF (.NOT.LL_MOPITT .AND. (IO3SENSOR(JOBS)==NSENSOR_MOPITT)) LL_MOPITT=.TRUE.
    ! only ACOS GOSAT data should be in this set sorted by ecset.F90
    IF (.NOT.LL_OCO2 .AND. (IO3SENSOR(JOBS)==MSENSOR_OCO2)) LL_OCO2=.TRUE.
    IF (.NOT.LL_GOSAT .AND. (IO3SENSOR(JOBS)==MSENSOR_GOSAT)) LL_GOSAT=.TRUE.

  ENDDO
  DEALLOCATE(IO3SENSOR)

  ALLOCATE(ZPRES_AK(YDGP5%NDLEN,YDSET%MXBDY,JPMX_AK),&
    & ZWEIGHT_AK(YDGP5%NDLEN,YDSET%MXBDY,JPMX_AK),&
    & ZPRIOR_AK(YDGP5%NDLEN,YDSET%MXBDY,JPMX_AK),&
    & INAK(YDGP5%NDLEN,YDSET%MXBDY))
  INAK(:,1:YDSET%MXBDY)=0
  ZPRES_AK(:,1:YDSET%MXBDY,1:JPMX_AK)=RMDI
  ZWEIGHT_AK(:,1:YDSET%MXBDY,1:JPMX_AK)=0.0_JPRB
  ZPRIOR_AK(:,1:YDSET%MXBDY,1:JPMX_AK)=0.0_JPRB
  IF (LL_GOSAT .AND. L_ACOS_CO2) THEN 
    ALLOCATE(ZPRIOR_TC(YDGP5%NDLEN,YDSET%MXBDY))
    ZPRIOR_TC(:,1:YDSET%MXBDY)=0.0_JPRB
  ENDIF
  IF (LL_OCO2 .AND. LDFINAL) THEN
    ALLOCATE(ZDIF_SP(YDGP5%NDLEN,YDSET%MXBDY))
    ZDIF_SP(:,1:YDSET%MXBDY)=0.0_JPRB
  ENDIF

  ! Get index to first element of each required ODB array column
  IDX_PAK_1  = SATBODY%GET_COLUMN_INDEX("pak_1@resat_averaging_kernel")
  IDX_WAK_1  = SATBODY%GET_COLUMN_INDEX("wak_1@resat_averaging_kernel")
  IDX_APAK_1 = SATBODY%GET_COLUMN_INDEX("apak_1@resat_averaging_kernel")

  DO JBODY=1,ROBODY%MAX_DATUM_PER_REPORT
    DO JOBS = 1,YDGP5%NDLEN
      IF(JBODY > ROBODY%REPORT_END_ROW(JOBS)+1-ROBODY%REPORT_START_ROW(JOBS)) CYCLE 
      IBODY = ROBODY%REPORT_START_ROW(JOBS)+(JBODY-1)

      LLREO3_AK = (SATHDR%HDR%RETRTYPE(JOBS) == 1)
      IF (LLREO3_AK) THEN
        INAK(JOBS,JBODY)  = SATBODY%RESAT_AVERAGING_KERNEL%NAK(IBODY)
        IF(INAK(JOBS,JBODY) > 0 .AND. ABS(INAK(JOBS,JBODY)) < 1000) THEN
          IF (.NOT.LL_AK) LL_AK=.TRUE.
          ZPRES_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  =&
          & SATBODY%DATA(IBODY,IDX_PAK_1:IDX_PAK_1+INAK(JOBS,JBODY)-1)
          ZWEIGHT_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  =&
          & SATBODY%DATA(IBODY,IDX_WAK_1:IDX_WAK_1+INAK(JOBS,JBODY)-1)
          ZPRIOR_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  =&
          & SATBODY%DATA(IBODY,IDX_APAK_1:IDX_APAK_1+INAK(JOBS,JBODY)-1)
          IF (LENKF .AND. LDSCREEN) THEN
            ROBODY%BODY%VERTCO_REFERENCE_1(IBODY) = ZPRES_AK(JOBS,JBODY,(INAK(JOBS,JBODY)+1)/2)
            WRITE(NULOUT,*) 'O3 PRES RE-ASS ',ROBODY%BODY%VERTCO_REFERENCE_1(IBODY),&
            & INAK(JOBS,JBODY),ZPRES_AK(JOBS,JBODY,1),&
            & ZPRES_AK(JOBS,JBODY,INAK(JOBS,JBODY))
          ENDIF
        ENDIF
        IF (LL_GOSAT .AND.  L_ACOS_CO2) THEN
          IF (SATBODY%ERRSTAT%OBS_AK_ERROR(IBODY) /= RMDI)&
            & ZPRIOR_TC(JOBS,JBODY)  =&
            & SATBODY%ERRSTAT%OBS_AK_ERROR(IBODY)
        ENDIF
        IF (LL_OCO2 .AND. LDFINAL) THEN
          ZDIF_SP(JOBS,JBODY)=SATHDR%RESAT%CLOUD_TOP_PRESS(JOBS)
        ENDIF
      ENDIF

    ENDDO 
  ENDDO 

ENDIF

VNM_LOOP: DO JVNM=1,NVNUMAX

  CALL OBSOP_VARNO_SUBSET(IVNMRQ,YDGP5%NDLEN,YDSET%MXBDY,JVNM,ICOUNT,IMXCOUNT,IPNLV)
  IF(IMXCOUNT == 0) CYCLE 

  ! Allow only CAMS specific variables into this loop; i.e., no IFS ozone
  IF( ALL(JVNM /= (/VARNO%AEROD,&
    &               VARNO%COD,&
    &               VARNO%RFLTNC,&
    &               VARNO%OD,&
    &               VARNO%RAO,&
    &               VARNO%LIBKSC,&
    &               VARNO%CHEM1,&
    &               VARNO%CHEM2,&
    &               VARNO%CHEM3,&
    &               VARNO%CHEM4,&
    &               VARNO%CHEM5,&
    &               VARNO%GHG1,&
    &               VARNO%GHG2/) )) CYCLE


  ! Identify layer quantities
  LL_LAYER = ( (.NOT.LL_AK) .AND. (.NOT.LL_ISAC) .AND. (&
    &  (JVNM == VARNO%CHEM1) .OR. (JVNM == VARNO%CHEM2) .OR. (&
    &  JVNM == VARNO%CHEM3) .OR. (JVNM == VARNO%CHEM4) .OR. (&
    &  JVNM == VARNO%CHEM5) ))

  ! For this varno, contracted lists of vertical positions and observation output "PP"
  ALLOCATE(ZXPP(YDGP5%NDLEN,IMXCOUNT,IDF))
  IF (LLAD) ZXPP=0.0_JPRB
  ALLOCATE(ZVPOBS(YDGP5%NDLEN,IMXCOUNT))
  ALLOCATE(ZVPOBS_L(YDGP5%NDLEN,IMXCOUNT))
  ZVPOBS(:,:)=50000.0_JPRB
  ZVPOBS_L(:,:)=50000.0_JPRB
  DO JNLV=1,IMXCOUNT
    DO JOBS=1,YDGP5%NDLEN
      IF(JNLV <= ICOUNT(JOBS)) THEN
        JBODY=IPNLV(JOBS,JNLV)
        ZVPOBS(JOBS,JNLV)=ZVERTP(JOBS,JBODY)
        ZVPOBS_L(JOBS,JNLV)=ZVERTP_L(JOBS,JBODY)
        IF (LLAD) THEN
          IF(.NOT. LL_LAYER) THEN
            ZXPP(JOBS,JNLV,1)=PHOFX(JOBS,JBODY)
          ELSE
            ZXPP(JOBS,JNLV,:)=ZLAYL(:)*PHOFX(JOBS,JBODY)
          ENDIF
          PHOFX(JOBS,JBODY)=0.0_JPRB
        ENDIF
      ENDIF
    ENDDO
  ENDDO

  ! Aerosol optical depth 
  IF(JVNM==VARNO%AEROD) THEN

    IF(L_AOD_DUALCV_OP) THEN

      IF (LLDIRECT) THEN
        CALL AOD_DUALCV_OP(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5, ZXPP)
      ELSEIF (LLTL) THEN
        CALL AOD_DUALCV_TL(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP_TL,YDGP5,ZXPP)
      ELSEIF (LLAD) THEN
        CALL AOD_DUALCV_AD(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP_AD,YDGP5,ZXPP)
      ENDIF

    ELSE ! "Simple" version of the aerosol optical depth obs operator

      IF (LLDIRECT) THEN
        CALL AOD_OP(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5, ZXPP)
      ELSEIF (LLTL) THEN
        CALL AOD_TL(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP_TL,YDGP5,ZXPP)
      ELSEIF (LLAD) THEN
        CALL AOD_AD(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP_AD,YDGP5,ZXPP)
      ENDIF

    ENDIF

  ! Cloud optical depth
  ELSEIF(JVNM==VARNO%COD) THEN

    ALLOCATE(ZTAUC(YDGP5%NDLEN,YDGP5%NFLEVG))

    IF (LLDIRECT) THEN
      CALL COD_OP(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5,ZXPP,ZTAUC)
    ELSEIF (LLTL) THEN
      CALL COD_OPTL(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP_TL,YDGP5,ZXPP,ZTAUC)
    ELSEIF (LLAD) THEN
      CALL COD_OPAD(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP_AD,YDGP5,ZXPP,ZTAUC)
    ENDIF

    DEALLOCATE(ZTAUC)

  ! Aerosol reflectance
  ! Aerosol optical depth (multi-channel)
  ELSEIF(JVNM==VARNO%RFLTNC .OR. JVNM==VARNO%OD) THEN
    ZXPP=0.0_JPRB

  ! Ratio fine mode to total aerosol optical depth at 0.55 microns
  ELSEIF(JVNM==VARNO%RAO) THEN

    IF (LLDIRECT) THEN
      CALL RAO_OP(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5, ZXPP)
    ELSEIF (LLTL) THEN
      CALL RAO_TL(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP_TL,YDGP5,ZXPP)
    ELSEIF (LLAD) THEN
      CALL RAO_AD(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP_AD,YDGP5,ZXPP)
    ENDIF

  ! Aerosol lidar backscattering
  ELSEIF(JVNM==VARNO%LIBKSC) THEN 
 
    ! BEN - For now it only works with SINGLE AEROSOL CV abort if otherwise
    IF(L_AOD_DUALCV_OP) THEN

      WRITE(NULERR,*)'HOP: L_AOD_DUALCV_OP=',L_AOD_DUALCV_OP
      CALL ABOR1('HOP: Lidar backscattering operator (LBS) only works when L_AOD_DUALCV_OP==F!!!!')

    ENDIF

    ! BEN - Check that YDSET%MXBDY is not greater than YREAERLID%NAELID
    IF(YDSET%MXBDY > YREAERLID%NAELID) THEN
      WRITE(NULOUT,*) 'HOP: YDSET%MXBDY = ', YDSET%MXBDY, ' YREAERLID%NAELID = ', YREAERLID%NAELID
      CALL ABOR1('HOP: YDSET%MXBDY > YREAERLID%NAELID')
    ENDIF

    ZLIDPRES(:,1:YDSET%MXBDY)=RMDI

    DO JBODY=1,ROBODY%MAX_DATUM_PER_REPORT
      DO JOBS = 1,YDGP5%NDLEN
        IF(JBODY > ROBODY%REPORT_END_ROW(JOBS)+1-ROBODY%REPORT_START_ROW(JOBS)) CYCLE 
        IBODY = ROBODY%REPORT_START_ROW(JOBS)+(JBODY-1)

        ! BEN - Aerosol lidar backscattering (LBS, VARNO%LIBKSC, varno = 222)
        IF(ROBODY%BODY%VARNO(IBODY) == VARNO%LIBKSC ) ZLIDPRES(JOBS,JBODY)&
          &  = ROBODY%BODY%VERTCO_REFERENCE_1(IBODY)

      ENDDO 
    ENDDO 

    IDFS=3

    ALLOCATE(ZGAUX5(YDGP5%NDLEN,IMXCOUNT,1))
    ALLOCATE(ZTQOPP5(YDGP5%NDLEN,IMXCOUNT,IDFS))
    ALLOCATE(ZAERLID5(YDGP5%NDLEN,IMXCOUNT,YDGP5%NGEMS))

    ! Interpolate model inputs to the lidar pressure levels (height to pressure conversion in hretr.F90)
    CALL PPNEW(YDGP5,ZLIDPRES,ICOUNT,ZGAUX5,  CDPAR='Z')
    CALL PPNEW(YDGP5,ZLIDPRES,ICOUNT,ZTQOPP5, CDPAR='TV1')  ! T, Q and ozone
    CALL PPNEW(YDGP5,ZLIDPRES,ICOUNT,ZAERLID5,KGRIBCODE=-1) ! All available composition variables

    IF(LLTL.OR.LLAD) THEN
      ALLOCATE(ZGAUX(YDGP5%NDLEN,IMXCOUNT,1))
      ALLOCATE(ZTQOPP(YDGP5%NDLEN,IMXCOUNT,IDFS))
      ALLOCATE(ZAERLID(YDGP5%NDLEN,IMXCOUNT,YDGP5%NGEMS))
      IF(LLTL) THEN
        CALL PPNEW(YDGP5,ZLIDPRES,ICOUNT,ZGAUX,  YDGP_TL=YDGP_TL,CDPAR='Z')
        CALL PPNEW(YDGP5,ZLIDPRES,ICOUNT,ZTQOPP, YDGP_TL=YDGP_TL,CDPAR='TV1') 
        CALL PPNEW(YDGP5,ZLIDPRES,ICOUNT,ZAERLID,YDGP_TL=YDGP_TL,KGRIBCODE=-1) 
      ELSEIF(LLAD) THEN
        ZGAUX=0.0_JPRB
        ZTQOPP=0.0_JPRB
        ZAERLID=0.0_JPRB
      ENDIF
    ENDIF
    
    DO JOBS=1,YDGP5%NDLEN  ! Loop over horizontal points

      ! Only use levels with no missing data
      IMXCNTLID=ICOUNT(JOBS)

      ALLOCATE(ZPRESLID(1,IMXCNTLID))
      ZPRESLID(1,1:IMXCNTLID)= ZLIDPRES(JOBS,1:IMXCNTLID)

      ALLOCATE(ZCO2LID5(1,IMXCNTLID))
      ALLOCATE(ZNO2LID5(1,IMXCNTLID))
      !CP: ZLISIS/ZLISIT used either in the direct as model field or in tl/ad as perturbation
      ALLOCATE(ZLISIS(1,YREAERLID%NWLID,0:IMXCNTLID))
      ALLOCATE(ZLISIT(1,YREAERLID%NWLID,0:IMXCNTLID))

      ! For now, contribution from NO2 is neglected
      ZNO2LID5(1,:) = 0.0_JPRB
      ! Fixed value for CO2
      ZCO2LID5(1,:) = 378.0_JPRB * 1.E-06 ! in kg/kg

      ! BEN - For now, this is fixed, but this information will have to come from ODB
      LLIDSAT=.TRUE. ! true if lidar data are from satellite, false if from ground-based stations

      ! BEN - now call the lidar operator
      IF (LLDIRECT) THEN

        CALL AER_LIDSIMOP ( 1, 1, IMXCNTLID, IDFS, ZPRESLID,&
          & ZCO2LID5, ZNO2LID5, &
          & ZGAUX5(JOBS:JOBS,1:IMXCNTLID,1), ZTQOPP5(JOBS:JOBS,1:IMXCNTLID,:), ZAERLID5(JOBS:JOBS,1:IMXCNTLID,:),&
          & YDGP5, ZLISIS, ZLISIT)

      ELSE ! tl/ad cases

        ! Allocate of tl/ad variables not still allocated
        ALLOCATE(ZCO2LID (1,IMXCNTLID))
        ALLOCATE(ZNO2LID (1,IMXCNTLID))

        IF (LLTL) THEN

          ZNO2LID (1,:) = 0.0_JPRB ! as NO2 contribution neglected currently
          ZCO2LID (1,:) = 0.0_JPRB ! perturbations in CO2 are not considered

          CALL AER_LIDSIMTL ( 1, 1, IMXCNTLID , IDFS,  LLPHYLIN, ZPRESLID ,&
            & ZCO2LID5,ZNO2LID5,ZGAUX5(JOBS:JOBS,1:IMXCNTLID,1),ZTQOPP5(JOBS:JOBS,1:IMXCNTLID,:),ZAERLID5(JOBS:JOBS,1:IMXCNTLID,:),&
            & ZCO2LID ,ZNO2LID ,ZGAUX(JOBS:JOBS,1:IMXCNTLID,1) ,ZTQOPP(JOBS:JOBS,1:IMXCNTLID,:) ,ZAERLID(JOBS:JOBS,1:IMXCNTLID,:) ,&
            & YDGP5, ZLISIS , ZLISIT  )

        ELSEIF (LLAD) THEN

          ! Set adjoint variables to zero
          ZCO2LID(:,:) = 0.0_JPRB
          ZNO2LID(:,:) = 0.0_JPRB
          ZLISIS(:,:,:) = 0.0_JPRB
          ZLISIT(:,:,:) = 0.0_JPRB

          IF (LLIDSAT) THEN
            ZLISIT (1,2,1:IMXCNTLID) = ZXPP(JOBS,1:IMXCNTLID,1) ! 2 corresponds to 532 nm -
                                                               !again this info will have to come from ODB
          ELSE
            ZLISIS (1,2,1:IMXCNTLID) = ZXPP(JOBS,1:IMXCNTLID,1)
          ENDIF

          CALL AER_LIDSIMAD ( 1, 1, IMXCNTLID , IDFS, LLPHYLIN, ZPRESLID ,&
            & ZCO2LID5,ZNO2LID5,ZGAUX5(JOBS:JOBS,1:IMXCNTLID,1),ZTQOPP5(JOBS:JOBS,1:IMXCNTLID,:),ZAERLID5(JOBS:JOBS,1:IMXCNTLID,:),&
            & ZCO2LID ,ZNO2LID ,ZGAUX(JOBS:JOBS,1:IMXCNTLID,1) ,ZTQOPP(JOBS:JOBS,1:IMXCNTLID,:) ,ZAERLID(JOBS:JOBS,1:IMXCNTLID,:) ,&
            & YDGP5, ZLISIS , ZLISIT  )

        ENDIF

        ! BEN - deallocate lidar backscattering arrays
        DEALLOCATE(ZCO2LID,ZNO2LID)

      ENDIF

      IF (LLDIRECT.OR.LLTL) THEN
        DO JNLV=1,IMXCOUNT
          IF(JNLV > ICOUNT(JOBS)) CYCLE
          IBDY=IPNLV(JOBS,JNLV)
          IF(LLIDSAT) THEN
            ! 2 corresponds to 532 nm - again this info will have to come from ODB
            PHOFX(JOBS,IBDY)=ZLISIT(1,2,JNLV)
          ELSE
            PHOFX(JOBS,IBDY)=ZLISIS(1,2,JNLV)
          ENDIF
        ENDDO
      ENDIF

      DEALLOCATE(ZCO2LID5,ZNO2LID5)
      DEALLOCATE(ZLISIS,ZLISIT)
      DEALLOCATE(ZPRESLID)

    ENDDO ! End loop over horizontal points

    IF(LLTL.OR.LLAD) THEN
      IF(LLAD) THEN
        CALL PPNEW(YDGP5,ZLIDPRES,ICOUNT,ZGAUX,  YDGP_AD=YDGP_AD,CDPAR='Z')
        CALL PPNEW(YDGP5,ZLIDPRES,ICOUNT,ZTQOPP, YDGP_AD=YDGP_AD,CDPAR='TV1') 
        CALL PPNEW(YDGP5,ZLIDPRES,ICOUNT,ZAERLID,YDGP_AD=YDGP_AD,KGRIBCODE=-1) 
      ENDIF
      DEALLOCATE(ZGAUX,ZTQOPP,ZAERLID)
    ENDIF

    DEALLOCATE(ZGAUX5,ZTQOPP5,ZAERLID5)

  ELSEIF(ANY(JVNM==(/VARNO%CHEM1,VARNO%CHEM2,VARNO%CHEM3,VARNO%CHEM4,VARNO%CHEM5,VARNO%GHG1,VARNO%GHG2/))) THEN

    ! AJGDB link between varno and grib code should be formalised somewhere else eventually, but the 
    ! observation operator fundamentally needs to know how to map from an observation (e.g. varno/satellite etc.)
    ! to a geophysical variable in the model, there is no way round this!:
    IF(    JVNM == VARNO%GHG1) THEN
      IGRIBC=210061 ! CO2
    ELSEIF(JVNM == VARNO%GHG2) THEN
      IGRIBC=210062 ! CH4
    ELSEIF(JVNM == VARNO%CHEM1) THEN
      IGRIBC=210121 ! NO2
    ELSEIF(JVNM == VARNO%CHEM2) THEN
      IGRIBC=210122 ! SO2
    ELSEIF(JVNM == VARNO%CHEM3) THEN
      IGRIBC=210123 ! CO
    ELSEIF(JVNM == VARNO%CHEM4) THEN
      IGRIBC=210124 ! CH2O / HCHO
    ELSEIF(JVNM == VARNO%CHEM5) THEN
      IGRIBC=210203 ! GO3 == "gems ozone"
    ELSE
      CALL ABOR1(' Unrecognised varno - please provide translation to a grib code')
    ENDIF
  
    ! One-per varno allocations and fills
    ALLOCATE(IAK(YDGP5%NDLEN,IMXCOUNT))
    IAK(:,:)=0.0_JPRB
    ALLOCATE(ZPAK(YDGP5%NDLEN,IMXCOUNT,JPMX_AK))
    ZPAK(:,:,:)=50000.0_JPRB
    ALLOCATE(ZWAK(YDGP5%NDLEN,IMXCOUNT,JPMX_AK))
    ZWAK(:,:,:)=0.0_JPRB
    ALLOCATE(ZAPAK(YDGP5%NDLEN,IMXCOUNT,JPMX_AK))
    ZAPAK(:,:,:)=0.0_JPRB
    IF (LL_GOSAT .AND. L_ACOS_CO2) THEN 
      ALLOCATE(ZAPTC(YDGP5%NDLEN,IMXCOUNT))
      ZAPTC(:,:)=0.0_JPRB
    ENDIF

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,YDGP5%NDLEN
        IF(JNLV <= ICOUNT(JOBS)) THEN
          IBDY=IPNLV(JOBS,JNLV)

          IAK(JOBS,JNLV)=INAK(JOBS,IBDY)
          IF(IAK(JOBS,JNLV) > 0) THEN
            ZPAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) =&
                & ZPRES_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            ZWAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) =&
                & ZWEIGHT_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            ZAPAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) =&
                & ZPRIOR_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            IF (LL_GOSAT .AND. (JVNM==VARNO%GHG1) .AND. L_ACOS_CO2) THEN
              ZAPTC(JOBS,JNLV) =&
                & ZPRIOR_TC(JOBS,IBDY)
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    !* Greenhouse gases (GHG) operator
    IF(JVNM==VARNO%GHG1 .OR. JVNM==VARNO%GHG2) THEN

      !* GEMS operators using averaging kernels
      IF (LL_AK) THEN

        IF (LL_GOSAT .AND. (JVNM==VARNO%GHG1) .AND. L_ACOS_CO2) THEN

          IF (LLDIRECT) THEN
            CALL ACOS_AK_OP(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
              & IAK,ZWAK,ZAPAK,ZAPTC,ZPAK,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),&
              & YDGP5%PXPD(:,:,:,IH),YDGP5,IDF,ZXPP)

          ELSEIF (LLTL) THEN
            CALL ACOS_AK_TL(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
              & IAK,ZWAK,ZAPAK,ZPAK,YDGP_TL%PXP(:,:,:,IH),YDGP_TL%PXPD(:,:,:,IH),YDGP_TL,&
              & IDF,ZXPP,&
              & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5)
          ELSEIF (LLAD) THEN

            CALL ACOS_AK_AD(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
              & IAK,ZWAK,ZAPAK,ZPAK,YDGP_AD%PXP(:,:,:,IH),YDGP_AD%PXPD(:,:,:,IH),YDGP_AD,&
              & IDF,ZXPP,&
              & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5)

          ENDIF

        ELSEIF (LL_OCO2 .AND. LDFINAL) THEN
          CALL GHG_AK_OP(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
            & IAK,ZWAK,ZAPAK,ZPAK,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),&
            & YDGP5,IDF,ZXPP,ZDIF_SP)
          SATHDR%RESAT%CLOUD_TOP_PRESS(:)=ZDIF_SP(:,1)

        ELSE

          IF (LLDIRECT) THEN
            CALL GHG_AK_OP(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
            & IAK,ZWAK,ZAPAK,ZPAK,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),&
            & YDGP5,IDF,ZXPP)

          ELSEIF (LLTL) THEN
            CALL GHG_AK_TL(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
              & IAK,ZWAK,ZAPAK,ZPAK,YDGP_TL,&
              & IDF,ZXPP,&
              & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5)

          ELSEIF (LLAD) THEN
            CALL GHG_AK_AD(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
              & IAK,ZWAK,ZAPAK,ZPAK,YDGP_AD,&
              & IDF,ZXPP,&
              & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5)
          ENDIF
        ENDIF

        !* GHG operators without averaging kernels
      ELSE

        !*          Mean Total Column CO2 Mixing Ratio
        IF (ANY(JVNM==(/VARNO%GHG1,VARNO%GHG2/))) THEN
          ZSOLEL(:) = SATHDR%RESAT%SOLAR_ELEVATION(:)
        ENDIF

        IF(JVNM==VARNO%GHG1) THEN

          IF (LLDIRECT) THEN
            CALL CO2_TCMR(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,ICOUNT,YDGP5%PRESH(:,:,IH), &
              & YDGP5%PRESF(:,:,IH),ZSOLEL, YDGP5, ZXPP)
          ELSEIF (LLTL) THEN
             CALL CO2_TCMR_TL(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,ICOUNT,&
              & YDGP_TL%PRESH(:,:,IH),YDGP_TL%PRESF(:,:,IH),&
              & YDGP_TL,&
              & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),ZSOLEL,&
              & YDGP5,&
              & ZXPP)
          ELSEIF (LLAD) THEN
             CALL CO2_TCMR_AD(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,ICOUNT,&
              & YDGP_AD%PRESH(:,:,IH),YDGP_AD%PRESF(:,:,IH),&
              & YDGP_AD,&
              & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),ZSOLEL,&
              & YDGP5,&
              & ZXPP)
          ENDIF

        ENDIF

        !* Mean Total Column CH4 Mixing Ratio
        IF(JVNM==VARNO%GHG2) THEN

          IF (LLDIRECT) THEN
            ALLOCATE(ZCH4COR(YDGP5%NDLEN,IMXCOUNT))
            CALL CH4_TCMR(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,ICOUNT,YDGP5%PRESH(:,:,IH), &
              & YDGP5%PRESF(:,:,IH),ZSOLEL, YDGP5, ZXPP, ZCH4COR)
            SATHDR%RESAT%METHANE_CORRECTION(:) = ZCH4COR(:,1)
            DEALLOCATE(ZCH4COR)
          ELSEIF (LLTL) THEN
            CALL CH4_TCMR_TL(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,ICOUNT,&
              & YDGP_TL%PRESH(:,:,IH),YDGP_TL%PRESF(:,:,IH),&
              & YDGP_TL,&
              & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),ZSOLEL,&
              & YDGP5,&
              & ZXPP)
          ELSEIF (LLAD) THEN
            CALL CH4_TCMR_AD(YDGP5%NFLEVG,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,ICOUNT,&
              & YDGP_AD%PRESH(:,:,IH),YDGP_AD%PRESF(:,:,IH),&
              & YDGP_AD,&
              & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),ZSOLEL,&
              & YDGP5,&
              & ZXPP)
          ENDIF

        ENDIF

      ENDIF

    ELSEIF(JVNM==VARNO%CHEM1 .OR. JVNM==VARNO%CHEM2 .OR. JVNM==VARNO%CHEM3 .OR. JVNM==VARNO%CHEM4 .OR. JVNM==VARNO%CHEM5) THEN

      !* CHEM operator

      IF (LL_ISAC) THEN

        !* CHEM mixing ratio
        IF (LLDIRECT) THEN
          CALL ISAC_GRG(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
            & ZVPOBS,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),&
            & YDGP5,IDF,ZXPP)
        ELSEIF (LLTL) THEN
           CALL ISAC_GRGTL(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
            & ZVPOBS,YDGP_TL%PRESH(:,:,IH),YDGP_TL%PRESF(:,:,IH),YDGP_TL%PXP(:,:,:,IH),YDGP_TL%PXPD(:,:,:,IH),YDGP_TL,&
            & IDF,ZXPP, &
            & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5)
        ELSEIF (LLAD) THEN
           CALL ISAC_GRGAD(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
            & ZVPOBS,YDGP_AD%PRESH(:,:,IH),YDGP_AD%PRESF(:,:,IH),YDGP_AD%PXP(:,:,:,IH),YDGP_AD%PXPD(:,:,:,IH),YDGP_AD,&
            & IDF,ZXPP, &
            & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5)
        ENDIF

      ELSE !.not. LL_ISAC

        !*          4.5.12c CHEM columns
        IF (LL_AK) THEN

          !*          4.5.12c1 GEMS operators using averaging kernels
          IF(LL_MOPITT) THEN
            IF (LLDIRECT) THEN
              IF (MAXVAL(ICOUNT(1:YDGP5%NDLEN)) > 1) THEN 
                CALL MOPITT_PROFILE_AK_OP(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
                  & IAK,ZWAK,ZAPAK,ZPAK,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),&
                  & YDGP5,IDF,ZXPP)
              ELSE
                CALL MOPITT_AK_OP(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
                  & IAK,ZWAK,ZAPAK,ZPAK,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),&
                  & YDGP5,IDF,ZXPP)
              ENDIF
            ELSEIF (LLTL) THEN
              CALL MOPITT_PROFILE_AK_TL(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
                & IAK,ZWAK,ZAPAK,ZPAK,YDGP_TL%PXP(:,:,:,IH),YDGP_TL%PXPD(:,:,:,IH),YDGP_TL,&
                & IDF,ZXPP,&
                & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5)
              CALL MOPITT_AK_TL(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
                & IAK,ZWAK,ZAPAK,ZPAK,YDGP_TL%PXP(:,:,:,IH),YDGP_TL%PXPD(:,:,:,IH),YDGP_TL,&
                & IDF,ZXPP,&
                & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5)
            ELSEIF (LLAD) THEN
              CALL MOPITT_PROFILE_AK_AD(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
                & IAK,ZWAK,ZAPAK,ZPAK,YDGP_AD%PXP(:,:,:,IH),YDGP_AD%PXPD(:,:,:,IH),YDGP_AD,&
                & IDF,ZXPP,&
                & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5)
              CALL MOPITT_AK_AD(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
                & IAK,ZWAK,ZAPAK,ZPAK,YDGP_AD%PXP(:,:,:,IH),YDGP_AD%PXPD(:,:,:,IH),YDGP_AD,&
                & IDF,ZXPP,&
                & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5)
            ENDIF

          ELSE !.not. LL_MOPITT
            IF (LLDIRECT) THEN
              CALL GRG_AK_OP(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
                & IAK,ZWAK,ZAPAK,ZPAK,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),&
                & YDGP5,IDF,ZXPP)
            ELSEIF (LLTL) THEN
              CALL GRG_AK_TL(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
                & IAK,ZWAK,ZPAK,YDGP_TL%PXP(:,:,:,IH),YDGP_TL%PXPD(:,:,:,IH),YDGP_TL,&
                & IDF,ZXPP,&
                & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5)
            ELSEIF (LLAD) THEN
              CALL GRG_AK_AD(YDGP5%NFLEVG,YDGP5%NPPM,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,IGRIBC,ICOUNT,&
                & IAK,ZWAK,ZPAK,YDGP_AD%PXP(:,:,:,IH),YDGP_AD%PXPD(:,:,:,IH),YDGP_AD,&
                & IDF,ZXPP,&
                & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5)
            ENDIF

          ENDIF

        ELSE !.not. LL_AK

          !* CHEM operators without averaging kernels
          CALL PPNEW(YDGP5,ZVPOBS,ICOUNT,ZXPP(:,:,1:1),KGRIBCODE=IGRIBC,LDGEMS_PWC=.TRUE.,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)
          IF(LL_LAYER) THEN
            CALL PPNEW(YDGP5,ZVPOBS_L,ICOUNT,ZXPP(:,:,2:2),KGRIBCODE=IGRIBC,LDGEMS_PWC=.TRUE.,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)
          ENDIF

        ENDIF !end .not. LL_AK
      ENDIF !end .not. LL_ISAC
    ENDIF !end various JVNM on chemical species subsets

    DEALLOCATE(IAK,ZPAK,ZWAK,ZAPAK)

  ENDIF !end various JVNM

  IF( JVNM /= VARNO%LIBKSC ) THEN
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,YDGP5%NDLEN
        IF (JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        IF(.NOT. LL_LAYER) THEN
          PHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ELSE
          PHOFX(JOBS,IBDY)=ZLAYL(1)*ZXPP(JOBS,JNLV,1)&
            & +ZLAYL(2)*ZXPP(JOBS,JNLV,2)
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  DEALLOCATE(ZXPP,ZVPOBS,ZVPOBS_L)

ENDDO VNM_LOOP

IF(ALLOCATED(ZPRES_AK))   DEALLOCATE(ZPRES_AK)
IF(ALLOCATED(ZWEIGHT_AK)) DEALLOCATE(ZWEIGHT_AK)
IF(ALLOCATED(ZPRIOR_AK))  DEALLOCATE(ZPRIOR_AK)
IF(ALLOCATED(INAK))       DEALLOCATE(INAK)
IF(ALLOCATED(ZPRIOR_TC))  DEALLOCATE(ZPRIOR_TC)
IF(ALLOCATED(ZAPTC))      DEALLOCATE(ZAPTC)
IF(ALLOCATED(ZDIF_SP))    DEALLOCATE(ZDIF_SP)

IF (LHOOK) CALL DR_HOOK('OBSOP_COMPOSITION',1,ZHOOK_HANDLE)


END SUBROUTINE OBSOP_COMPOSITION
