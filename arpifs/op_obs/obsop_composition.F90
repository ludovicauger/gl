SUBROUTINE OBSOP_COMPOSITION(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                           & YDGP5,LDSCREEN,LDFINAL,KDBDY,KOBSTYPE,PHOFX)

! Observation operator for composition

! MODIFICATIONS
! -------------

! A. Geer      23 July 2015  FIRST VERSION: code moved out of old "hop"
! O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

! -------------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE YOMOBS   , ONLY : L_AOD_DUALCV_OP, L_ACOS_CO2
USE YOMANCS  , ONLY : RMDI
USE YOMVNMB  , ONLY : NVNUMAX
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF
USE VARNO_MODULE, ONLY : VARNO
USE YOMCOCTP , ONLY : NISAC
USE YOEAERLID, ONLY : YREAERLID
USE YOMLUN   , ONLY : NULERR   , NULOUT
USE YOMSATS  , ONLY : NSENSOR_MOPITT, MSENSOR_GOSAT, MSENSOR_OCO2
USE ENKF_MIX , ONLY : LENKF   ! AJGDB OOPS incompatible 
USE INTDYN_MOD,ONLY : YYTXYB  ! AJGDB OOPS incompatible
USE PARCMA   , ONLY : JPMX_AK
USE ODB_INTERFACE, ONLY: AVIEW

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(AVIEW), INTENT(INOUT)      :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP5     ! Model variables at observation locations
LOGICAL,             INTENT(IN) :: LDSCREEN  ! Indicates that one-off screening and other preparations should be done
LOGICAL,             INTENT(IN) :: LDFINAL   ! Final trajectory (not OOPS conmpliant)
INTEGER(KIND=JPIM),  INTENT(IN) :: KDBDY
INTEGER(KIND=JPIM),  INTENT(IN) :: KOBSTYPE     
REAL(KIND=JPRB),  INTENT(INOUT) :: PHOFX(YDGP5%NDLEN,KDBDY)

INTEGER(KIND=JPIM) :: IVNMRQ(YDGP5%NDLEN,KDBDY), IPNLV(YDGP5%NDLEN,KDBDY)
INTEGER(KIND=JPIM) :: ICOUNT(YDGP5%NDLEN), IMXCOUNT
TYPE (TYPE_GEMSPROF), ALLOCATABLE :: YLGEMSPROF5(:,:)
INTEGER(KIND=JPIM) :: JOBS,JBODY,IBODY,JVNM,JNLV,IVARL,IBDY,IDF
CHARACTER (LEN = 10) :: CLV
!   ZVERTP  : Vertical position of obs datum (Pressure/Height/Channel)
!   ZVERTP_L: Vertical position of obs datum (Lower level)
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,KDBDY) :: ZVERTP,ZVERTP_L
REAL(KIND=JPRB), ALLOCATABLE :: ZTAUC(:,:)
!BEN Extra variables for aerosol lidar backscattering
!   ZLIDPRES : Pressure levels for lidar backscattering calculations
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,KDBDY) :: ZLIDPRES
! BEN - Extra variables for total cloud cover computation (for VARBC AOD)
LOGICAL :: LLCLDCOVER
REAL(KIND=JPRB), ALLOCATABLE :: ZPRESLID(:)
INTEGER(KIND=JPIM)              :: IMXCNTLID, ICNTXLID(1)
REAL(KIND=JPRB), ALLOCATABLE :: ZCO2LID5(:,:), ZNO2LID5(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGAUX(:,:,:), ZGEOPLID5(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLISIS5(:,:,:), ZLISIT5(:,:,:)
INTEGER(KIND=JPIM) :: IDFS
REAL(KIND=JPRB), ALLOCATABLE :: ZTQOPP5(:,:,:)
LOGICAL :: LLIDSAT
LOGICAL :: LL_LAYER, LL_AK, LL_GOSAT, LL_OCO2, LL_MOPITT, LL_ISAC, LLREO3_AK
REAL(KIND=JPRB) :: ZLAYL(2)
!   Sensor for reo3 data
INTEGER(KIND=JPIM), ALLOCATABLE :: IO3SENSOR(:)
!   Solar elevation for ozone data
REAL(KIND=JPRB), ALLOCATABLE :: ZSOLEL(:)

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
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP(:,:,:),ZXPPB(:,:),ZXPRED(:,:),ZYPRED(:,:),ZVPOBS(:,:),ZVPOBS_L(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPAK(:,:,:),ZWAK(:,:,:),ZAPAK(:,:,:), ZAPTC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCH4COR(:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "obsop_varno_subset.intfb.h"
#include "abor1.intfb.h"
#include "gems_profs.intfb.h"
#include "gems_profs_dealloc.intfb.h"
#include "fcobs.func.h"
#include "map_varno_to_nvar.intfb.h"
#include "aer_lidsimop.intfb.h"
#include "acos_ak_op.intfb.h"
#include "aod_op.intfb.h"
#include "aod_dualcv_op.intfb.h"
#include "cod_op.intfb.h"
#include "rao_op.intfb.h"
#include "mopitt_ak_op.intfb.h"
#include "ch4_tcmr.intfb.h"
#include "co2_tcmr.intfb.h"
#include "isac_grg.intfb.h"
#include "ghg_ak_op.intfb.h"
#include "grg_ak_op.intfb.h"
#include "ppobsa.intfb.h"

IF (LHOOK) CALL DR_HOOK('OBSOP_COMPOSITION',0,ZHOOK_HANDLE)

LL_ISAC   = KOBSTYPE == NISAC 
LL_AK     = .FALSE.

! AJGDB ultimately we will remove the gemsprofs but for now, this translates out of gom_plus
CALL GEMS_PROFS(YDGP5%NDLEN,YDGP5%NHORIZ,YDGP5,YLGEMSPROF5)

! Find the varnos & levels
IVNMRQ=0
ZVERTP=RMDI
ZVERTP_L=RMDI
DO JBODY=1,KDBDY
  DO JOBS = 1,YDGP5%NDLEN
    IF(JBODY > ROBODY%MLNKH2B(JOBS+1)-ROBODY%MLNKH2B(JOBS)) CYCLE 
    IBODY = ROBODY%MLNKH2B(JOBS)+(JBODY-1)

    IVNMRQ(JOBS,JBODY)  = ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) 
    ZVERTP(JOBS,JBODY)  = ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)
    ZVERTP_L(JOBS,JBODY)= ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_2_AT_BODY)

    ! Do not consider obs with bad or mising pressures
    IF( ZVERTP(JOBS,JBODY) == RMDI .OR. ZVERTP(JOBS,JBODY) <= 0) IVNMRQ(JOBS,JBODY) = 0
    IF( (ZVERTP_L(JOBS,JBODY) == RMDI .OR. ZVERTP_L(JOBS,JBODY) <= 0) .AND. LL_ISAC .AND.&
      & ANY(IVNMRQ(JOBS,JBODY)==(/VARNO%CHEM1,VARNO%CHEM2,VARNO%CHEM3,VARNO%CHEM4,&
        & VARNO%CHEM5,VARNO%GHG1,VARNO%GHG2/) )) IVNMRQ(JOBS,JBODY) = 0

  ENDDO 
ENDDO 

DO JVNM=1,NVNUMAX

  CALL MAP_VARNO_TO_NVAR(JVNM,CLV,IVARL)
  CALL OBSOP_VARNO_SUBSET(IVNMRQ,YDGP5%NDLEN,KDBDY,JVNM,ICOUNT,IMXCOUNT,IPNLV)
  IF(IMXCOUNT == 0) CYCLE 

  ! For this varno, contracted lists of vertical positions and observation output "PP"
  IDF=2
  ALLOCATE(ZXPP(YDGP5%NDLEN,IMXCOUNT,IDF))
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
      ENDIF
    ENDDO
  ENDDO

  ! Aerosol optical depth 
  IF(JVNM==VARNO%AEROD) THEN

    IF(L_AOD_DUALCV_OP) THEN
      CALL AOD_DUALCV_OP(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5%QF(:,:,IH), YDGP5%TF(:,:,IH),&
        & YDGP5%PRESH(:,:,IH), YDGP5%PRESF(:,:,IH), YLGEMSPROF5, ZXPP)
    ELSE
      CALL AOD_OP(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5%QF(:,:,IH), YDGP5%TF(:,:,IH), YDGP5%PRESH(:,:,IH),&
        & YDGP5%PRESF(:,:,IH), YLGEMSPROF5, ZXPP)
    ENDIF 

  ! Cloud optical depth
  ELSEIF(JVNM==VARNO%COD) THEN

    ALLOCATE(ZTAUC(YDGP5%NDLEN,YDGP5%NFLEVG))
    CALL COD_OP(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5%QF(:,:,IH), YDGP5%TF(:,:,IH),&
      & YDGP5%PRESH(:,:,IH), YDGP5%PRESF(:,:,IH), YDGP5%LS(:,IH), YDGP5%CLWF(:,:,IH),YDGP5%CIWF(:,:,IH),ZXPP,ZTAUC)
    DEALLOCATE(ZTAUC)

  ! Aerosol reflectance
  ! Aerosol optical depth (multi-channel)
  ELSEIF(JVNM==VARNO%RFLTNC .OR. JVNM==VARNO%OD) THEN
    ZXPP=0.0_JPRB

  ! Ratio fine mode to total aerosol optical depth at 0.55 microns
  ELSEIF(JVNM==VARNO%RAO) THEN

    CALL RAO_OP(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5%QF(:,:,IH),YDGP5%TF(:,:,IH),&
      & YDGP5%PRESH(:,:,IH), YDGP5%PRESF(:,:,IH), YLGEMSPROF5, ZXPP)

  ! Aerosol lidar backscattering
  ELSEIF(JVNM==VARNO%LIBKSC) THEN 
 
    ! BEN - For now it only works with SINGLE AEROSOL CV abort if otherwise
    IF(L_AOD_DUALCV_OP) THEN

      WRITE(NULERR,*)'HOP: L_AOD_DUALCV_OP=',L_AOD_DUALCV_OP
      CALL ABOR1('HOP: Lidar backscattering operator (LBS) only works when L_AOD_DUALCV_OP==F!!!!')

    ENDIF

    ! BEN - Check that KDBDY is not greater than YREAERLID%NAELID
    IF(KDBDY > YREAERLID%NAELID) THEN
      WRITE(NULOUT,*) 'HOP: KDBDY = ', KDBDY, ' YREAERLID%NAELID = ', YREAERLID%NAELID
      CALL ABOR1('HOP: KDBDY > YREAERLID%NAELID')
    ENDIF

    ! AJGDB tidying obsop in preparation for pushing this to subroutines
    ZLIDPRES(:,1:KDBDY)=RMDI

    DO JBODY=1,KDBDY
      DO JOBS = 1,YDGP5%NDLEN
        IF(JBODY > ROBODY%MLNKH2B(JOBS+1)-ROBODY%MLNKH2B(JOBS)) CYCLE 
        IBODY = ROBODY%MLNKH2B(JOBS)+(JBODY-1)

        ! BEN - Aerosol lidar backscattering (LBS, VARNO%LIBKSC, varno = 222)
        IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%LIBKSC ) ZLIDPRES(JOBS,JBODY)&
 &  = ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)

      ENDDO 
    ENDDO 

    DO JOBS=1,YDGP5%NDLEN  ! Loop over horizontal points

      ! Only use levels with no missing data
      IMXCNTLID=ICOUNT(JOBS)

      ICNTXLID(1) = ICOUNT(JOBS)

      ALLOCATE(ZPRESLID(IMXCNTLID))
      ZPRESLID(1:IMXCNTLID)= ZLIDPRES(JOBS,1:IMXCNTLID)

      ! BEN - interpolate model inputs to the lidar pressure levels (height to pressure conversion in hretr.F90)
      ! Interpolate Geopotential
      IDFS=2
      ALLOCATE(ZGAUX(1,IMXCNTLID,IDFS))
      ALLOCATE(ZGEOPLID5(1,IMXCNTLID))

      CALL PPOBSA(1,1,IMXCNTLID,'Z',KOBSTYPE,ICNTXLID,&
        & YDGP5%NFLEVG,YDGP5%NPPM,&
        & ZPRESLID,YDGP5%OROG(JOBS:JOBS,IH),&
        & YDGP5%PRESH(JOBS,:,IH),YDGP5%PRESF(JOBS,:,IH),YDGP5%PXP(JOBS,:,:,IH),YDGP5%PXPD(JOBS,:,:,IH),&
        & YDGP5%UF(JOBS,:,IH),YDGP5%VF(JOBS,:,IH),YDGP5%TF(JOBS,:,IH),YDGP5%QF(JOBS,:,IH),YDGP5%O3F(JOBS,:,IH),&
        & YDGP5%CLWF(JOBS,:,IH),YDGP5%CIWF(JOBS,:,IH),YDGP5%CCF(JOBS,:,IH),YDGP5%TSTAR(JOBS:JOBS,IH),YDGP5%T0(JOBS:JOBS,IH),&
        & YDGP5%PXYB(JOBS,:,YYTXYB%M_LNPR,IH),YDGP5%PXYB(JOBS,:,YYTXYB%M_ALPH,IH),&
        & IDFS,ZGAUX)

      ! Save geopotential to lidar-specific geopotential array
      ZGEOPLID5(:,:) = ZGAUX(:,:,1)

      DEALLOCATE(ZGAUX)

      IDFS=6
      ALLOCATE(ZTQOPP5(1,IMXCNTLID,IDFS))
      ALLOCATE(ZCO2LID5(1,IMXCNTLID))
      ALLOCATE(ZNO2LID5(1,IMXCNTLID))
      ALLOCATE(ZLISIS5(1,YREAERLID%NWLID,0:IMXCNTLID))
      ALLOCATE(ZLISIT5(1,YREAERLID%NWLID,0:IMXCNTLID))

      ! Interpolate TPQ and GEMS profiles
      CALL PPOBSA(1,1,IMXCNTLID,'TV1',KOBSTYPE,ICNTXLID,&
        & YDGP5%NFLEVG,YDGP5%NPPM,&
        & ZPRESLID,YDGP5%OROG(JOBS:JOBS,IH),&
        & YDGP5%PRESH(JOBS,:,IH),YDGP5%PRESF(JOBS,:,IH),YDGP5%PXP(JOBS,:,:,IH),YDGP5%PXPD(JOBS,:,:,IH),&
        & YDGP5%UF(JOBS,:,IH),YDGP5%VF(JOBS,:,IH),YDGP5%TF(JOBS,:,IH),YDGP5%QF(JOBS,:,IH),YDGP5%O3F(JOBS,:,IH),&
        & YDGP5%CLWF(JOBS,:,IH),YDGP5%CIWF(JOBS,:,IH),YDGP5%CCF(JOBS,:,IH),YDGP5%TSTAR(JOBS:JOBS,IH),YDGP5%T0(JOBS:JOBS,IH),&
        & YDGP5%PXYB(JOBS,:,YYTXYB%M_LNPR,IH),YDGP5%PXYB(JOBS,:,YYTXYB%M_ALPH,IH),&
        & IDFS,ZTQOPP5,YDGEMSPROF5=YLGEMSPROF5(JOBS,:))

      ZNO2LID5(1,:) = 0.0_JPRB
      ! Fixed value for CO2
      ZCO2LID5(1,:) = 378.0_JPRB * 1.E-06 ! in kg/kg

      ! BEN - now call the lidar operator
      CALL AER_LIDSIMOP ( 1, 1, IMXCNTLID, IDFS, ZPRESLID,&
                      & ZCO2LID5, ZNO2LID5, ZGEOPLID5, ZTQOPP5  ,YLGEMSPROF5(JOBS,:),&
                      & ZLISIS5, ZLISIT5)

      ! BEN - For now, this is fixed, but this information will have to come from ODB
      LLIDSAT=.TRUE. ! true if lidar data are from satellite, false if from ground-based stations

      ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
      ! PHOFX in the lower-level obsop, not ZXPP.
      DO JNLV=1,IMXCOUNT
        IF(JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        IF(LLIDSAT) THEN
          ! 2 corresponds to 532 nm - again this info will have to come from ODB
          PHOFX(JOBS,IBDY)=ZLISIT5(1,2,JNLV)
        ELSE
          PHOFX(JOBS,IBDY)=ZLISIS5(1,2,JNLV)      
        ENDIF
      ENDDO

      DEALLOCATE(ZTQOPP5,ZCO2LID5,ZNO2LID5)
      DEALLOCATE(ZGEOPLID5)
      DEALLOCATE(ZLISIS5,ZLISIT5)
      DEALLOCATE(ZPRESLID)

    ENDDO 

  ELSEIF(ANY(JVNM==(/VARNO%CHEM1,VARNO%CHEM2,VARNO%CHEM3,VARNO%CHEM4,VARNO%CHEM5,VARNO%GHG1,VARNO%GHG2/))) THEN

    ! Identify and deal with layer quantities
    ! AJGDB extracted from hvnmtlt.F90; may need tidying later:
    LL_LAYER = ( (.NOT.LL_AK) .AND. (.NOT.LL_ISAC) .AND. (&
                 &  (JVNM == VARNO%CHEM1) .OR. (JVNM == VARNO%CHEM2) .OR. (&
                 &  JVNM == VARNO%CHEM3) .OR. (JVNM == VARNO%CHEM4) .OR. (&
                 & JVNM == VARNO%CHEM5) ))
    IF(LL_LAYER) THEN
      ZLAYL(1:2)=(/-1.0_JPRB,1.0_JPRB/)
    ENDIF

    ! AJGDB sensor determination need only be done once per set of observations (not once
    ! per varno) once this is pushed to subroutine
    LL_GOSAT=.FALSE.
    LL_OCO2=.FALSE.
    LL_MOPITT=.FALSE.

    ALLOCATE(IO3SENSOR(YDGP5%NDLEN))
    DO JOBS = 1,YDGP5%NDLEN
      IO3SENSOR(JOBS)= ROBHDR%DATA(JOBS,ROBHDR%SENSOR_AT_HDR)

      ! only MOPITT data should be in this set sorted by ecset.F90
      IF (.NOT.LL_MOPITT .AND. (IO3SENSOR(JOBS)==NSENSOR_MOPITT)) LL_MOPITT=.TRUE.
      ! only ACOS GOSAT data should be in this set sorted by ecset.F90
      IF (.NOT.LL_OCO2 .AND. (IO3SENSOR(JOBS)==MSENSOR_OCO2)) LL_OCO2=.TRUE.
      IF (.NOT.LL_GOSAT .AND. (IO3SENSOR(JOBS)==MSENSOR_GOSAT)) LL_GOSAT=.TRUE.

    ENDDO
    DEALLOCATE(IO3SENSOR)

    ! AJGDB collecting MACC/REO3 code in one place, before pushing it to subroutine
    IF( .NOT. ALLOCATED(ZPRES_AK) ) THEN

      ! Preparations that are only done once, bearing in mind there may be mutiple varnos
      ! in a set of observations
      ALLOCATE(ZPRES_AK(YDGP5%NDLEN,KDBDY,JPMX_AK),&
            & ZWEIGHT_AK(YDGP5%NDLEN,KDBDY,JPMX_AK),&
            & ZPRIOR_AK(YDGP5%NDLEN,KDBDY,JPMX_AK),&
            & INAK(YDGP5%NDLEN,KDBDY))
      INAK(:,1:KDBDY)=0
      ZPRES_AK(:,1:KDBDY,1:JPMX_AK)=RMDI
      ZWEIGHT_AK(:,1:KDBDY,1:JPMX_AK)=0.0_JPRB
      ZPRIOR_AK(:,1:KDBDY,1:JPMX_AK)=0.0_JPRB
      IF (LL_GOSAT .AND. L_ACOS_CO2) THEN 
        ALLOCATE(ZPRIOR_TC(YDGP5%NDLEN,KDBDY))
        ZPRIOR_TC(:,1:KDBDY)=0.0_JPRB
      ENDIF
      IF (LL_OCO2 .AND. LDFINAL) THEN
        ALLOCATE(ZDIF_SP(YDGP5%NDLEN,KDBDY))
        ZDIF_SP(:,1:KDBDY)=0.0_JPRB
      ENDIF

      DO JBODY=1,KDBDY
        DO JOBS = 1,YDGP5%NDLEN
          IF(JBODY > ROBODY%MLNKH2B(JOBS+1)-ROBODY%MLNKH2B(JOBS)) CYCLE 
          IBODY = ROBODY%MLNKH2B(JOBS)+(JBODY-1)

          LLREO3_AK = (SATHDR%DATA(JOBS, SATHDR%RETRTYPE_AT_HDR) == 1)
          IF (LLREO3_AK) THEN
            INAK(JOBS,JBODY)  = SATBODY%DATA(IBODY,SATBODY%NAK_AT_RESAT_AVERAGING_KERNEL)
            IF(INAK(JOBS,JBODY) > 0 .AND. ABS(INAK(JOBS,JBODY)) < 1000) THEN
              IF (.NOT.LL_AK) LL_AK=.TRUE.
              ZPRES_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  =&
              & SATBODY%DATA(IBODY,SATBODY%PAK_AT_RESAT_AVERAGING_KERNEL(1:INAK(JOBS,JBODY)))
              ZWEIGHT_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  =&
              & SATBODY%DATA(IBODY,SATBODY%WAK_AT_RESAT_AVERAGING_KERNEL(1:INAK(JOBS,JBODY)))
              ZPRIOR_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  =&
              & SATBODY%DATA(IBODY,SATBODY%APAK_AT_RESAT_AVERAGING_KERNEL(1:INAK(JOBS,JBODY)))
              IF (LENKF .AND. LDSCREEN) THEN
                ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY) = ZPRES_AK(JOBS,JBODY,(INAK(JOBS,JBODY)+1)/2)
                WRITE(NULOUT,*) 'O3 PRES RE-ASS ',ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY),&
                & INAK(JOBS,JBODY),ZPRES_AK(JOBS,JBODY,1),&
                & ZPRES_AK(JOBS,JBODY,INAK(JOBS,JBODY))
              ENDIF
            ENDIF
            IF (LL_GOSAT .AND.  L_ACOS_CO2) THEN
              IF (SATBODY%DATA(IBODY,SATBODY%OBS_AK_ERROR_AT_ERRSTAT) /= RMDI)&
                & ZPRIOR_TC(JOBS,JBODY)  =&
                & SATBODY%DATA(IBODY,SATBODY%OBS_AK_ERROR_AT_ERRSTAT)
            ENDIF
            IF (LL_OCO2 .AND. LDFINAL) THEN
              ZDIF_SP(JOBS,JBODY)=SATHDR%DATA(JOBS,SATHDR%CLOUD_TOP_PRESS_AT_RESAT)
            ENDIF
          ENDIF

        ENDDO 
      ENDDO 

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

    !*           4.5.11  Greenhouse gases (GHG) operator
    IF(JVNM==VARNO%GHG1 .OR. JVNM==VARNO%GHG2) THEN

      !*          4.5.11b GEMS operators using averaging kernels
      IF (LL_AK) THEN

        IF (LL_GOSAT .AND. (JVNM==VARNO%GHG1) .AND. L_ACOS_CO2) THEN
          CALL ACOS_AK_OP(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,ICOUNT,&
          & IAK,ZWAK,ZAPAK,ZAPTC,ZPAK,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),&
          & YLGEMSPROF5,IDF,ZXPP)
        ELSEIF (LL_OCO2 .AND. LDFINAL) THEN
          CALL GHG_AK_OP(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,ICOUNT,&
          & IAK,ZWAK,ZAPAK,ZPAK,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),&
          & YLGEMSPROF5,IDF,ZXPP,ZDIF_SP)
          SATHDR%DATA(:,SATHDR%CLOUD_TOP_PRESS_AT_RESAT)=ZDIF_SP(:,1)
        ELSE
          CALL GHG_AK_OP(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,ICOUNT,&
          & IAK,ZWAK,ZAPAK,ZPAK,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),&
          & YLGEMSPROF5,IDF,ZXPP)
        ENDIF

        !*          4.5.11c GHG operators without averaging kernels
      ELSE

        !*          Mean Total Column CO2 Mixing Ratio
        ALLOCATE(ZSOLEL(YDGP5%NDLEN)) ! AJGDB can become an automatic array when this is pushed to subroutine
        IF(JVNM==VARNO%GHG1) THEN

            ZSOLEL(:)  = SATHDR%DATA(:,SATHDR%SOLAR_ELEVATION_AT_RESAT)
            CALL CO2_TCMR(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,ICOUNT,YDGP5%PRESH(:,:,IH), YDGP5%PRESF(:,:,IH),&
 &  ZSOLEL, YLGEMSPROF5, ZXPP)

        ENDIF

        !*          Mean Total Column CH4 Mixing Ratio
        IF(JVNM==VARNO%GHG2) THEN

          ALLOCATE(ZCH4COR(YDGP5%NDLEN,IMXCOUNT)) ! AJGDB can become an automatic array when this is pushed to subroutine

          ZSOLEL(:)  = SATHDR%DATA(:,SATHDR%SOLAR_ELEVATION_AT_RESAT)
          CALL CH4_TCMR(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,ICOUNT,YDGP5%PRESH(:,:,IH), YDGP5%PRESF(:,:,IH),&
 &  ZSOLEL, YLGEMSPROF5, ZXPP, ZCH4COR)
          SATHDR%DATA(:,SATHDR%METHANE_CORRECTION_AT_RESAT) = ZCH4COR(:,1)

          DEALLOCATE(ZCH4COR)

        ENDIF
        DEALLOCATE(ZSOLEL)

      ENDIF

      !*           4.5.12  CHEM operator
    ELSEIF(JVNM==VARNO%CHEM1 .OR. JVNM==VARNO%CHEM2 .OR. JVNM==VARNO%CHEM3 .OR. JVNM==VARNO%CHEM4 .OR. JVNM==VARNO%CHEM5) THEN

      IF (LL_ISAC) THEN

        !*          4.5.12b CHEM mixing ratio
        CALL ISAC_GRG(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,ICOUNT,&
              & ZVPOBS,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),&
              & YLGEMSPROF5,IDF,ZXPP)

      ELSE

        !*          4.5.12c CHEM columns
        IF (LL_AK) THEN

          !*          4.5.12c1 GEMS operators using averaging kernels
          IF(LL_MOPITT) THEN
            CALL MOPITT_AK_OP(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,ICOUNT,&
              & IAK,ZWAK,ZAPAK,ZPAK,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),&
              & YLGEMSPROF5,IDF,ZXPP)
          ELSE
            CALL GRG_AK_OP(YDDIMV,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,ICOUNT,&
              & IAK,ZWAK,ZAPAK,ZPAK,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),&
              & YLGEMSPROF5,IDF,ZXPP)
          ENDIF

        ELSE

          !*          4.5.12c2 CHEM operators without averaging kernels
          CALL PPOBSA(YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,KOBSTYPE,ICOUNT,&
              & YDGP5%NFLEVG,YDGP5%NPPM,&
              & ZVPOBS,&
              & YDGP5%OROG(:,IH),YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5%UF(:,:,IH),&
              & YDGP5%VF(:,:,IH),YDGP5%TF(:,:,IH),YDGP5%QF(:,:,IH),YDGP5%O3F(:,:,IH),&
              & YDGP5%CLWF(:,:,IH),YDGP5%CIWF(:,:,IH),YDGP5%CCF(:,:,IH),YDGP5%TSTAR(:,IH),YDGP5%T0(:,IH),&
              & YDGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YDGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
              & IDF,ZXPP,&
              & YDGEMSPROF5=YLGEMSPROF5)

          IF(LL_LAYER) THEN
            CALL PPOBSA(YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,KOBSTYPE,ICOUNT,&
                & YDGP5%NFLEVG,YDGP5%NPPM,&
                & ZVPOBS_L,YDGP5%OROG(:,IH),&
                & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXP(:,:,:,IH),YDGP5%PXPD(:,:,:,IH),YDGP5%UF(:,:,IH),YDGP5%VF(:,:,IH),&
                & YDGP5%TF(:,:,IH),YDGP5%QF(:,:,IH),YDGP5%O3F(:,:,IH),&
                & YDGP5%CLWF(:,:,IH),YDGP5%CIWF(:,:,IH),YDGP5%CCF(:,:,IH),YDGP5%TSTAR(:,IH),YDGP5%T0(:,IH),&
                & YDGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YDGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
                & IDF-1,ZXPP(1,1,2),YDGEMSPROF5=YLGEMSPROF5)
          ENDIF
    
        ENDIF
      ENDIF
    ENDIF

    DEALLOCATE(IAK,ZPAK,ZWAK,ZAPAK)
    IF (LL_GOSAT .AND. L_ACOS_CO2) DEALLOCATE(ZAPTC)
    IF (LL_OCO2 .AND.  LDFINAL) DEALLOCATE(ZDIF_SP)

  ENDIF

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

ENDDO

CALL GEMS_PROFS_DEALLOC(YLGEMSPROF5)

IF(ALLOCATED(ZPRES_AK))   DEALLOCATE(ZPRES_AK)
IF(ALLOCATED(ZWEIGHT_AK)) DEALLOCATE(ZWEIGHT_AK)
IF(ALLOCATED(ZPRIOR_AK))  DEALLOCATE(ZPRIOR_AK)
IF(ALLOCATED(INAK))       DEALLOCATE(INAK)
IF(ALLOCATED(ZPRIOR_TC))  DEALLOCATE(ZPRIOR_TC)

IF (LHOOK) CALL DR_HOOK('OBSOP_COMPOSITION',1,ZHOOK_HANDLE)


END SUBROUTINE OBSOP_COMPOSITION
