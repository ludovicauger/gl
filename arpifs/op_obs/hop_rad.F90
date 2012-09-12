SUBROUTINE HOP_RAD(KDLEN,KDBDY,KSET,YDGOM)

!**** *HOP_RAD* - Observation Operator for Radiance Observations only

!     A.FOUILLOUX & D.SALMOND        ECMWF          10/01/2011

!**   INTERFACE
!     ---------
!        *CALL* *HOP_RAD(KDLEN,KDBDY,KSET)*
!     WHERE KDLEN = First dimension: Max number of observations, this set
!           KDBDY = Second dimension: Max number of bodies, this set
!           KSET  = Number (numero) of the obs set to be treated (INPUT)
!                   task (INPUT/OUTPUT).
!     HOP_RAD is called from TASKOB

!**   EXTERNALS
!     ---------
!        PREINT  - Prepare interpolation
!        PREINTR - Prepare interpolation, radiances
!        QNEGLIM - Ensure positive humidity
!        PPOBSA  - Equivalents of observed values
!        HRADP   - Radiance preparations
!        HRADP_ML - Radiance preparations (for RTTOV-based interpolation)
!        RADTR   - Interface to radiative transfer code.
!        RADTR_ML - Interface to radiative transfer code (RT on model levels)
!        HDEPART - Obs. departures, vectorized version
!        HJO     - Cost function calculation, with VarQC

!**   MODIFICATIONS
!     -------------
!  J. Hague: 21-Mar-2011 YDGOM Derived type added
!  A. Geer   17-Jun-2011 Clean gom/gom5 usage
!  N. Bormann  20-Jul-2011: Update IFS/RTTOV interface
!  A. Geer   26-Mar-2012 GOM modernisation
!     -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARCMA   , ONLY : JPMXFCDIAG
USE YOMDIM   , ONLY : NFLEVG   ,NPPM
USE YOMDIMO  , ONLY : NPNAV
USE YOMVAR   , ONLY : NUPTRA   ,LVARBC, LTSCV, LMONITOR_OBSTATFC, NUPTRA_RANGE
USE VARBC_SETUP,ONLY : YVARBC, NHSTBINS
USE VARBC_EVAL, ONLY : VARBC_BIAS, VARBC_HIST
USE VARBC_PRED, ONLY : JPMXNPRED, VARBC_PRED_RAD
USE YOMCMA   , ONLY : NRESUPD
USE YOMCT0   , ONLY : LSCREEN  ,LIFSTRAJ
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MTSLSET
USE YOMCOSJO , ONLY : NPRTBINS, NVAR_RAD
USE YOMCOCTP , ONLY : NGTHRB
USE YOMLUN   , ONLY : NULERR
USE YOMANCS  , ONLY : RMDI     ,RDEGREES
USE YOMSATS  , ONLY : RADPRE, SATGRP_TABLE, MSENSOR_AIRS, MXSENSOR, MSENSOR_IASI
USE SATS_MIX , ONLY : LRTTOV_INTERPOL, NLSAT, LCO2_DIAG_AIRS, LCO2_DIAG_IASI
USE YOMCMBDY , ONLY : NCMDACBP ,NCMDACOC
USE YOMDB
USE ENKF_MIX , ONLY : LENKF
USE YOMGRIB  , ONLY : NENSFNB
USE TESTVAR_MIX  , ONLY : LTWINEXP
USE YOMTS    , ONLY : TSCVX5
USE YOMMKODB , ONLY : NTBMAR, NTFMAR
USE GOM_MOD   , ONLY : TYPE_GOM

!     -------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET
TYPE(TYPE_GOM), INTENT(IN) :: YDGOM

!     -------------------------------------------------------------------------

!   ZPRESH5,ZPRESF5 :   Half/Full level pressure values at obs points
!   ZGEOPH5,ZGEOPF5 :   Half/Full level geopotential values at obs points
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG) :: ZPRESH5,ZGEOPH5
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG)   :: ZPRESF5,ZGEOPF5

!   ZPXP5,ZPXPD5 :   Intermediate variables (see PPINIT)
!   ZPXZ5,ZPXZD5 :   Intermediate variables (see PPINITZ)
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG,NPPM) ::ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5

!   ZALPH5  :   Coefficients of the hydrostatics (see GPXYB)
!   ZLNPR5  :   LOG. of the ratio of pressure (see GPXYB)
!   ZDELP5  :   Pressure diff. across layers (see GPXYB)
!   ZRDELP5 :   Inverse of the above
!   ZRTGR5  :   For press. grad. term and ene. conv. (see GPXYB) -
!   ZRPRE5  :   Inverse of pressure
!   ZRPP5   :   Inverse of P(j)*P(j+1)
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) ::&
 & ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5  

!   ZT05    :   Surface temperature (see CTSTAR)
!   ZTSTAR5 :   Surface temperature (see CTSTAR)
!   ZTS5    :   Model's surface temperature.
!   ZOROG5  :   Model orography at obs points
!   ZLS5    :   Land/sea
!   ZCI5    :   Sea-ice fraction
!   ZAL5    :   Albedo
!   ZU10N5  :   U-comp 10m neutral wind
!   ZV10N5  :   V-comp 10m neutral wind
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZT05,ZTSTAR5,ZTS5,ZOROG5,ZLS5,ZCI5,&
 &                                   ZAL5,ZU10N5,ZV10N5

!   Model surface fields, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZWS5,ZSN5,ZZ0SCAT

!   ZOROGOB :   Elevation*RG of observation
!   ZNVANG,ZZEANG,ZAZIANG :   Nadir viewing, zenith and azimuth angle
!   ZSOLZENANG,ZSOLAZIANG : Solar zenith and azimuth angle
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZOROGOB
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZNVANG,ZZEANG, ZAZIANG
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZSOLZENANG,ZSOLAZIANG,ZSOLHOUR

!   Model U/V/T/Q/O3/CLW/CIW/CC/CRW/CSW/CGW at observation points, model levels
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG) ::&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,ZCSWF5,ZCRWF5,ZCGWF5

!   Cp  R and  Kappa, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) :: ZCP5,ZRF5,ZKAP5

!   ZVERTP  : Vertical position of obs datum (Pressure/Height/Channel)
!   ZHOFX   : Observation equivalents, H(x)
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZVERTP,ZHOFX
INTEGER(KIND=JPIM), DIMENSION(KDLEN)    :: I_MLNKH2B_SAV

!   IVNM    : Variable number from observation array
!   IVAR    : Variable number from NVAR table
INTEGER(KIND=JPIM), DIMENSION(KDLEN,KDBDY) :: IVNMRQ,IVAR

!   ICDTYP  :  Observation code type from observation array
!   ICMBDY  :  Number of data entries in each report in this KSET
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICDTYP,ICMBDY,ICOUNTX,INDXTIME

!   IXVARBC  :  VarBC group index for bias correction
INTEGER(KIND=JPIM), ALLOCATABLE :: IXVARBC(:,:)
REAL(KIND=JPRB), DIMENSION(NHSTBINS) :: ZWPD_MODE

! For ozone bias correction
INTEGER(KIND=JPIM) :: IOBDATE, IOBTIME, ISCAN

!   ZXPP    : Post-processed values, i.e. outputs from obs operators.
!   ZXPRED  : Bias predictor values
!   ZXPPB   : Bias estimates for post-processed values
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP(:,:,:),ZXPPB(:,:,:),ZXPRED(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPPC(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAUC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZEM5(:,:),ZPS5(:),ZT2M5(:),ZQ2M5(:),ZCTOP5(:),ZCAMT5(:), &
 & ZTQOPP5(:,:,:),ZPRES(:,:),ZTS5_REF(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTBTOT(:,:)  ! Model total brightness temps
REAL(KIND=JPRB), ALLOCATABLE :: ZOMF(:,:), ZBIAS_WK(:,:)
!   ZORDIF  : Difference (orography model) minus (orography observation)
REAL(KIND=JPRB), ALLOCATABLE :: ZORDIF(:)

!   ZW   : Weights used for mean layer winds
!   ZTAU : Transmittances on RTTOV pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: ztau(:,:,:),ZRADCLDLEV(:,:,:)

CHARACTER (LEN = 50)::  CL_HPRIOR_RETRIEVAL, CL_OBSTATFC
INTEGER(KIND=JPIM) :: ILEN,IOBSTYPE,ICDTYP_TOVS,IGRP,IMXBDY,&
 & IIVNM,IBODY,INFO(1),IRET,IDF,IDFS,ICOEF,IDSTA_ACTIVE,ISENSOR,ITSLOT,itime,ITOV
INTEGER(KIND=JPIM) :: JOBS,JBODY,JVNM,JLEV
REAL(KIND=JPRB) :: Z500HPA
REAL(KIND=JPRB) :: ZTIME,ZLEFTTM,ZRIGHTM
LOGICAL :: LLRAD1C,LL_MODE
REAL(KIND=JPRB) :: ZINFO(1)

! For radiances
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZLAT,ZLON

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: jt
INTEGER(KIND=JPIM) :: ix, ib, ibin_max, imax_loc, ihist_sum, imax_dist
INTEGER(KIND=JPIM) :: JHIST, I_nhist_avg_r, I_nhist_avg_l, ibinx, ibd, ICC
REAL(KIND=JPRB)    :: zwpd

!     -------------------------------------------------------------------------

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "append_num.h"
#include "abortdb.h"
END INTERFACE

#include "abor1.intfb.h"
#include "hdepart.intfb.h"
#include "hjo.intfb.h"
#include "hradp.intfb.h"
#include "hradp_ml.intfb.h"
#include "ppobsa.intfb.h"
#include "preint.intfb.h"
#include "preintr.intfb.h"
#include "qneglim.intfb.h"
#include "radtr.intfb.h"
#include "radtr_ml.intfb.h"
#include "timdif.intfb.h"
#include "openmp_obs.h"

!     -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HOP_RAD',0,ZHOOK_HANDLE)
!     -------------------------------------------------------------------------

!*       1.       Introduction
!                 ------------


!*          1.1   Set length (=number of observations)

ICC=0
ILEN   = MLNSET(KSET)
ITSLOT = MTSLSET(KSET)
IF(ILEN > KDLEN) THEN
  WRITE(NULERR,*) 'HOP_RAD:ILEN > KDLEN ',ILEN,KDLEN,KSET
  CALL ABOR1('HOP_RAD:INCONSISTENCY 1')
ENDIF

!      -------------------------------------------------

!*          1.2   Observation type and code type for TOVS data

IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP =MOD(MTYPOB(KSET)/100,100)
LL_MODE = .FALSE.
ICDTYP_TOVS=SATGRP_TABLE(IGRP)%codetype
ISENSOR=SATGRP_TABLE(IGRP)%sensor

IF (ISENSOR < 0 .OR. ISENSOR > MXSENSOR) THEN
  WRITE(NULERR,*)'*** ERROR IN HOP_RAD: ISENSOR=',ISENSOR,&
   & ' OUT OF RANGE FOR KSET,IOBSTYPE,IGRP,ITSLOT=',&
   & KSET,IOBSTYPE,IGRP,ITSLOT
  CALL ABORTDB('HOP_RAD', 'ISENSOR OUT OF RANGE', ISENSOR)
ENDIF

!*          1.3   Initialize ODB

CALL GETDB('HOP_RAD', NUPTRA, IRET, INFO, 0, ZINFO, 0, &
   & KSET, ITSLOT, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR)

SATHDR => ROBHDR


IF (IRET /= ILEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',ILEN,', but got =',IRET
  CALL ABORTDB('HOP_RAD', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!*          1.4   Other

Z500HPA=50000._JPRB
ZZ0SCAT(1:ILEN)=0.0_JPRB

!*          1.5   Switches

!*          1.5.2 Types of TOVS/RAD1C and SSMI/METEOSAT processing
!                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
!                 METEOSAT and SSMI radiances are LLRAD1C

LLRAD1C  = ICDTYP_TOVS == NGTHRB

!     ------------------------------------------------------------------
!*       2.       Interpolation preparation
!                 -------------------------

  ! standard vertical profile routine

  CALL PREINT(KDLEN,1,ILEN,KSET,ZOROG5,&
   & ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
   & ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,&
   & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
   & ZCSWF5,ZCRWF5,ZCGWF5,&
   & ZTSTAR5,ZT05,&
   & ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,&
   & ZRPRE5,ZRPP5,YDGOM,PAL=ZAL5)

!       fill in the TSCVX5 arrays (contains the TS at observation points)
IF (.NOT.LSCREEN) THEN
  IF (LTSCV) THEN
    DO JOBS = 1,ILEN
      ITOV  = ROBHDR(JOBS,MDB_MAPTOVSCV_AT_INDEX)
      TSCVX5(ITOV)= ZTS5(JOBS)
    ENDDO
  ENDIF
ENDIF

!*          2.3   Radiance, and make q positive.

CALL PREINTR(KDLEN,1,ILEN,KSET,ZLS5,ZCI5,ZAL5,ZTS5,ZWS5,ZSN5,ZU10N5,ZV10N5,YDGOM)
CALL QNEGLIM(ZQF5(1,1),1,KDLEN,1,NFLEVG,1,ILEN,1,NFLEVG)

!     ------------------------------------------------------------------
!*       3.       Look in CMA to see what data is there
!                 -------------------------------------

!*          3.1   Find out number of bodies (ICMBDY)
!                 code-type (ICDTYP), 
!                 obs orography (ZOROGOB) from obs array.

ZLEFTTM = REAL(NTBMAR,JPRB)
ZRIGHTM = REAL(NTFMAR,JPRB)

DO JOBS = 1,ILEN
  ICMBDY(JOBS)=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
  ICDTYP(JOBS)=ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)
  ZOROGOB(JOBS) = RMDI
ENDDO
IMXBDY=MAXVAL(ICMBDY(1:ILEN))

IF(IMXBDY > KDBDY) THEN
  WRITE(NULERR,*) 'HOP_RAD:IMXBDY > KDBDY',IMXBDY,KDBDY,KSET
  CALL ABOR1('HOP_RAD:INCONSISTENCY 2')
ENDIF

!*          3.2   Extract vertical positions i.e. pressure/height/channel
!                 (ZVERTP) and variable numbers (IVNMRQ). These will
!                 constitude the 'request' for PP-calculations, later.
!                 For reo3 data type extract averaging kernels, which will
!                 be used in the observation operator

IVNMRQ(1:ILEN,1:IMXBDY)=0
ZVERTP(1:ILEN,1:IMXBDY)=Z500HPA

BODY_LOOP: DO JBODY=1,IMXBDY
  CMA_LOOP: DO JOBS = 1,ILEN
    IF(JBODY > ICMBDY(JOBS)) CYCLE CMA_LOOP
    IBODY = MLNKH2B(JOBS)+(JBODY-1)

    IVNMRQ(JOBS,JBODY) = ROBODY(IBODY,MDBVNM)
    ZVERTP(JOBS,JBODY)  = ROBODY(IBODY,MDBPPP)

  ENDDO CMA_LOOP
ENDDO BODY_LOOP

!     ------------------------------------------------------------------
!*       4.       Postprocessing of the model variables to
!                 obtain the equivalent of observed quantities
!                 --------------------------------------------

!*          4.0   Preset to missing

ZHOFX(1:ILEN,:)=RMDI
IVAR(1:ILEN,:) =NVAR_RAD

!*          4.1   Loop variables, skip empty ones

JVNM=50
IF (IMXBDY /= 0 ) THEN

  !*          4.5   Now that we know the number of data, of this variable,
  !                 allocate the array to hold PP-values (ZXPP) and
  !                 contracted lists of vertical positions (ZVPOBS, ZVPOBS_L)
  !                 TOVS may need emissivities (ZEM5) from the obs array.

  IDF=2
  ! adding allocation for statistic inversion of reflectivity
  ALLOCATE(ZXPP(KDLEN,IMXBDY,IDF))
  ALLOCATE(ZORDIF(KDLEN))
  ALLOCATE(ZTAUC(KDLEN,NFLEVG))
    ALLOCATE(ZEM5(KDLEN,IMXBDY))
    ZEM5(1:ILEN,:)=1.0_JPRB

    DO JBODY=1,IMXBDY
      DO JOBS = 1, ILEN
        IF( JBODY <= ICMBDY(JOBS) )THEN
          IBODY= MLNKH2B(JOBS) + (JBODY -1)
          ZEM5(JOBS,JBODY)=ROBODY(IBODY,MDBPER)
          !* to avoid mismatch between preset emissivities and land/sea flag
          IF( ZEM5(JOBS,JBODY) >  1.00_JPRB .AND. &
           &  ZLS5(JOBS)      >= 0.01_JPRB         )THEN
            ZEM5(JOBS,JBODY)  =   1.00_JPRB
          ENDIF
        ENDIF
      ENDDO
    ENDDO

  !*          4.5   Call the appropriate PPOBSA routine

    !*          4.5.5a Allocates and fill lat/lon, angles

    ALLOCATE(ZPS5(KDLEN))
    ALLOCATE(ZT2M5(KDLEN))
    ALLOCATE(ZQ2M5(KDLEN))
    ALLOCATE(ZCTOP5(KDLEN))
    ALLOCATE(ZCAMT5(KDLEN))
    ALLOCATE(ZTS5_REF(KDLEN))
    ALLOCATE(ZTBTOT(KDLEN,IMXBDY))
    ZTS5_REF(:)=ZTS5(:)
    DO JOBS = 1,ILEN
      ZLAT(JOBS) = ROBHDR(JOBS,MDBLAT) * RDEGREES 
      ZLON(JOBS) = ROBHDR(JOBS,MDBLON) * RDEGREES
      IF (ZLON(JOBS)< 0.0_JPRB) ZLON(JOBS) =ZLON(JOBS) + 360.0_JPRB
      ZAZIANG(JOBS)    = ROBHDR(JOBS,MDB_AZIMUTH_AT_SAT)
      ZSOLZENANG(JOBS) = ROBHDR(JOBS,MDB_SOLAR_ZENITH_AT_SAT)
      ZSOLAZIANG(JOBS) = ROBHDR(JOBS,MDB_SOLAR_AZIMUTH_AT_SAT)
      IOBTIME = ROBHDR(JOBS,MDBETM)
      ZSOLHOUR(JOBS) = MOD(IOBTIME/10000 + MOD(IOBTIME/100, 100)/60.0_JPRB &
       &             + ZLON(JOBS)/15.0_JPRB + 24.0_JPRB, 24.0_JPRB) 
    ENDDO

    !*          4.5.5b Preparations if RTTOV-internal interpolation is used
    IF( LRTTOV_INTERPOL )THEN
      CALL HRADP_ML(2,KDLEN,ILEN,KSET,ZNVANG,ZZEANG,ICOEF,&
       & ZPRESH5,ZTF5,ZQF5,&
       & ZLS5,ZCI5,ZPS5,ZTS5,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5,ZO3F5,YDGOM)
      ALLOCATE(ZTAU(KDLEN,IMXBDY,NFLEVG+1))
      ALLOCATE(ZRADCLDLEV(KDLEN,IMXBDY,NFLEVG+1))
    ELSE

      !*          4.5.5c Interpolate T, q and O3 to fix pressure levels

      ICOUNTX(1:ILEN)=NLSAT

      IDFS=NPNAV+3
      ALLOCATE(ZPRES(KDLEN,NLSAT))
      ALLOCATE(ZTQOPP5(KDLEN,NLSAT,IDFS))
      ALLOCATE(ZTAU(KDLEN,IMXBDY,NLSAT))
      ALLOCATE(ZRADCLDLEV(KDLEN,IMXBDY,NLSAT))

      !     List of fix pressure levels to interpolate to
      DO JLEV=1,NLSAT
        ZPRES(1:ILEN,JLEV) = RADPRE(JLEV)
      ENDDO

      CALL PPOBSA(KDLEN,ILEN,NLSAT,'TV1',IOBSTYPE,ICOUNTX,NFLEVG,NPPM, &
       & ZPRES,ZOROG5,&
       & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
       & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
       & IDFS,ZTQOPP5)

      !*          4.5.5d Preparations if IFS-based interpolation is used

      CALL HRADP(2,KDLEN,ILEN,IDFS,KSET,ZOROG5,ZOROGOB,&
       & ZNVANG,ZZEANG,ICOEF,&
       & ZPRESH5,ZPRESF5,ZTF5,ZTSTAR5,ZT05,ZTQOPP5,&
       & ZLS5,ZCI5,ZPS5,ZTS5,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5,YDGOM)

    ENDIF

    IF (((ISENSOR == MSENSOR_AIRS).AND.LCO2_DIAG_AIRS)) THEN
      ZCTOP5(:)=500.0_JPRB
      ZCAMT5(:)=0.0_JPRB
      DO JOBS=1, ILEN
        ZCTOP5(JOBS)=ROBHDR(JOBS,MDB_CLDPTOP3_AT_RADIANCE)
        ZCAMT5(JOBS)=ROBHDR(JOBS,MDB_CLDNE3_AT_RADIANCE)
      ENDDO
    ENDIF
    IF (((ISENSOR == MSENSOR_IASI).AND.LCO2_DIAG_IASI)) THEN
      ZCTOP5(:)=500.0_JPRB
      ZCAMT5(:)=0.0_JPRB
    ENDIF

    !*          4.5.5d Call radiative transfer model, RTTOV
      IF( LRTTOV_INTERPOL )THEN
        ZTBTOT=RMDI
        CALL RADTR_ML(ICOEF,ISENSOR,KDLEN,ILEN,IMXBDY,ICMBDY,&
         & SATGRP_TABLE(IGRP)%ntoplevels,ZVERTP,&
         & SATGRP_TABLE(IGRP)%cld_rtcalc_assim,&
         & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,ZOROG5,&
         & ZPRESF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
         & ZPS5,ZTS5,ZLS5,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5 ,&
         & ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),ZEM5,&
         & ZXPP, ZTBTOT, ZTAU,ZRADCLDLEV)
        IF(SATGRP_TABLE(IGRP)%cld_rtcalc_assim) ZXPP(:,:,1) = ZTBTOT
        ZXPP(:,:,1) = ZTBTOT
      ELSE
        CALL RADTR(ICOEF,ISENSOR,KDLEN,ILEN,IDFS,IMXBDY,ICMBDY,ZVERTP,&
         & .FALSE.,&
         & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,ZOROG5,&
         & ZTQOPP5,ZPS5,ZTS5,ZLS5,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5 ,&
         & ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),ZEM5,ZXPP,ZTBTOT,ZTAU,ZRADCLDLEV)
        IF((ISENSOR == MSENSOR_AIRS).AND.LCO2_DIAG_AIRS) ZXPP(:,:,1) = ZTBTOT
      ENDIF
   ENDIF

    !*          4.5.5f Variational bias correction

    IF (LVARBC) THEN
      ALLOCATE(ZXPPB(KDLEN,IMXBDY,1),ZXPRED(0:JPMXNPRED,ILEN), &
       & ZOMF(KDLEN,IMXBDY),IXVARBC(KDLEN,IMXBDY))
      ALLOCATE(ZXPPC(KDLEN,IMXBDY,1))
      ZOMF(:,:)=RMDI
      ZXPPC(:,:,1)=RMDI
      DO JBODY=1,IMXBDY
        DO JOBS = 1,ILEN
          IF (JBODY > ICMBDY(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + JBODY-1
          IF (ZXPP(JOBS,JBODY,1) /= RMDI) THEN
            ZOMF(JOBS,JBODY) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JBODY,1)
            ZXPPC(JOBS,JBODY,1) = ZXPP(JOBS,JBODY,1)
          ENDIF
          IXVARBC(JOBS,JBODY) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
          ix = IXVARBC(JOBS,JBODY)
          IF (ix /= 0) LL_MODE = (LL_MODE .OR. YVARBC(ix)%llmode)
        ENDDO
      ENDDO

      CALL VARBC_PRED_RAD(KDLEN,ILEN,IMXBDY,ICMBDY(1:ILEN),IXVARBC(1:ILEN,:), &
       & ZPRESF5, ZGEOPF5(:,1:NFLEVG), ZQF5(:,1:NFLEVG), ZLS5(:), ZCI5(:), ZTS5_REF(:), &
       & ZUF5(:,NFLEVG), ZVF5(:,NFLEVG), ZNVANG, ZSOLZENANG, ZSOLHOUR, &
       & NFLEVG, JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXBDY, ICMBDY, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      CALL VARBC_HIST (IXVARBC, IMXBDY, ICMBDY, KDLEN, ILEN, ZOMF)
      IF (.NOT. LMONITOR_OBSTATFC) THEN
      DO JBODY = 1,IMXBDY
        DO JOBS = 1,ILEN
          IF (JBODY>ICMBDY(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + JBODY-1
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JBODY,1)
        ENDDO
      ENDDO

      IF ( .NOT. LL_MODE ) DEALLOCATE(ZXPPC)
      DEALLOCATE(ZXPPB, ZXPRED, ZOMF, IXVARBC)
    ENDIF

    !*          4.5.5h Deallocate radiance arrays

    DEALLOCATE(ZPS5,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5,ZTAU,ZRADCLDLEV,ZTS5_REF,ZTBTOT )
    IF( .NOT. LRTTOV_INTERPOL )THEN
      DEALLOCATE(ZPRES,ZTQOPP5)
    ENDIF
  ENDIF

  !*          4.6   Transfer PP-values (i.e. the model equivalents of
  !*                the observations) to their location in ZHOFX

  DO JBODY=1,IMXBDY
    DO JOBS=1,ILEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE
      ZHOFX(JOBS,JBODY)=ZXPP(JOBS,JBODY,1)

    ENDDO
  ENDDO

  !*          4.8   DEALLOCATE

  DEALLOCATE(ZXPP,ZORDIF,ZTAUC)
  DEALLOCATE(ZEM5)


!     ------------------------------------------------------------------
!*       5.       Departures (obs-model)
!                 ----------------------

  CALL HDEPART(KDLEN,ILEN,KDBDY,IMXBDY,ICDTYP_TOVS,ICMBDY,IVNMRQ,ZHOFX)

!*          5.1   In verification mode vi only want Jo for active data

IF (NUPTRA==NRESUPD.OR.LTWINEXP) THEN
  DO JBODY=1,IMXBDY
    DO JOBS=1,ILEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE

      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      IDSTA_ACTIVE=IBITS(INT(ROBODY(IBODY,MDBDSTA)), NCMDACBP, NCMDACOC)
      IF(IDSTA_ACTIVE /= 1) ZHOFX(JOBS,JBODY)=RMDI
    ENDDO
  ENDDO
ENDIF

!*           5.2  Mode based var bias correction

IF ( LL_MODE .AND. (.NOT. LSCREEN) ) THEN

  ALLOCATE( ZOMF(KDLEN,IMXBDY),IXVARBC(KDLEN,IMXBDY))
  ALLOCATE( ZBIAS_WK(KDLEN,IMXBDY) )
  ZOMF(:,:)=RMDI
  ZBIAS_WK(:,:)=RMDI
  DO JBODY=1,IMXBDY
    DO JOBS = 1,ILEN
      IIVNM=IVNMRQ(JOBS,JBODY)
      IF( IIVNM /= NVNUMB(50) ) CYCLE
      IF(JBODY > ICMBDY(JOBS) ) CYCLE
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      IF (ZXPPC(JOBS,JBODY,1) == RMDI .OR. ROBODY(IBODY,MDBVAR) == RMDI  &
       & .OR. ZXPPC(JOBS,JBODY,1) <= 0.5 ) THEN
        ZOMF(JOBS,JBODY) = RMDI
      ELSE
        ZOMF(JOBS,JBODY) = ROBODY(IBODY,MDBVAR) - ZXPPC(JOBS,JBODY,1)         
        ZBIAS_WK(JOBS,JBODY)=ROBODY(IBODY,MDBTORB)
      ENDIF
      IXVARBC(JOBS,JBODY) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
    ENDDO
  ENDDO
  DO JBODY=1,IMXBDY
    DO JOBS = 1,ILEN
      IIVNM=IVNMRQ(JOBS,JBODY)
      IF( IIVNM /= NVNUMB(50)) CYCLE
      IF(JBODY > ICMBDY(JOBS)) CYCLE
      IF (ZHOFX(JOBS,JBODY) == RMDI .OR. ZOMF(JOBS,JBODY) == RMDI ) CYCLE 
      ix = IXVARBC(JOBS,JBODY)
      IF (ix == 0) CYCLE
      IF( YVARBC(ix)%llmode ) THEN 
        ZWPD_MODE(:) = 0.0_JPRB
        IF ( SUM(yvarbc(ix)%nhstfgdep(:)) /= 0 ) THEN
          ibin_max = maxval( yvarbc(ix)%nhstfgdep(:) )
          imax_loc = maxloc( yvarbc(ix)%nhstfgdep(:), dim=1 )
          imax_dist = imax_loc
          if (imax_dist > NHSTBINS/2)imax_dist = NHSTBINS - imax_dist
          ibinx=imax_dist - 1
          if (ibinx < 0) ibinx = 0
          ihist_sum=SUM(yvarbc(ix)%nhstfgdep(imax_loc-ibinx:imax_loc+ibinx))
          if ( imax_dist > 2 .AND. ihist_sum /= 0  ) then
            ZWPD_MODE(imax_loc) = REAL(ibin_max)/REAL(ihist_sum)
            DO JHIST = 1, imax_dist - 1
              if(JHIST <= ibinx )then
                 I_nhist_avg_r = yvarbc(ix)%nhstfgdep(imax_loc + JHIST)
                 I_nhist_avg_l = yvarbc(ix)%nhstfgdep(imax_loc - JHIST)
              else
                I_nhist_avg_r = 0
                I_nhist_avg_l = 0
              endif
              ZWPD_MODE(imax_loc + JHIST) = REAL(I_nhist_avg_l)/REAL(ihist_sum)
              ZWPD_MODE(imax_loc - JHIST) = REAL(I_nhist_avg_r)/REAL(ihist_sum)
            ENDDO
          endif
        ENDIF
        IF ( ABS(ZOMF(JOBS,JBODY)) < YVARBC(ix)%DFGDEP) THEN
          ib = NINT(REAL(NHSTBINS)*(0.5 + ZOMF(JOBS,JBODY)/YVARBC(ix)%DFGDEP))
          ibd = NINT(REAL(NHSTBINS)*(ZBIAS_WK(JOBS,JBODY)/     &
          &                               YVARBC(ix)%DFGDEP))
        ELSE
          ib=0
        ENDIF

        IF ( ((ib>1).AND.(ib<NHSTBINS)) .AND.   &
        &    ((ib+ibd)>(imax_loc-ibinx).AND.(ib+ibd)<(imax_loc+ibinx)) .AND. &
        &     ZWPD_MODE(ib+ibd) >= 0.0_JPRB ) THEN
          zwpd = ZWPD_MODE(ib + ibd) * REAL(yvarbc(ix)%ncount)
          zwpd = SQRT(zwpd)
        ELSE
          zwpd =  0.0_JPRB
        ENDIF
        ZHOFX(JOBS,JBODY) = ZHOFX(JOBS,JBODY) * zwpd
      ENDIF
    ENDDO
  ENDDO
  DEALLOCATE(ZOMF, ZBIAS_WK, IXVARBC, ZXPPC)
ENDIF

  DO JOBS = 1,ILEN
    IOBDATE= ROBHDR(JOBS,MDBDAT)
    IOBTIME= ROBHDR(JOBS,MDBETM)
    CALL TIMDIF(IOBDATE,IOBTIME,ZTIME)
    IF (ZTIME<=ZLEFTTM .OR. ZTIME>ZRIGHTM) THEN
      write(nulerr,*)'HOP_RAD: Observation time out of range'
      write(nulerr,*)'HOP_RAD: ztime,zleft,zright=',ZTIME,ZLEFTTM,ZRIGHTM
      write(nulerr,*)'HOP_RAD: IOBDATE,IOBTIME=',IOBDATE,IOBTIME
!      CALL ABOR1('HOP_RAD: time out of range')
!     Cannot abort here because observations outside the window do
!     get to this point!!!
      INDXTIME(JOBS)=1
    ELSE
      ZTIME=(ZTIME-ZLEFTTM)/(ZRIGHTM-ZLEFTTM)
      ZTIME=ZTIME * REAL(NPRTBINS,JPRB)
      itime=-1
      do jt=1,NPRTBINS
        if (REAL(jt-1,JPRB)<ztime .and. ztime<=REAL(jt,JPRB)) itime=jt
      enddo
      IF (ITIME<1 .OR. ITIME>NPRTBINS) THEN
        write(nulerr,*)'HOP_RAD: Error itime=',ITIME,ZTIME,ZLEFTTM,ZRIGHTM
        write(nulerr,*)'HOP_RAD: IOBDATE,IOBTIME=',IOBDATE,IOBTIME
        CALL ABOR1('HOP_RAD: Error itime')
      ENDIF
      INDXTIME(JOBS)=ITIME
    ENDIF
  ENDDO

!     ------------------------------------------------------------------
!*       6.       Cost function
!                 -------------

!*           6.1  Cost-function, with or without VarQC.

ISCAN=1
CALL HJO(KDLEN,KDBDY,KSET,ICMBDY,IOBSTYPE,ICDTYP,&
 & IVAR,IVNMRQ,ZHOFX,ISENSOR,INDXTIME,ISCAN)

!*           6.2  Incremental convergence filter, for subsequent minimizations

!     ------------------------------------------------------------------
!*       7.       Update ODB
!                 ----------

IF (LENKF .AND. NUPTRA == 1) THEN
  I_MLNKH2B_SAV(1:ILEN) = MLNKH2B(1:ILEN)
ENDIF
NULLIFY(SATHDR)
CALL PUTDB('HOP_RAD', NUPTRA, IRET, INFO, 0, ZINFO, 0)

IF (LENKF .AND. NUPTRA == 1) THEN
  CALL APPEND_NUM(CL_HPRIOR_RETRIEVAL, 'UPDATE_HPRIOR_', NENSFNB)
  write(0,*) 'HOP_RAD HPRIOR KSET = ', KSET, ' IOBSTYPE = ', IOBSTYPE, 'CODETYPE = ', &
   & ICDTYP_TOVS, ' SENSOR = ', ISENSOR

  CALL GETDB(CL_HPRIOR_RETRIEVAL, 0, IRET, INFO, 0, ZINFO, 0, &
   & KSET, ITSLOT, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR)
  write(0,*) 'HOP_RAD HPRIOR GETDB ', trim(CL_HPRIOR_RETRIEVAL),  ' number of rows ', &
  &            IRET, 'MDB POINTER= ', MDB_HPRIOR_AT_ENKF(NENSFNB)
  DO JOBS=1, IRET
    ROBODY(JOBS,MDB_HPRIOR_AT_ENKF(NENSFNB))= &
   &  ROBODY(JOBS, MDBVAR) - ROBODY(JOBS, MDBOMN)
  ENDDO
  CALL PUTDB(CL_HPRIOR_RETRIEVAL, 0, IRET, INFO, 0, ZINFO, 0)
ENDIF
 
IF (LMONITOR_OBSTATFC) THEN
  IF (NUPTRA_RANGE<1 .OR. NUPTRA_RANGE>JPMXFCDIAG) CALL ABOR1('HOP_RAD: NUPTRA_RANGE OUT OF RANGE')  
  CALL APPEND_NUM(CL_OBSTATFC, 'OBSTATFC_', NUPTRA_RANGE)
  CALL GETDB(CL_OBSTATFC, 0, IRET, INFO, 0, ZINFO, 0, &
   & KSET, ITSLOT, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR)
  DO JOBS=1, IRET
    ROBODY(JOBS,MDB_FC_DEPAR_AT_FCDIAG_BODY(NUPTRA_RANGE))=ROBODY(JOBS,MDBOMN)
  ENDDO
  CALL PUTDB(CL_OBSTATFC, 0, IRET, INFO, 0, ZINFO, 0)   
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HOP_RAD',1,ZHOOK_HANDLE)
END SUBROUTINE HOP_RAD
