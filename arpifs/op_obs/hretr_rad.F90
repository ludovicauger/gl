SUBROUTINE HRETR_RAD(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDSET,YDGP5,YDVARBC)

! One-off preparations and retrievals for clear-sky satellite radiance data. 

! AJGDB extracted from hretr, but this huge routine is still desperately in need of breaking up 
! further. With so many levels of nesting and developments coming from all different
! directions, it is a source of terrible merge conflicts and intractable bugs

!**   MODIFICATIONS
!     -------------
!     A. Geer     05-Oct-2015     First version, extracted from old HRETR
!     A. Geer     05-Aug-2016     Separate hsatang and hradp
!     V. Guidard  10-Oct-2016     Separate CO2slicing from surface retrievals + IASI Ts
!     P. Weston   25-Oct-2016     Set dummy emissivity over sea ice when dynamic emissivity retrieval fails

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : L_SCREEN_CALL, LECMWF
USE YOMCST   , ONLY : RG, RA 
USE YOMVAR   , ONLY : LVARBC, LTOVSCV  ,LCLDSINK, LMONITOR_OBSTATFC 
USE YOMOBS   , ONLY : LMFSCREEN
USE YOMLUN   , ONLY : NULERR
USE YOMANCS  , ONLY : RMDI, NMDI, RDEGREES ,RADIANS
USE YOMSATS  , ONLY : SATGRP_TABLE, &
 & MSENSOR_CHANCOUNT, MSENSOR_MSG_HR, LALLSKY_IASI_BACK
USE RTTOV_CONST, ONLY : PLATFORM_ID_EOS, INST_ID_HIRS,&
 & INST_ID_SEVIRI, INST_ID_IRAS, INST_ID_AMSUA, INST_ID_SSMIS,&
 & INST_ID_AIRS, INST_ID_IASI, INST_ID_CRIS,  INST_ID_AMSUB,&
 & INST_ID_MHS, INST_ID_AVHRR, INST_ID_ATMS,&
 & INST_ID_MWTS2
USE SATS_MIX , ONLY : LRTCALC_HRETR,&
 & LCO2_DIAG_IASI, LCO2_DIAG_AIRS
USE YOMNMEV  , ONLY : ND1EVENT ,NR1EVENT
USE YOMEMIS , ONLY : LATLAS_EMIS, LDYN_EMIS, LDYN_TSKIN,LUSE_DYN_TSKIN,&
 & MEMIS_CHAN, MEMIS_CHAN_ICE, MTSKIN_CHAN, LDYN_ICE, LCHECK_DYNEMIS,&
 & RLSTH_EMIS, RLSTH_ATLAS, RISTH, RTSTH_ICE
USE VARNO_MODULE, ONLY : VARNO
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE DBASE_VIEW_MOD, ONLY: DBASE_VIEW
USE VARBC_PRED, ONLY: TYPE_VARBC_PRED
USE OBSOP_SETS, ONLY: TYPE_SET_INFO

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(DBASE_VIEW), INTENT(INOUT) :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(TYPE_SET_INFO) ,INTENT(IN) :: YDSET
TYPE(TYPE_GOM_PLUS) ,INTENT(IN) :: YDGP5
TYPE(CLASS_VARBC), INTENT(IN) :: YDVARBC

!     ------------------------------------------------------------------

TYPE(TYPE_VARBC_PRED) :: YLVARBC_EXTRA_PRED

!   Effective cloud top and effective cloud effective emissivity
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,3) :: ZEFF_PTOP,ZEFF_NE

!   ZNVANG,ZZEANG,ZAZIANG :   Nadir viewing, zenith and azimuth angle
!   ZSOLZENANG,ZSOLAZIANG : Solar zenith and azimuth angle
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN) :: ZLAT,ZLON
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN) :: ZNVANG,ZZEANG, ZAZIANG
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN) :: ZSOLZENANG,ZSOLAZIANG,ZSOLHOUR

REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN) :: ZT2M_TOVS5,ZQ2M_TOVS5,ZCTOP_TOVS5,ZCAMT_TOVS5

!   IDATOB,ITIMOB: Date and time of observation
!   IFOVOB  :  Field of view
!   ZBOAOB  :  bearing_azimuth .. amsu sensor 3 asc/dec node 1 or 2 o unknown
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN) :: ICOUNT,IDATOB,ITIMOB,IFOVOB,ICMBDY
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN) :: ZBOAOB
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN) :: ZTS5_UPDATED

REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,YDSET%MXBDY) :: ZBIAS_PREVIEW

REAL(KIND=JPRB)   :: ZCLROER

REAL(KIND=JPRB), ALLOCATABLE :: ZPS5(:),ZTQOPP5(:,:,:),ZPRES(:,:)

!   Parameters/arrays of the interface to ADVAR:
!   JP1DIN/OUT: LENGTH OF THE INPUT/OUTPUT ARRAY OF ADVAR

REAL(KIND=JPRB) :: ZU10IN,ZV10IN,ZORIN,ZSNIN,ZWSIN  

! For TOVS radiances
REAL(KIND=JPRB), ALLOCATABLE :: ZEM5(:,:), ZVPOBS(:,:), ZOBSC(:,:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZTBCLR(:,:)  ! Model clear brightness temps
REAL(KIND=JPRB), ALLOCATABLE :: ZTBTOT(:,:)  ! Model total brightness temps
REAL(KIND=JPRB), ALLOCATABLE :: ZCLDLEV(:,:) ! Cloud level (AIRS&IASI)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAUSFC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVARBC(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IXVARBC(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ICLDFLG(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPRED(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPEAKP(:,:,:)  ! Model level pressure of jacobian peak
INTEGER(KIND=JPIM), ALLOCATABLE :: IPEAKL(:,:,:)

! For ozone bias correction
INTEGER(KIND=JPIM) :: IOBTIME
REAL(KIND=JPRB), ALLOCATABLE :: ZVAROUT(:,:,:)
REAL(KIND=JPRB)  :: ZATLAS_EMIS, ZDUMMY_EMIS
INTEGER (KIND=JPIM), ALLOCATABLE :: IC2I(:,:)

!   Effective skin temperature and surface emissivities (for dynam emis)
REAL(KIND=JPRB)  :: ZEMIS_NEW, ZSKIN_NEW(1), ZEMIS_NEW2, ZDIFF_AMB

! For cloud detection of advanced infrared sounders
INTEGER(KIND=JPIM) :: IMINLEV(1), IMAXLEV(1)
INTEGER(KIND=JPIM) :: ISENSOR_IMAGER, ICOUNT_IMAGER(YDGP5%NDLEN)
INTEGER(KIND=JPIM) :: I_IMAGER_CHANS, I_IMAGER_CLUSTERS
INTEGER(KIND=JPIM), ALLOCATABLE :: IMAGER_CLOUD_FLAG(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVPOBS_IMAGER(:,:), ZEM5_IMAGER(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTBCLR_IMAGER(:,:), ZTBTOT_IMAGER(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAU_IMAGER(:,:,:), ZRADCLDLEV_IMAGER(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_IMAGER_CL_FRACTION(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_IMAGER_CL_MEAN(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_IMAGER_OV_STDDEV(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTPLEV(:,:), ZPPLEV(:)
INTEGER(KIND=JPIM) :: IUPPER, JPLEV, I_NPLEV

! For aerosol detection of advanced infrared sounders
INTEGER(KIND=JPIM), ALLOCATABLE :: I_AER_FLAG(:)

REAL(KIND=JPRB), ALLOCATABLE :: ZOBS(:,:)

!   ZTAU : Transmittances on RTTOV pressure levels
!   ZRADCLDLEV overcast radiances at every level        
REAL(KIND=JPRB), ALLOCATABLE :: ZTAU(:,:,:), ZRADCLDLEV(:,:,:)

INTEGER(KIND=JPIM) :: ICDTYP_TOVS,IMXBDY
INTEGER(KIND=JPIM) :: IBODY
INTEGER(KIND=JPIM) :: ISERIES,ISATID,ICOEF,ICOEF_COLLOC
INTEGER(KIND=JPIM) :: ISENSOR,ISUR_M,ICHAN,ICHANSURF
INTEGER(KIND=JPIM) :: JOBS,JBODY

REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,YDGP5%NFLEVG) :: ZQN
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,YDGP5%NFLEVG) :: ZO3F_UPDATED
REAL(KIND=JPRB) :: ZBIAS,ZOBSV,ZCLEAR
REAL(KIND=JPRB) :: ZBATS_VEG

LOGICAL :: LLMCLD
LOGICAL :: LLCHANMISS, LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: ICLDTYPE,ICLDTYPEQF
INTEGER(KIND=JPIM) :: IEMIS_CHAN, ITSKIN_CHAN
REAL(KIND=JPRB) :: ZSWATH_WIDTH_AMSUA, ZFOV_SPACING_AMSUA, ZANG_SCAN_AMSUA,ZANG_ZENI_AMSUA
REAL(KIND=JPRB), PARAMETER :: ZHSAT_AQUA=705000.0_JPRB  ! Nominal satellite altitude aqua
REAL    (KIND=JPRB), POINTER :: ZBODYPRED(:,:,:)=>NULL()

!     ------------------------------------------------------------------

#include "abortdb.h"

#include "abor1.intfb.h"
#include "aerosol_detect.intfb.h"
#include "hirs_cld.intfb.h"
#include "iras_cld.intfb.h"
#include "jacobian_peak.intfb.h"
#include "hradp_ml.intfb.h"
#include "hsatang.intfb.h"
#include "qneglim.intfb.h"
#include "rad1cemis.intfb.h"
#include "rad1cobe.intfb.h"
#include "radtr_ml.intfb.h"
#include "sat_avg_stdev_filter.intfb.h"
#include "fcobs.func.h"
#include "cloud_detect.intfb.h"
#include "cloud_estimate.intfb.h"
#include "imager_cloud_detect.intfb.h"
#include "obs_based_cloud_detect.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HRETR_RAD',0,ZHOOK_HANDLE)

ICDTYP_TOVS      = SATGRP_TABLE(YDSET%GROUP)%CODETYPE
ICOEF            = SATGRP_TABLE(YDSET%GROUP)%RTCOEF_POS
ICOEF_COLLOC     = SATGRP_TABLE(YDSET%GROUP)%RTCOEF_POS_COLLOC
ISERIES          = SATGRP_TABLE(YDSET%GROUP)%RTSERIES
ISATID           = SATGRP_TABLE(YDSET%GROUP)%RTID
ISENSOR          = SATGRP_TABLE(YDSET%GROUP)%SENSOR

ZQN = YDGP5%QF(:,:,IH)
CALL QNEGLIM(ZQN(:,1:YDGP5%NFLEVG),1,YDGP5%NDLEN,1,YDGP5%NFLEVG,1,YDGP5%NDLEN,1,YDGP5%NFLEVG)

ZEFF_PTOP(:,:)=RMDI        
ZEFF_NE(:,:)=RMDI                                       

ZBIAS_PREVIEW = 0.0_JPRB

DO JOBS = 1,YDGP5%NDLEN
  ICMBDY(JOBS)=ROBODY%MLNKH2B(JOBS+1)-ROBODY%MLNKH2B(JOBS)

  ZLAT(JOBS)   = ROBHDR%DATA(JOBS,ROBHDR%LAT_AT_HDR)*RDEGREES ! latitude in degrees
  ZLON(JOBS)   = ROBHDR%DATA(JOBS,ROBHDR%LON_AT_HDR)*RDEGREES ! longitude in degrees

  IDATOB(JOBS) = ROBHDR%DATA(JOBS,ROBHDR%DATE_AT_HDR)
  ITIMOB(JOBS) = ROBHDR%DATA(JOBS,ROBHDR%TIME_AT_HDR)

  IFOVOB(JOBS) = NINT(SATHDR%DATA(JOBS,SATHDR%SCANPOS_AT_RADIANCE))
  ZBOAOB(JOBS) =      SATHDR%DATA(JOBS,SATHDR%AZIMUTH_AT_SAT)
ENDDO
IMXBDY=MAXVAL(ICMBDY)

ALLOCATE(ZPS5(YDGP5%NDLEN))
ZTS5_UPDATED=YDGP5%TS(:,IH)
ZO3F_UPDATED=YDGP5%O3F(:,:,IH)
CALL HSATANG(SATHDR,YDGP5%NDLEN,YDSET%OBSTYPE,YDSET%GROUP,ZNVANG,ZZEANG)
CALL HRADP_ML(YDGP5,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
            & 1,YDGP5%NDLEN,YDSET%OBSTYPE,YDSET%GROUP,ICOEF,&
            & ZPS5,ZTS5_UPDATED,ZT2M_TOVS5,ZCTOP_TOVS5,ZCAMT_TOVS5,ZO3F_UPDATED)
ZQ2M_TOVS5=ZQN(:,YDGP5%NFLEVG)
ALLOCATE(ZTAU(YDGP5%NDLEN,IMXBDY,YDGP5%NFLEVG+1))
ALLOCATE(ZRADCLDLEV(YDGP5%NDLEN,IMXBDY,YDGP5%NFLEVG+1))

OBS_LOOP_1C_A: DO JOBS= 1, YDGP5%NDLEN

  CALL RAD1COBE(ROBODY,&
              & JOBS,ISENSOR)  
  IF( .NOT. LVARBC )THEN
    IF( .NOT. LMONITOR_OBSTATFC) THEN
    CALL ABOR1('HRETR: H&K-bias correction has been removed from IFS') 
    ENDIF
  ENDIF
  ZAZIANG(JOBS)    = SATHDR%DATA(JOBS,SATHDR%AZIMUTH_AT_SAT)! Satellite azimuth angle, for some
  ZSOLZENANG(JOBS) = SATHDR%DATA(JOBS,SATHDR%SOLAR_ZENITH_AT_SAT)! Solar zenith angle, always filled
  ZSOLAZIANG(JOBS) = SATHDR%DATA(JOBS,SATHDR%SOLAR_AZIMUTH_AT_SAT)! Solar azimuth angle, always filled
  IOBTIME = ROBHDR%DATA(JOBS,ROBHDR%TIME_AT_HDR)
  ZSOLHOUR(JOBS) = MOD(IOBTIME/10000 + MOD(IOBTIME/100, 100)/60.0_JPRB&
    &             + ZLON(JOBS)/15.0_JPRB + 24.0_JPRB, 24.0_JPRB) 

ENDDO OBS_LOOP_1C_A

! Variational bias correction
ALLOCATE(ZVPOBS(YDGP5%NDLEN,IMXBDY))
ZVPOBS(:,:)=RMDI

IF (LVARBC) THEN

  ALLOCATE(IXVARBC(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZXPRED(0:YDVARBC%MXNPRED,YDGP5%NDLEN))

  IXVARBC   (:,:)=NMDI
  ZXPRED    (:,:)=RMDI
  DO JBODY=1,YDSET%MXBDY
    DO JOBS = 1,YDGP5%NDLEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE 
      IBODY = ROBODY%MLNKH2B(JOBS) + JBODY - 1
      IXVARBC(JOBS,JBODY)=ROBODY%DATA(IBODY,ROBODY%VARBC_IX_AT_BODY)
    ENDDO
  ENDDO

  ! Set up and fill special VarBC predictors
  CALL YLVARBC_EXTRA_PRED%SETUP(YDGP5%NDLEN,(/YLVARBC_EXTRA_PRED%NVANG,YLVARBC_EXTRA_PRED%SOLZEANG/))
  YLVARBC_EXTRA_PRED%VALUE(:,1)=ZNVANG
  YLVARBC_EXTRA_PRED%VALUE(:,2)=ZSOLZENANG

  CALL YDVARBC%PREDICTORS(YDGP5, IDATOB, ITIMOB, ZLAT, ZLON, ZXPRED, YLVARBC_EXTRA_PRED, LD_MWAVE=.FALSE.)

  CALL YDVARBC%BIAS (IXVARBC, IMXBDY, ICMBDY, YDGP5%NDLEN, ZXPRED, ZBIAS_PREVIEW, ZBODYPRED)

  ! Both of the following stupid things are required for reproducing old code but must be removed
  ! eventually (AJGDB):

  ! A stupid and pointless thing, but required for complete reproducibility with old code (AJGDB):
  DO JBODY=1,YDSET%MXBDY
    DO JOBS = 1,YDGP5%NDLEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE 
      IBODY = ROBODY%MLNKH2B(JOBS) + JBODY - 1

      ! Set channel 20 HIRS bias correction to RMDI
      IF(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)  ==  20 .AND. ISENSOR == INST_ID_HIRS ) THEN 
        ZBIAS_PREVIEW(JOBS,JBODY) = RMDI
      ENDIF

    ENDDO
  ENDDO

  ! Another stupid thing, again to reproduce old code, as this affects hop and hdepart too (AJGBD):
  ! Basically, the bias preview created here is in some cases USED via the ODB in hop and hdepart later! 
  IF (.NOT. LMONITOR_OBSTATFC) THEN
    ICOUNT(:) = 0
    DO IBODY=1,ROBODY%MLNKH2B(YDGP5%NDLEN+1)-1
      JOBS = ROBODY%MBODYJOBS(IBODY)
      JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)
      IF(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)==20 .AND. &
         & ISENSOR == INST_ID_HIRS ) CYCLE      ! Radiance datum not hirs 20
      IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT .AND. &
         & ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY) /= RMDI) THEN ! Radiance datum
        ICOUNT(JOBS) = ICOUNT(JOBS) + 1
        ROBODY%DATA(IBODY,ROBODY%BIASCORR_AT_BODY)              = ZBIAS_PREVIEW(JOBS,ICOUNT(JOBS))
      ENDIF
    ENDDO
  ENDIF

ENDIF


! Estimate (and load into obs. array) surface emissivity values
OBS_LOOP_1C_B: DO JOBS= 1, YDGP5%NDLEN
  ZU10IN = YDGP5%UF(JOBS,YDGP5%NFLEVG,IH)              ! 10m u-component
  ZV10IN = YDGP5%VF(JOBS,YDGP5%NFLEVG,IH)              ! 10m v-component
  ZORIN  = YDGP5%OROG(JOBS,IH)/RG                ! orography (in metres)
  ZWSIN  = YDGP5%WS(JOBS,IH)                     ! soil wetness
  ZSNIN  = YDGP5%SN(JOBS,IH)                     ! snow depth

  ISUR_M=0
  ZBATS_VEG=0

  IF (L_SCREEN_CALL) THEN

    CALL RAD1CEMIS(ROBODY,SATHDR,SATBODY,&
                  & JOBS,ISENSOR,ZNVANG(JOBS),ZZEANG(JOBS),&
                  & YDGP5%LS(JOBS,IH),ZTS5_UPDATED(JOBS),YDGP5%CI(JOBS,IH),&
                  & ZSNIN,ZWSIN,ZLAT(JOBS),ZLON(JOBS),IFOVOB(JOBS),&
      & .FALSE.,ISUR_M,ZBATS_VEG)
  ENDIF

!*          5.4.5 Load into obs. array other variables for feedback
  SATHDR%DATA(JOBS,SATHDR%SKINTEMP_AT_RADIANCE(1)) = ZTS5_UPDATED(JOBS)
  SATHDR%DATA(JOBS,SATHDR%SURFACE_CLASS_AT_MODSURF) = ISUR_M 
  SATHDR%DATA(JOBS,SATHDR%T2M_AT_MODSURF) = ZT2M_TOVS5(JOBS)

!*          5.4.6 REJECT BAD AQUA OBSERVATIONS: IF BAD ZENITH ANGLE REJECT ALL AMSUA CHANNELS

  IF((ISENSOR == INST_ID_AMSUA) .AND. (ISERIES==PLATFORM_ID_EOS)) THEN

    ZSWATH_WIDTH_AMSUA=48.333333_JPRB*RADIANS
    ZFOV_SPACING_AMSUA=3.333333_JPRB*RADIANS
    ZANG_SCAN_AMSUA=-ZSWATH_WIDTH_AMSUA+(IFOVOB(JOBS)-1)*ZFOV_SPACING_AMSUA

    ZANG_ZENI_AMSUA = ABS(ASIN( SIN(ZANG_SCAN_AMSUA) *(RA+ZHSAT_AQUA)/RA))*RDEGREES

    IF(ABS(ZZEANG(JOBS)-ZANG_ZENI_AMSUA) > 5) THEN  
      DO JBODY = ROBODY%MLNKH2B(JOBS),ROBODY%MLNKH2B(JOBS+1)-1
        IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) /= VARNO%RAWBT) CYCLE
        ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY)=RMDI 
        ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY) = &
          & ZCHSTAT_REJECT( ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY))
        ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
          & ZCHEV1( ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%DATUM_REDUNDANT)
      ENDDO
    ENDIF
  ENDIF

!*          5.4.7 REJECT FOR CLOUDS/RAIN AND LAND/SEAICE SSMI,AMSRE,TMI (Removed)

!*          5.4.8 REJECT FOR CLOUDS/RAIN AND LAND/SEAICE SSMIS (Removed)

!*          5.4.9 REJECT SEVIRI DATA CONSIDERING CLOUD PRODUCTS FROM CMS

  IF( ISENSOR == MSENSOR_MSG_HR ) THEN

    ICLDTYPE   = INT(SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(1)))   ! Cld type as computed by CMS
    ICLDTYPEQF = INT(SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(2)))
    ICLDTYPEQF = IBITS(ICLDTYPEQF,7,2)                   ! Quality of the processing

    DO JBODY = ROBODY%MLNKH2B(JOBS),ROBODY%MLNKH2B(JOBS+1)-1
      IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) /= VARNO%RAWBT) CYCLE
      ICHAN=NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))                ! Channel number

      IF( ICLDTYPEQF /= 1 .OR.&
        & ((ICHAN == 2 .OR. ICHAN == 3) .AND. (ICLDTYPE == 0 .OR. ICLDTYPE == 3 .OR. ICLDTYPE == 4 .OR.&
        & ICLDTYPE >= 9)) .OR.&
        & ((ICHAN == 1 .OR. ICHAN == 4 .OR. ICHAN == 5 .OR. ICHAN == 6 .OR. ICHAN == 7 .OR. ICHAN == 8).AND.&
        &  (ICLDTYPE /= 1 .AND. ICLDTYPE /= 2))) THEN

        ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY))
        ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
          & ZCHEV1( ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%DATUM_REDUNDANT)
      ENDIF

    ENDDO
  ENDIF

!*          5.4.10 REJECT SEVIRI CSR DATA CONSIDERING PERCENTAGE OF CLEAR AIR

  IF( LMFSCREEN .AND. (ISENSOR == INST_ID_SEVIRI) ) THEN

    DO JBODY = ROBODY%MLNKH2B(JOBS),ROBODY%MLNKH2B(JOBS+1)-1
      IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) /= VARNO%RAWBT) CYCLE
      ZCLEAR   = ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_2_AT_BODY)
      IF (ZCLEAR < 70.) THEN
        ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY))
        ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
& ND1EVENT%DATUM_REDUNDANT)
      ENDIF
    ENDDO
  ENDIF

ENDDO OBS_LOOP_1C_B

!*          6.   Surface emissivity/skin temp. computation 

IF (      LDYN_EMIS(ISENSOR) .OR. LDYN_TSKIN(ISENSOR)&
  &   .OR. LATLAS_EMIS(ISENSOR) ) THEN

  ALLOCATE(ZTBCLR(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZTBTOT(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZEM5(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZOBS(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZVAROUT(YDGP5%NDLEN,IMXBDY,4))
  IF (ISENSOR == INST_ID_IASI) THEN
    ALLOCATE(IC2I(YDGP5%NDLEN,8461))
  ELSE
    ALLOCATE(IC2I(YDGP5%NDLEN,SATGRP_TABLE(YDSET%GROUP)%NRTCHANNELS)) 
  ENDIF
  ALLOCATE(ZPEAKP(YDGP5%NDLEN,IMXBDY,2))
  ALLOCATE(IPEAKL(YDGP5%NDLEN,IMXBDY,2))
  ALLOCATE(ZTAUSFC(YDGP5%NDLEN,IMXBDY))

  ZPEAKP(:,:,:)=RMDI           
  IPEAKL(:,:,:)=RMDI           
  ZEM5(:,:)=1.0_JPRB
  ZVPOBS = RMDI
  IC2I   = RMDI
  ZOBS   = RMDI

  ICOUNT(:) = 0
  DO IBODY=1,ROBODY%MLNKH2B(YDGP5%NDLEN+1)-1
    JOBS = ROBODY%MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)
    IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN       ! Radiance datum
      ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
      ZBIAS = ZBIAS_PREVIEW(JOBS,JBODY)
      IF(ZOBSV /= RMDI) THEN
        ICOUNT(JOBS)=ICOUNT(JOBS)+1                   ! Count rad. data
        ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)
        ZOBS (JOBS,ICOUNT(JOBS)) = ZOBSV
        !emissivity atlas is passed for Tskin retrievals to RADTR()
        !through ZEM5. It was filled in RAD1CEMIS() subroutine.
        IF (YDGP5%LS(JOBS,IH) >= RLSTH_EMIS) THEN
          !over land and land-sea mixture, initialize ZEM5 with
          !"dummy" emissivity. It will substitute missing atlas cases
          !for Tskin retrievals, but will be later replaced with
          !dynamic emissivies.
          IF ((ISENSOR==MSENSOR_MSG_HR).OR.(ISENSOR==INST_ID_IASI)) THEN
            ! IR
            ZEM5(JOBS,ICOUNT(JOBS)) = 0.98_JPRB
          ELSE
            ! MW
          ZEM5(JOBS,ICOUNT(JOBS)) =&
            & 0.55_JPRB * (1.0_JPRB-YDGP5%LS(JOBS,IH)) +&
            & 0.95_JPRB * YDGP5%LS(JOBS,IH)
          ENDIF
        ELSE
          !over sea, set to "old" emissivity (i.e 2.0)
          ZEM5(JOBS,ICOUNT(JOBS))=SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY)
        ENDIF
        IF( YDGP5%LS(JOBS,IH) > RLSTH_ATLAS ) THEN
          ZATLAS_EMIS = SATBODY%DATA(IBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY)
          IF (ZATLAS_EMIS>0.1_JPRB .AND. ZATLAS_EMIS<=1.0_JPRB) THEN
            !use sensible atlas values for Tskin retrievals,
            ZEM5(JOBS,ICOUNT(JOBS)) = ZATLAS_EMIS
          ENDIF
        ENDIF
      ENDIF
    ENDIF
  ENDDO

  !At this point, ZEM5 contains:
  !  * 2.0 for land<0.01
  !  * "dummy" emissivity for 0.01<=land<0.8
  !  * atlas (if available) for land<=0.8, dummy emis. otherwise


!*          6.2   Interface to the actual radiation code : RTTOV-9

  IF (.NOT.LECMWF) THEN
    YDGP5%CCF(:,:,IH)  = 0.0_JPRB
    YDGP5%CLWF(:,:,IH) = 0.0_JPRB
    YDGP5%CIWF(:,:,IH) = 0.0_JPRB
  ENDIF

  CALL RADTR_ML(ICOEF,ISENSOR,YDGP5%NDLEN,IMXBDY,ICOUNT,&
    & SATGRP_TABLE(YDSET%GROUP)%NTOPLEVELS,ZVPOBS,&
    & SATGRP_TABLE(YDSET%GROUP)%CLD_RTCALC_ASSIM,&
    & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,&
    & YDGP5, ZQN,ZO3F_UPDATED,&
    & ZPS5,ZTS5_UPDATED(:),ZT2M_TOVS5,ZQ2M_TOVS5,&
    & ZCTOP_TOVS5,ZCAMT_TOVS5,ZEM5,&
    & ZTBCLR, ZTBTOT, ZTAU, ZRADCLDLEV,&
    & POBS=ZOBS, PTAUSFC=ZTAUSFC, PVAROUT=ZVAROUT)

!*          7.2.8 Estimation of Jacobian peak level

  IF (LECMWF) THEN
    DO JOBS = 1,YDGP5%NDLEN
      CALL JACOBIAN_PEAK(ISENSOR, IMXBDY,&
        & NINT(ZVPOBS(JOBS,:)),YDGP5%NFLEVG,&
        & ZTAU(JOBS,:,1:YDGP5%NFLEVG),&
        & YDGP5%PRESF(JOBS,:,IH), ZPEAKP(JOBS,:,:), IPEAKL(JOBS,:,:) )

    ENDDO
    ICOUNT(:) = 0
    DO IBODY=1,ROBODY%MLNKH2B(YDGP5%NDLEN+1)-1
      JOBS = ROBODY%MBODYJOBS(IBODY)
      IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN             ! Radiance datum
        ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1

          SATBODY%DATA(IBODY,SATBODY%JACOBIAN_PEAK_AT_BODY)=ZPEAKP(JOBS,ICOUNT(JOBS),1)                                   
          SATBODY%DATA(IBODY,SATBODY%JACOBIAN_PEAKL_AT_BODY)=IPEAKL(JOBS,ICOUNT(JOBS),1)
          SATBODY%DATA(IBODY,SATBODY%JACOBIAN_HPEAK_AT_BODY)=ZPEAKP(JOBS,ICOUNT(JOBS),2)
          SATBODY%DATA(IBODY,SATBODY%JACOBIAN_HPEAKL_AT_BODY)=IPEAKL(JOBS,ICOUNT(JOBS),2)    
        ENDIF
      ENDIF
    ENDDO
  ENDIF

  ! Available emissivities at this point:
  !   * FASTEM for land<0.01 and seaice<0.5 in ZVAROUT(3,:)
  !   * Kelly&Bauer emissivity over seaice>0.5 (in emis_rtin@radiance_body)
  !   * dynamic emissivity (or RMDI in some cases!) everywhere - ZVAROUT(2,:)
  !   * atlas in SATBODY%DATA(:,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY) for land > 0.8, RMDI otherwise

!*          6.3   Update emissivities

  ! First pass through data:
  !  * map channel numbers (ICHAN) to the ZVAROUT array indexes (IC2I)
  !    (ZVAROUT array contains retrieved emissivities but only for non-missing
  !    channels, therefore channel number cannot be used as an index)
  !  * check if atlas emissivity is available for QC channel.

  IC2I(:,:) = -1

  ICOUNT(:) = 0
  DO IBODY=1,ROBODY%MLNKH2B(YDGP5%NDLEN+1)-1
    JOBS = ROBODY%MBODYJOBS(IBODY)
    IF (ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY)==VARNO%RAWBT) THEN             ! Radiance datum
      ICHAN = NINT(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))
      ZOBSV = ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
      IF (ZOBSV /= RMDI) THEN
        ICOUNT(JOBS) = ICOUNT(JOBS)+1                      ! Count rad. data
        IC2I(JOBS,ICHAN) = ICOUNT(JOBS)
      ENDIF
    ENDIF
  ENDDO

  ! second pass: assign emissivity for each radiance datum

  ICOUNT(:) = 0
  DO IBODY=1,ROBODY%MLNKH2B(YDGP5%NDLEN+1)-1
    JOBS = ROBODY%MBODYJOBS(IBODY)

    IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN            ! Radiance datum
      ICHAN = NINT(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))                   ! Chan number from body
      ZOBSV = ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)

      IF(ZOBSV /= RMDI) THEN
        ICOUNT(JOBS) = ICOUNT(JOBS)+1                      ! Count rad. data

        ! Store atmospheric transmissivity
        SATBODY%DATA(IBODY,SATBODY%TAUSFC_AT_RADIANCE_BODY)=ZTAUSFC(JOBS,ICOUNT(JOBS)) !* atmospheric transmissivity

        IF (YDGP5%LS(JOBS,IH) >= RLSTH_EMIS .AND. YDGP5%CI(JOBS,IH) < YDGP5%LS(JOBS,IH)) THEN ! land/coast

          ! get dummy emissivity
          IF ((ISENSOR == MSENSOR_MSG_HR).OR.(ISENSOR == INST_ID_IASI)) THEN
            ! IR
            ZDUMMY_EMIS = 0.98_JPRB
          ELSE
            ! MW
            ZDUMMY_EMIS = 0.55_JPRB * (1.0_JPRB-YDGP5%LS(JOBS,IH)) + 0.95_JPRB * YDGP5%LS(JOBS,IH)
          ENDIF

          ! get atlas emissivity, but only for land fraction > 0.8
          ZATLAS_EMIS = RMDI
          IF (YDGP5%LS(JOBS,IH) > RLSTH_ATLAS) THEN
            ZATLAS_EMIS = SATBODY%DATA(IBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY)   ! can be RMDI
          ENDIF

          ! get dynamic emissivity
          ZEMIS_NEW = RMDI
          IEMIS_CHAN = MEMIS_CHAN(ISENSOR,ICHAN)
          IF (IEMIS_CHAN >= 1 .AND. IEMIS_CHAN <= SATGRP_TABLE(YDSET%GROUP)%NRTCHANNELS) THEN
            IF (IC2I(JOBS,IEMIS_CHAN) >= 1) THEN
              ZEMIS_NEW = ZVAROUT(JOBS,IC2I(JOBS,IEMIS_CHAN),2) !can be RMDI
            ENDIF
          ENDIF

          ! Dynamic emissivity option:
          ! emis_rtin@radiance_body (which is filled with K&B emissivities
          ! at this point) will be filled either with dynamic emissivity (if
          ! sensible) or atlas (if sensible) or "dummy" emissivity 
          ! as a last resort.

          IF (LDYN_EMIS(ISENSOR)) THEN

            IF (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB&
              & .AND. ICHAN/=IEMIS_CHAN) THEN
              SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW
              ! If atlas available - use it to check dynamic emissivity
              IF (LCHECK_DYNEMIS .AND.&
                  & ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB) THEN
                IF (ABS(ZEMIS_NEW-ZATLAS_EMIS) > 0.2_JPRB) THEN
                  SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZATLAS_EMIS
                ENDIF
              ENDIF
            ELSEIF (ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB) THEN
              SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZATLAS_EMIS
            ELSE
              !both atlas and dyn. emissivity is missing -
              !use "dummy" emissivity                
              SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY)  = ZDUMMY_EMIS
            ENDIF


          ! Atlas or dynamic skin temperature option:
          ! emis_rtin@radiance_body (filled with K&B emissivities
          ! at this point) will be filled either with atlas emissivity (if
          ! sensible), dynamic emissivity (if sensible) or "dummy" emissivity
          ! as a last resort.

          ELSE

            IF (ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB) THEN
              !use atlas where available (never available for 0.01<land<0.8)
              SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZATLAS_EMIS
            ELSEIF (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB ) THEN
              !use dyn.emis. for missing atlas (in particular for 0.01<land<0.8)
              SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW
            ELSE
              !atlas and dynamic emissivities are missing, use "dummy" emissivity
              SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY)  = ZDUMMY_EMIS
            ENDIF

          ENDIF

          ! If both dynamic emissivity and atlas are missing reject surface
          ! sensitive channels
          IF ((LDYN_EMIS(ISENSOR) .OR. LATLAS_EMIS(ISENSOR) .OR. LDYN_TSKIN(ISENSOR))&
                &.AND. .NOT.(&
                &(ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB) .OR.&
                &   (ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB))) THEN

            IF (    (ISENSOR==INST_ID_AMSUA .AND. ICHAN<=7)&
              & .OR. ISENSOR==INST_ID_AMSUB&
              & .OR. ISENSOR==INST_ID_MHS&
              & .OR. (ISENSOR==INST_ID_ATMS .AND. (ICHAN<=8 .OR. ICHAN>=16))&
              & .OR. (ISENSOR==INST_ID_SSMIS .AND. (ICHAN<=4 .OR. ICHAN>=8))&
              & .OR. (ISENSOR==INST_ID_MWTS2 .AND. (ICHAN<=6)) ) THEN

                  ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
                    & ZCHEV1(ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%BAD_EMISSIVITY)
                  ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = &
                    & ZCHSTAT_REJECT(ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
            ENDIF
          ENDIF
      
        !  Dynamic emissivity option for sea ice
        ELSEIF ((ZTS5_UPDATED(JOBS) < RTSTH_ICE .OR. YDGP5%CI(JOBS,IH) >= RISTH)&
          & .AND. LDYN_EMIS(ISENSOR)&
          & .AND. LDYN_ICE(ISENSOR)) THEN

          ! get dummy emissivity
          ZDUMMY_EMIS = 0.8_JPRB
          ZEMIS_NEW = RMDI
          IEMIS_CHAN = MEMIS_CHAN_ICE(ISENSOR,ICHAN)

          IF (      IEMIS_CHAN >= 1&
            &  .AND. IEMIS_CHAN <= SATGRP_TABLE(YDSET%GROUP)%NRTCHANNELS ) THEN
            IF (IC2I(JOBS,IEMIS_CHAN) >= 1) THEN
              ZEMIS_NEW = ZVAROUT(JOBS,IC2I(JOBS,IEMIS_CHAN),2) !can be RMDI
            ENDIF
          ENDIF

          IF (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB) THEN

            ! Fill emis_rtin@radiance_body wihh dynamic emissivity
            SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW

            ! Apply instrument specific corrections :

            !AMSU-B and MHS : Correction based on the 150Ghz Tb
            IF (ANY(ISENSOR==(/INST_ID_AMSUB,INST_ID_MHS/))) THEN   
              IF (IC2I(JOBS,2)>=1 .AND. IC2I(JOBS,1)>=1) THEN
                ! in this case IC2I(JOBS,1)=1 and IC2I(JOBS,2)=2
                ZDIFF_AMB = (ZOBS(JOBS,2)-ZOBS(JOBS,1)) / ZTS5_UPDATED(JOBS)

                IF(IEMIS_CHAN == 2)THEN                      
                  ! correction for ch1 only, if correction is sensible
                  IF(ICHAN==1) THEN
                    ZEMIS_NEW2 = RMDI
                    IF (ZDIFF_AMB > 0) THEN
                      ZEMIS_NEW2 = ZEMIS_NEW - ZDIFF_AMB + 0.01_JPRB
                    ELSE
                      ZEMIS_NEW2 = ZEMIS_NEW - ZDIFF_AMB + 0.02_JPRB
                    ENDIF
                    IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                      SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW2
                    ENDIF
                  ENDIF
                ELSEIF (IEMIS_CHAN == 1)THEN          
                  ! correction for ch2-5, if correction is sensible
                  IF(ICHAN>1) THEN
                    IF (ZDIFF_AMB > 0) THEN
                      ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.01_JPRB
                    ELSE
                      ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.02_JPRB
                    ENDIF
                    IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                      SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW2
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF
              
            ! ATMS : Correction based on the 165Ghz Tb. only for 89-183 GHz channels 
            ELSEIF (ISENSOR==INST_ID_ATMS .AND. ICHAN >= 16) THEN
              IF (IC2I(JOBS,16) >= 1 .AND. IC2I(JOBS,17) >= 1) THEN
                ZDIFF_AMB = (ZOBS(JOBS,IC2I(JOBS,17))-ZOBS(JOBS,IC2I(JOBS,16)))&
                &           / ZTS5_UPDATED(JOBS)

                IF(IEMIS_CHAN == 17)THEN                      
                  ! correction for ch16 only, if correction is sensible
                  IF(ICHAN==16) THEN
                    ZEMIS_NEW2 = ZEMIS_NEW - ZDIFF_AMB + 0.01_JPRB
                    IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                      SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW2
                   ENDIF
                  ENDIF
                ELSEIF (IEMIS_CHAN == 16)THEN          
                  ! correction for ch17-22, if correction is sensible
                  IF(ICHAN>16) THEN
                    IF (ZDIFF_AMB > 0) THEN
                      ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.01_JPRB
                    ELSE
                      ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.02_JPRB
                    ENDIF
                    IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                      SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW2
                    ENDIF
                  ENDIF  
                ENDIF
              ENDIF
                
            ! SSMI/S : Correction based on the 150Ghz Tb. only for channel
            ! in H2O band (i.e channels 8,9,10,11)
            ELSEIF (ISENSOR==INST_ID_SSMIS .AND. ICHAN >= 8 .AND. ICHAN <= 11) THEN
              IF (IC2I(JOBS,8) >= 1 .AND. IC2I(JOBS,18) >= 1) THEN
                ZDIFF_AMB = (ZOBS(JOBS,IC2I(JOBS,8))-ZOBS(JOBS,IC2I(JOBS,18)))&
                &           / ZTS5_UPDATED(JOBS)
                IF (ZDIFF_AMB > 0) THEN
                  ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.02_JPRB
                ELSE
                  ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.04_JPRB
                ENDIF
                IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                  ! take dynamic emissivities 
                  SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW2
                ENDIF
              ENDIF

            ENDIF

          ELSE ! (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB)

            ! If dynamic emissivity is missing reject surface sensitive channels
            IF (    (ISENSOR==INST_ID_AMSUA .AND. ICHAN<=7)&
              & .OR. ISENSOR==INST_ID_AMSUB&
              & .OR. ISENSOR==INST_ID_MHS&
              & .OR. (ISENSOR==INST_ID_ATMS .AND. (ICHAN<=8 .OR. ICHAN>=16))&
              & .OR. (ISENSOR==INST_ID_SSMIS .AND. (ICHAN<=4 .OR. ICHAN>=8))&
              & .OR. (ISENSOR==INST_ID_MWTS2 .AND. (ICHAN<=6)) ) THEN

              ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
                & ZCHEV1(ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%BAD_EMISSIVITY)
              ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = &
                & ZCHSTAT_REJECT(ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
            ENDIF

          ENDIF ! (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB)

        ENDIF ! end of emissivity retrieval over sea-ice

        ! In any case, store results in the ODB

        SATBODY%DATA(IBODY,SATBODY%EMIS_RETR_AT_RADIANCE_BODY)=ZVAROUT(JOBS,ICOUNT(JOBS),2) !* dynamic emis
        IF (SATBODY%DATA(IBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY) /= RMDI .OR.&
                        &              SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) > 1.5_JPRB) THEN
          !store retrieved skin temperature for non-missing atlas cases and over sea
          SATBODY%DATA(IBODY,SATBODY%SKINTEMP_RETR_AT_RADIANCE_BODY)=ZVAROUT(JOBS,ICOUNT(JOBS),1)
        ELSE
          !discard skin temperature retrieved with "dummy" emissivity
          SATBODY%DATA(IBODY,SATBODY%SKINTEMP_RETR_AT_RADIANCE_BODY)=RMDI
        ENDIF

          ! update skin temperature for the dynamic skin temperature
          ! option for non-missing atlas cases over land>0.8

        IF (LDYN_TSKIN(ISENSOR)) THEN
          ITSKIN_CHAN=MTSKIN_CHAN(ISENSOR)
          IF (ICHAN==ITSKIN_CHAN) THEN
            IF (YDGP5%LS(JOBS,IH)>RLSTH_ATLAS) THEN
              IF (SATBODY%DATA(IBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY) > 0.01_JPRB&
              & .AND. SATBODY%DATA(IBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY) <= 1.0_JPRB) THEN
                IF (IC2I(JOBS,ITSKIN_CHAN)<1 .OR. IC2I(JOBS,ITSKIN_CHAN)>IMXBDY) THEN
                  CALL ABOR1('HRETR: Invalid array index')
                ENDIF
                ZSKIN_NEW(1) = ZVAROUT(JOBS,IC2I(JOBS,ITSKIN_CHAN),1)
                IF (ISENSOR == INST_ID_IASI) THEN
                  SATBODY%DATA(IBODY,SATBODY%SKINTEMP_RETR_AT_RADIANCE_BODY) = ZSKIN_NEW(1)
                ENDIF
                IF ((ZSKIN_NEW(1) > 90.0_JPRB).AND.(ZSKIN_NEW(1) < 360.0_JPRB).AND.&
                   & (LUSE_DYN_TSKIN(ISENSOR))) THEN
                  SELECT CASE(ISENSOR)
                    CASE(INST_ID_IASI)
                      IF (SATHDR%DATA(JOBS,SATHDR%CLDCOVER_AT_RADIANCE)<1) THEN
                        SATHDR%DATA(JOBS,SATHDR%SKINTEMP_AT_RADIANCE(1)) = ZSKIN_NEW(1)
                        ZTS5_UPDATED(JOBS) = ZSKIN_NEW(1)
                      ENDIF
                    CASE DEFAULT
                      SATHDR%DATA(JOBS,SATHDR%SKINTEMP_AT_RADIANCE(1)) = ZSKIN_NEW(1)
                  END SELECT
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDIF
  ENDDO


  IF (ALLOCATED(ZEM5)) DEALLOCATE(ZEM5)
  IF (ALLOCATED(ZTBCLR)) DEALLOCATE(ZTBCLR)
  IF (ALLOCATED(ZTBTOT)) DEALLOCATE(ZTBTOT)
  IF (ALLOCATED(ZOBS)) DEALLOCATE(ZOBS)
  IF (ALLOCATED(ZVAROUT)) DEALLOCATE(ZVAROUT)
  IF (ALLOCATED(IC2I)) DEALLOCATE(IC2I)
  IF(ALLOCATED(ZPEAKP))DEALLOCATE(ZPEAKP)
  IF(ALLOCATED(IPEAKL))DEALLOCATE(IPEAKL)
  IF (ALLOCATED(ZTAUSFC)) DEALLOCATE(ZTAUSFC)

ENDIF ! IF (amsua, amsub, mhs, ssmi, ...) THEN ...

!*          7.     Cloudy radiance computation (1c TOVS and ATOVS only)

!*          7.0  CO2_slicing

IF ( (ISENSOR==INST_ID_AIRS.AND.LCO2_DIAG_AIRS).OR.&
   & (ISENSOR==INST_ID_IASI.AND.LCO2_DIAG_IASI) ) THEN

  ALLOCATE(ZTBCLR(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZTBTOT(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZEM5(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZOBS(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZVAROUT(YDGP5%NDLEN,IMXBDY,4))
  ALLOCATE(IC2I(YDGP5%NDLEN,8461)) 
  ALLOCATE(ZTAUSFC(YDGP5%NDLEN,IMXBDY))

  ZPEAKP(:,:,:) = RMDI           
  IPEAKL(:,:,:) = RMDI           
  ZEM5(:,:)     = 1.0_JPRB
  ZVPOBS        = RMDI
  IC2I          = RMDI
  ZOBS          = RMDI

  ICOUNT(:) = 0
  DO IBODY=1,ROBODY%MLNKH2B(YDGP5%NDLEN+1)-1
    JOBS = ROBODY%MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)
    IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN       ! Radiance datum
      ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
      ZBIAS = ZBIAS_PREVIEW(JOBS,JBODY)
      IF(ZOBSV /= RMDI) THEN
        ICOUNT(JOBS)=ICOUNT(JOBS)+1                   ! Count rad. data
        ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)
        ZOBS (JOBS,ICOUNT(JOBS)) = ZOBSV-ZBIAS
        !emissivity atlas is passed for Tskin retrievals to RADTR()
        !through ZEM5. It was filled in RAD1CEMIS() subroutine.
        IF (YDGP5%LS(JOBS,IH) >= RLSTH_EMIS) THEN
          !over land and land-sea mixture, initialize ZEM5 with
          !"dummy" emissivity. It will substitute missing atlas cases
          !for Tskin retrievals, but will be later replaced with
          !dynamic emissivies.
          IF (ISENSOR==MSENSOR_MSG_HR) THEN
            ! IR
            ZEM5(JOBS,ICOUNT(JOBS)) = 0.98_JPRB
          ELSE
            ! MW
          ZEM5(JOBS,ICOUNT(JOBS)) =&
            & 0.55_JPRB * (1.0_JPRB-YDGP5%LS(JOBS,IH)) +&
            & 0.95_JPRB * YDGP5%LS(JOBS,IH)
          ENDIF
        ELSE
          !over sea, set to "old" emissivity (i.e 2.0)
          ZEM5(JOBS,ICOUNT(JOBS))=SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY)
        ENDIF
        IF( YDGP5%LS(JOBS,IH) > RLSTH_ATLAS ) THEN
          ZATLAS_EMIS = SATBODY%DATA(IBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY)
          IF (ZATLAS_EMIS>0.1_JPRB .AND. ZATLAS_EMIS<=1.0_JPRB) THEN
            !use sensible atlas values for Tskin retrievals,
            ZEM5(JOBS,ICOUNT(JOBS)) = ZATLAS_EMIS
          ENDIF
        ENDIF
      ENDIF
    ENDIF
  ENDDO


!*          6.2   Interface to the actual radiation code : RTTOV-9
!*                + CO2 slicing

  IF (.NOT.LECMWF) THEN
    YDGP5%CCF(:,:,IH)  = 0.0_JPRB
    YDGP5%CLWF(:,:,IH) = 0.0_JPRB
    YDGP5%CIWF(:,:,IH) = 0.0_JPRB
  ENDIF

  CALL RADTR_ML(ICOEF,ISENSOR,YDGP5%NDLEN,IMXBDY,ICOUNT,&
    & SATGRP_TABLE(YDSET%GROUP)%NTOPLEVELS,ZVPOBS,&
    & SATGRP_TABLE(YDSET%GROUP)%CLD_RTCALC_ASSIM,&
    & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,&
    & YDGP5, ZQN,ZO3F_UPDATED,&
    & ZPS5,ZTS5_UPDATED(:),ZT2M_TOVS5,ZQ2M_TOVS5,&
    & ZCTOP_TOVS5,ZCAMT_TOVS5,ZEM5,&
    & ZTBCLR, ZTBTOT, ZTAU, ZRADCLDLEV,&
    & POBS=ZOBS, PTAUSFC=ZTAUSFC, PVAROUT=ZVAROUT,&
    & LDCO2SLICING=.TRUE.)

  ZEFF_PTOP(:,3)=ZCTOP_TOVS5
  ZEFF_NE(:,3)=  ZCAMT_TOVS5

  IF (ALLOCATED(ZEM5)) DEALLOCATE(ZEM5)
  IF (ALLOCATED(ZTBCLR)) DEALLOCATE(ZTBCLR)
  IF (ALLOCATED(ZTBTOT)) DEALLOCATE(ZTBTOT)
  IF (ALLOCATED(ZOBS)) DEALLOCATE(ZOBS)
  IF (ALLOCATED(ZVAROUT)) DEALLOCATE(ZVAROUT)
  IF (ALLOCATED(IC2I)) DEALLOCATE(IC2I)
  IF (ALLOCATED(ZTAUSFC)) DEALLOCATE(ZTAUSFC)

ENDIF ! CO2_SLICING

IF (LRTCALC_HRETR(ISENSOR)) THEN

!*          7.1    Various preparations

  ALLOCATE(ZTBCLR(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZTBTOT(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZCLDLEV(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZEM5(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZOBSC(YDGP5%NDLEN,IMXBDY))

  ALLOCATE(ICLDFLG(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZOBS(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZTAUSFC(YDGP5%NDLEN,IMXBDY))
  ALLOCATE(ZPEAKP(YDGP5%NDLEN,IMXBDY,2))
  ALLOCATE(IPEAKL(YDGP5%NDLEN,IMXBDY,2))

  ALLOCATE(IMAGER_CLOUD_FLAG(YDGP5%NDLEN))
  ALLOCATE(I_AER_FLAG(YDGP5%NDLEN))

  ! Temperature on key pressure levels is used in obs-based IR cloud detection
  I_NPLEV=2
  ALLOCATE(ZPPLEV(I_NPLEV))
  ZPPLEV(1:I_NPLEV) = (/ 30000.0, 70000.0 /)
  ALLOCATE(ZTPLEV(YDGP5%NDLEN,I_NPLEV))

  IF (ISENSOR==INST_ID_IASI) THEN    ! Preparing imager cloud detection

    ISENSOR_IMAGER=INST_ID_AVHRR
    I_IMAGER_CHANS=MSENSOR_CHANCOUNT(ISENSOR_IMAGER)
    I_IMAGER_CLUSTERS=7

    ICOUNT_IMAGER(:)=I_IMAGER_CHANS

    ALLOCATE(ZVPOBS_IMAGER(YDGP5%NDLEN,I_IMAGER_CHANS))
    ALLOCATE(ZEM5_IMAGER(YDGP5%NDLEN,I_IMAGER_CHANS))
    ALLOCATE(ZTBCLR_IMAGER(YDGP5%NDLEN,I_IMAGER_CHANS))
    ALLOCATE(ZTBTOT_IMAGER(YDGP5%NDLEN,I_IMAGER_CHANS))
    ALLOCATE(Z_IMAGER_CL_FRACTION(YDGP5%NDLEN,I_IMAGER_CLUSTERS))
    ALLOCATE(Z_IMAGER_CL_MEAN(YDGP5%NDLEN,I_IMAGER_CHANS,I_IMAGER_CLUSTERS))
    ALLOCATE(Z_IMAGER_OV_STDDEV(YDGP5%NDLEN,I_IMAGER_CHANS))

    DO IBODY=1,I_IMAGER_CHANS
      ZVPOBS_IMAGER(:,IBODY)=IBODY
    ENDDO

    ZEM5_IMAGER(:,:)=0.0
    ZTBCLR_IMAGER=RMDI
    ZTBTOT_IMAGER=RMDI
    Z_IMAGER_CL_FRACTION=RMDI
    Z_IMAGER_CL_MEAN=RMDI
    Z_IMAGER_OV_STDDEV=RMDI

  ENDIF


  ZPEAKP(:,:,:) = RMDI           
  IPEAKL(:,:,:) = RMDI           
  ZEM5(:,:)     = 1.0_JPRB
  ZVPOBS        =  RMDI
  ZOBS          = RMDI
  ZOBSC         = RMDI
  ZTBCLR        = RMDI
  ZTBTOT        = RMDI
  ZCLDLEV       = RMDI
  ZTAUSFC       = RMDI
  ICLDFLG       = 0
  I_AER_FLAG(:) = 0
  ZTPLEV        = RMDI

  ICOUNT(:) = 0
  DO IBODY=1,ROBODY%MLNKH2B(YDGP5%NDLEN+1)-1
    JOBS = ROBODY%MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)

    IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN       ! Radiance datum
      IF(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)==20 .AND. &
         & ISENSOR == INST_ID_HIRS ) CYCLE      ! Radiance datum not hirs 20
      ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
      IF(ZOBSV /= RMDI) THEN
        ICOUNT(JOBS)=ICOUNT(JOBS)+1                     ! Count rad. data
        ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)
        ZEM5  (JOBS,ICOUNT(JOBS))=SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY)  ! Emissivity
        ZBIAS                    =ZBIAS_PREVIEW(JOBS,JBODY)
        ZOBS  (JOBS,ICOUNT(JOBS))=ZOBSV
        ZOBSC (JOBS,ICOUNT(JOBS))=ZOBSV-ZBIAS

!* to avoid mismatch between preset emissivities and land/sea flag b/w loops
        IF (ZEM5(JOBS,ICOUNT(JOBS)) > 1.0_JPRB .AND. YDGP5%LS(JOBS,IH) >= 0.01_JPRB) THEN
          ZEM5(JOBS,ICOUNT(JOBS))=1.0_JPRB
          ROBODY%DATA(IBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT)=999.0_JPRB
        ENDIF
      ENDIF
    ENDIF
  ENDDO


!*          7.2.1  Interface to the actual radiation code : RTTOV

  IF (.NOT.LECMWF) THEN
    YDGP5%CCF(:,:,IH)  = 0.0_JPRB
    YDGP5%CLWF(:,:,IH) = 0.0_JPRB
    YDGP5%CIWF(:,:,IH) = 0.0_JPRB
  ENDIF

  CALL RADTR_ML(ICOEF,ISENSOR,YDGP5%NDLEN,IMXBDY,ICOUNT,&
    & SATGRP_TABLE(YDSET%GROUP)%NTOPLEVELS,ZVPOBS,&
    & SATGRP_TABLE(YDSET%GROUP)%CLD_RTCALC_SCREEN,&
    & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,&
    & YDGP5, ZQN,ZO3F_UPDATED,&
    & ZPS5,ZTS5_UPDATED(:),ZT2M_TOVS5,ZQ2M_TOVS5,&
    & ZCTOP_TOVS5,ZCAMT_TOVS5,ZEM5,&
    & ZTBCLR, ZTBTOT, ZTAU, ZRADCLDLEV,&
    & PCLDLEV=ZCLDLEV, PTAUSFC=ZTAUSFC)

  IF (LECMWF .AND. ISENSOR==INST_ID_IASI) THEN   ! Forward modelling of collocated imager data

    ALLOCATE(ZTAU_IMAGER(YDGP5%NDLEN,I_IMAGER_CHANS,YDGP5%NFLEVG+1))
    ALLOCATE(ZRADCLDLEV_IMAGER(YDGP5%NDLEN,I_IMAGER_CHANS,YDGP5%NFLEVG+1))

    CALL RADTR_ML(ICOEF_COLLOC,ISENSOR_IMAGER,YDGP5%NDLEN,&
      & I_IMAGER_CHANS,ICOUNT_IMAGER,&
      & SATGRP_TABLE(YDSET%GROUP)%NTOPLEVELS,ZVPOBS_IMAGER,&
      & .FALSE.,&! There is no AVHRR complex cloud at the moment
      & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,&
      & YDGP5, ZQN, ZO3F_UPDATED,&
      & ZPS5,ZTS5_UPDATED(:),ZT2M_TOVS5,ZQ2M_TOVS5,&
      & ZCTOP_TOVS5,ZCAMT_TOVS5,ZEM5_IMAGER,&
      & ZTBCLR_IMAGER, ZTBTOT_IMAGER, ZTAU_IMAGER, ZRADCLDLEV_IMAGER)

  ENDIF

!*          7.2.8 Estimation of Jacobian peak level 

  IF(LECMWF)THEN
    DO JOBS = 1,YDGP5%NDLEN
      CALL JACOBIAN_PEAK(ISENSOR, IMXBDY,&
        & NINT(ZVPOBS(JOBS,:)),YDGP5%NFLEVG,&
        & ZTAU(JOBS,:,1:YDGP5%NFLEVG),&
        & YDGP5%PRESF(JOBS,:,IH), ZPEAKP(JOBS,:,:), IPEAKL(JOBS,:,:) )
    ENDDO

    ICOUNT(:) = 0
    DO IBODY=1,ROBODY%MLNKH2B(YDGP5%NDLEN+1)-1
      JOBS = ROBODY%MBODYJOBS(IBODY)
      IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN             ! Radiance datum
        ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1

          SATBODY%DATA(IBODY,SATBODY%JACOBIAN_PEAK_AT_BODY)=ZPEAKP(JOBS,ICOUNT(JOBS),1)
          SATBODY%DATA(IBODY,SATBODY%JACOBIAN_PEAKL_AT_BODY)=IPEAKL(JOBS,ICOUNT(JOBS),1)
          SATBODY%DATA(IBODY,SATBODY%JACOBIAN_HPEAK_AT_BODY)=ZPEAKP(JOBS,ICOUNT(JOBS),2)
          SATBODY%DATA(IBODY,SATBODY%JACOBIAN_HPEAKL_AT_BODY)=IPEAKL(JOBS,ICOUNT(JOBS),2)    
        ENDIF
      ENDIF
    ENDDO
  ENDIF


!*          7.2.3 AIRS cloud detection using band-ranked channels 

  IF ((ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR. ISENSOR == INST_ID_CRIS) ) THEN 
    DO JOBS = 1,YDGP5%NDLEN

      IMINLEV(:) = MAXLOC( YDGP5%PRESF(JOBS,:,IH) ,&
        & MASK =  (YDGP5%PRESF(JOBS,:,IH)/100.0_JPRB < 200._JPRB) )

      IF (ANY(YDGP5%PRESF(JOBS,:,IH)/100.0_JPRB > 900._JPRB)) THEN
        IMAXLEV(:) = MINLOC( YDGP5%PRESF(JOBS,:,IH) ,&
          & MASK =  (YDGP5%PRESF(JOBS,:,IH)/100.0_JPRB > 900._JPRB) )
      ELSE
        IMAXLEV(1) = YDGP5%NFLEVG+1
      ENDIF

      IF (LECMWF .AND. ISENSOR==INST_ID_IASI) THEN

        Z_IMAGER_CL_FRACTION(JOBS,1) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL1_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_FRACTION(JOBS,2) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL2_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_FRACTION(JOBS,3) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL3_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_FRACTION(JOBS,4) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL4_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_FRACTION(JOBS,5) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL5_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_FRACTION(JOBS,6) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL6_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_FRACTION(JOBS,7) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL7_AT_COLLOCATED_IMAGER_INFORMATION)

        Z_IMAGER_CL_MEAN(JOBS,2,1) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL1_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,2,2) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL2_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,2,3) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL3_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,2,4) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL4_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,2,5) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL5_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,2,6) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL6_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,2,7) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL7_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,3,1) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL1_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,3,2) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL2_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,3,3) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL3_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,3,4) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL4_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,3,5) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL5_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,3,6) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL6_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_CL_MEAN(JOBS,3,7) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL7_AT_COLLOCATED_IMAGER_INFORMATION)

        Z_IMAGER_OV_STDDEV(JOBS,2) = SATHDR%DATA(JOBS,SATHDR%AVHRR_STDDEV_IR_AT_COLLOCATED_IMAGER_INFORMATION)
        Z_IMAGER_OV_STDDEV(JOBS,3) = SATHDR%DATA(JOBS,SATHDR%AVHRR_STDDEV_IR2_AT_COLLOCATED_IMAGER_INFORMATION)

        CALL IMAGER_CLOUD_DETECT( ISENSOR,&
              & I_IMAGER_CHANS,&
              & I_IMAGER_CLUSTERS,&
              & IMAGER_CLOUD_FLAG(JOBS),&
              & Z_IMAGER_CL_FRACTION(JOBS,:),&
              & Z_IMAGER_CL_MEAN(JOBS,:,:),&
              & Z_IMAGER_OV_STDDEV(JOBS,:),&
              & ZTBCLR_IMAGER(JOBS,:) )

      ELSE

        IMAGER_CLOUD_FLAG(JOBS)=0_JPIM

      ENDIF

      CALL CLOUD_DETECT(ISENSOR, IMXBDY,&
        & NINT(ZVPOBS(JOBS,:)),&
        & ZTBCLR(JOBS,:),ZOBSC(JOBS,:),&
        & ZCLDLEV(JOBS,:),ICLDFLG(JOBS,:),IMINLEV(1), IMAXLEV(1),&
        & IMAGER_CLOUD_FLAG(JOBS))

      IF ( YDGP5 % LS(JOBS,IH) >= 0.5_JPRB ) THEN

! When over land, potentially override the outcome of the departure-based
! cloud detection by that of the observation-based scheme.

! We need to interpolate model temperature to key pressure levels for
! the observation-based cloud detection:

        DO JPLEV=1,I_NPLEV
          IF (YDGP5 % PRESF(JOBS,YDGP5%NFLEVG,IH)<ZPPLEV(JPLEV)) THEN  ! Bottom level is above PLEV
              ZTPLEV(JOBS,JPLEV) = YDGP5 % TF(JOBS,YDGP5%NFLEVG,IH)
          ELSE
            IUPPER=1
            DO WHILE (YDGP5 % PRESF(JOBS,IUPPER,IH)<ZPPLEV(JPLEV))
              IUPPER=IUPPER+1
            ENDDO
            IUPPER=IUPPER-1
            ZTPLEV(JOBS,JPLEV) = YDGP5 % TF(JOBS,IUPPER,IH) + &
                 & (YDGP5 % TF(JOBS,IUPPER+1,IH) - YDGP5 % TF(JOBS,IUPPER,IH)) * &
                 & (ZPPLEV(JPLEV) - YDGP5 % PRESF(JOBS,IUPPER,IH)) / &
                 & (YDGP5 % PRESF(JOBS,IUPPER+1,IH) - YDGP5 % PRESF(JOBS,IUPPER,IH))
          ENDIF
        ENDDO

        IMINLEV(:) = MAXLOC( YDGP5%PRESF(JOBS,:,IH) ,&
          & MASK =  (YDGP5%PRESF(JOBS,:,IH)/100.0_JPRB < 400._JPRB) )

        IMAXLEV(:) = MAXLOC( YDGP5%PRESF(JOBS,:,IH) ,&
          & MASK =  (YDGP5%PRESF(JOBS,:,IH)/100.0_JPRB < 600._JPRB) )

        CALL OBS_BASED_CLOUD_DETECT(ISENSOR, IMXBDY, &
          & NINT(ZVPOBS(JOBS,:)),                    &
          & IMAGER_CLOUD_FLAG(JOBS),                 &
          & ZLAT(JOBS),                              &
          & ZOBS(JOBS,:),                            &
          & Z_IMAGER_OV_STDDEV(JOBS,2),              &
          & ZTPLEV(JOBS,1),                          &
          & ZTPLEV(JOBS,2),                          &
          & ZCLDLEV(JOBS,:),                         &
          & IMINLEV(1), IMAXLEV(1),                  &
          & ICLDFLG(JOBS,:) )

      ENDIF
        
        IF(LECMWF) THEN
           CALL AEROSOL_DETECT(ISENSOR, IMXBDY,&
             & NINT(ZVPOBS(JOBS,:)),ZOBS(JOBS,:),&
             & I_AER_FLAG(JOBS))
        ENDIF

    ENDDO
  ENDIF
  IF(((ISENSOR == INST_ID_AIRS) .AND. LCO2_DIAG_AIRS).OR.&
    &((ISENSOR == INST_ID_IASI) .AND. LCO2_DIAG_IASI)) THEN
    SELECT CASE (ISENSOR)
    CASE (INST_ID_AIRS)
      ICHANSURF=787
    CASE (INST_ID_IASI)
      ICHANSURF=867
    END SELECT
    ICOUNT(:) = 0
    DO IBODY=1,ROBODY%MLNKH2B(YDGP5%NDLEN+1)-1
      JOBS = ROBODY%MBODYJOBS(IBODY)
      IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN
        ICHAN = NINT(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)) ! Chan number from body
        ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1
          IF ((ICHAN == ICHANSURF) .AND. (ICLDFLG(JOBS,ICOUNT(JOBS)) == 0)) THEN
            ZEFF_PTOP(JOBS,3) = 500._JPRB
            ZEFF_NE(JOBS,3) = 0._JPRB
          ENDIF
        ENDIF
      ENDIF
    ENDDO
  ENDIF

!*          7.2.5 HIRS cloud detection  

  IF (ISENSOR == INST_ID_HIRS .AND. .NOT. SATGRP_TABLE(YDSET%GROUP)%CLD_RTCALC_ASSIM) THEN
    LLP=.TRUE.

    DO JOBS = 1,YDGP5%NDLEN
      LLCHANMISS=.FALSE.
      DO ICHAN=1,15
        IF(NINT(ZVPOBS(JOBS,ICHAN))/=ICHAN) LLCHANMISS=.TRUE.
      ENDDO
      IF(.NOT.LLCHANMISS)THEN
        CALL HIRS_CLD(IMXBDY,ZOBSC(JOBS,:)-ZTBCLR(JOBS,:),&
          &            YDGP5%T0(JOBS,IH), ICLDFLG(JOBS,:))
      ELSEIF (LLP) THEN
        WRITE(NULERR,*)'HRETR-WARNING: At least one missing channel for HIRS cloud detect'
        LLP=.FALSE.
      ENDIF
    ENDDO
  ENDIF
!*          6.2.6 IRAS cloud detection

  IF (ISENSOR == INST_ID_IRAS) THEN
    LLP=.TRUE.
    DO JOBS = 1,YDGP5%NDLEN
      LLCHANMISS=.FALSE.
      DO ICHAN=1,15
        IF(NINT(ZVPOBS(JOBS,ICHAN))/=ICHAN) LLCHANMISS=.TRUE.
      ENDDO
      IF(.NOT.LLCHANMISS)THEN
        CALL IRAS_CLD(IMXBDY,ZOBSC(JOBS,:)-ZTBCLR(JOBS,:),&
          &            YDGP5%T0(JOBS,IH), ICLDFLG(JOBS,:))
      ELSEIF (LLP) THEN
        WRITE(NULERR,*)'HRETR-WARNING: At least one missing channel for IRAS cloud detect'
        LLP=.FALSE.
      ENDIF
    ENDDO
  ENDIF

!*          6.2.7 HIRS, AIRS and IASI cloud parameter estimation                        

  IF(LTOVSCV .AND. LCLDSINK) THEN
    IF (      ISENSOR == INST_ID_AIRS&
      &   .OR. ISENSOR == INST_ID_IASI&
      &   .OR. ISENSOR == INST_ID_CRIS&
      &   .OR. ISENSOR == INST_ID_HIRS&
      &   .OR. ISENSOR == INST_ID_IRAS&
      &   .OR. ISENSOR == INST_ID_SEVIRI   ) THEN
      DO JOBS = 1,YDGP5%NDLEN

        CALL CLOUD_ESTIMATE(YDGP5%NFLEVG,ISENSOR, IMXBDY,&
          & NINT(ZVPOBS(JOBS,:)),YDGP5%NFLEVG+1,&
          & ZTBCLR(JOBS,:),ZOBSC(JOBS,:),ZRADCLDLEV(JOBS,:,:),&
          & YDGP5%PRESF(JOBS,:,IH), ZEFF_PTOP(JOBS,2), ZEFF_NE(JOBS,2) )

!        reset dodgey cloud parameters to avoid their use in cloud analysis
        IF(        ZTS5_UPDATED(JOBS) <= 275.0_JPRB .OR.&
          &      YDGP5%LS(JOBS,IH) >= 0.01_JPRB .OR.&
          &      ZEFF_PTOP(JOBS,2) > 900.0_JPRB .OR.&
          &      ZEFF_PTOP(JOBS,2) < 100.0_JPRB .OR.&
          &      ABS( ZEFF_PTOP(JOBS,2)-ZPS5(JOBS)/100.0_JPRB) < 100.0_JPRB .OR.&
          &      ZEFF_NE(JOBS,2) > 1.0_JPRB .OR.&
          &      ZEFF_NE(JOBS,2) < 0.0_JPRB) THEN
          ZEFF_NE(JOBS,2) = MIN (ZEFF_NE(JOBS,2),0.98_JPRB) !thus can't be overcast and used
        ENDIF

      ENDDO
    ENDIF

    IF (ISENSOR == INST_ID_SEVIRI) THEN
      DO JOBS = 1,YDGP5%NDLEN
        IF (ZEFF_NE(JOBS,2) > 0.99_JPRB .AND. ZEFF_NE(JOBS,2) <=1.0_JPRB ) THEN 
          SATHDR%DATA(JOBS, SATHDR%ASR_PCLOUDY_HIGH_AT_RADIANCE)=101
          ROBHDR%DATA(JOBS,ROBHDR%REPORT_EVENT1_AT_HDR) = &
            & ZCHEV1( ROBHDR%DATA(JOBS,ROBHDR%REPORT_EVENT1_AT_HDR),NR1EVENT%OVERCAST_IR)
        ENDIF
      ENDDO
    ENDIF
  ENDIF

!*          7.3.1   Save departures to ODB

  ICOUNT(:) = 0
  DO IBODY=1,ROBODY%MLNKH2B(YDGP5%NDLEN+1)-1
    JOBS = ROBODY%MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)
    IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN ! Radiance datum
      IF(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY) == 20 .AND. &
        & ISENSOR == INST_ID_HIRS ) CYCLE      ! Radiance datum not hirs 20
      ICHAN = NINT(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)) ! Chan number from body
      ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
      IF(ZOBSV /= RMDI) THEN
        ICOUNT(JOBS)=ICOUNT(JOBS)+1                         ! Count rad. data
        ZBIAS=ZBIAS_PREVIEW(JOBS,JBODY)
        ZCLROER = ROBODY%DATA(IBODY,ROBODY%OBS_ERROR_AT_ERRSTAT) ! original (clear-sky) observation error
        IF(ZBIAS /= RMDI) THEN
          IF(ZTBTOT(JOBS,ICOUNT(JOBS)) /= RMDI)&
            & SATBODY%DATA(IBODY,SATBODY%CLD_FG_DEPAR_AT_RADIANCE_BODY)=ZOBSV-ZTBTOT(JOBS,ICOUNT(JOBS))-ZBIAS
          IF(ZTBCLR(JOBS,ICOUNT(JOBS)) /= RMDI)&
            & SATBODY%DATA(IBODY,SATBODY%TBCLEAR_AT_RADIANCE_BODY)=ZTBCLR(JOBS,ICOUNT(JOBS))
          IF(ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR.&
            &  ISENSOR == INST_ID_CRIS ) THEN
            SATBODY%DATA(IBODY,SATBODY%RANK_CLD_AT_RADIANCE_BODY)=ZCLDLEV(JOBS,ICOUNT(JOBS))
          ENDIF

          IF(LECMWF .AND.(ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR.&
            &  ISENSOR == INST_ID_CRIS)) THEN

            IF(I_AER_FLAG(JOBS) == 1) THEN
              IF (.NOT. LMONITOR_OBSTATFC) THEN
                ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(IBODY, &
                  & ROBODY%DATUM_STATUS_AT_BODY))
                ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(IBODY, &
                  & ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%CONTAM_AEROSOL_FLAG)
              ENDIF
            ENDIF
          ENDIF

          IF(ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR.&
            &  ISENSOR == INST_ID_CRIS .OR.&
            &  ISENSOR == INST_ID_HIRS .OR. ISENSOR == INST_ID_IRAS) THEN

            IF(LTOVSCV .AND. LCLDSINK) THEN
              IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 .AND. (ZEFF_NE(JOBS,2) <= 0.99_JPRB&
                & .OR. (ISENSOR == INST_ID_AIRS .AND. ICHAN > 1000)&
                & .OR. (ISENSOR == INST_ID_HIRS .AND. ICHAN > 8)&
                & .OR. (ISENSOR == INST_ID_IASI .AND. ICHAN > 1000)&
                & .OR. (ISENSOR == INST_ID_CRIS .AND. ICHAN > 560)&
                & .OR. (ISENSOR == INST_ID_IRAS .AND. ( ICHAN > 9 .OR. ICHAN == 8 )) )) THEN
                IF (.NOT. LMONITOR_OBSTATFC) THEN
                  ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = &
                    & ZCHSTAT_REJECT( ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                  ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
                    & ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%CONTAM_CLD_FLAG)
                ENDIF
              ENDIF

            ELSEIF (ISENSOR == INST_ID_IASI .AND. SATGRP_TABLE(YDSET%GROUP)%CLD_RTCALC_ASSIM&
                    & .AND. LALLSKY_IASI_BACK(ICHAN)) THEN 

              ! AJGDB this needs to be merged with the above so cldsink & allsky channels are compatible

              ! IASI all-sky channels - currently incompatible with cloud sink variable (AJGDB why?)
              IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 .OR. ICLDFLG(JOBS,ICOUNT(JOBS)) == -1) THEN 

                IF (ICLDFLG(JOBS,ICOUNT(JOBS)) == 1)&! cloudy obs
                  & ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
                  & ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
                  & ND1EVENT%CONTAM_CLD_FLAG)
                
                IF (ICLDFLG(JOBS,ICOUNT(JOBS)) == -1)&! aerosol-affected obs
                  & ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
                  & ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
                  & ND1EVENT%CONTAM_AEROSOL_FLAG)

              ENDIF

              ! Model cloud flag set to true when ZTBCLR - ZTBTOT greater than a chosen fraction of original obs error.
              ! Here fraction set to 0.04, chosen to make threshold equal to 0.08 K for humidity channels
              ! which seems to ensure similar amount of cloudy data as in observations
              LLMCLD = ZTBCLR(JOBS,ICOUNT(JOBS)) - ZTBTOT(JOBS,ICOUNT(JOBS)) > 0.04_JPRB*ZCLROER
              IF (LLMCLD) ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
                  & ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
                  & ND1EVENT%MODEL_CLD_FLAG)

              ! Symmetric obs error inflation: larger obs error for cloudy obs or cloudy modelobs
              IF ( ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 .OR. ICLDFLG(JOBS,ICOUNT(JOBS)) == -1 .OR. LLMCLD ) THEN

                ROBODY%DATA(IBODY,ROBODY%OBS_ERROR_AT_ERRSTAT) = 5.0_JPRB ! Obs error (see RAD1COBE)
                ROBODY%DATA(IBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT) = 5.0_JPRB ! Final error

                ! VarQC
                ! prior probabability of gross error set to 0.5 for cloudy model-obs in all-sky channels
                !RAQC_RAD1C(MSENSOR_IASI,ICHAN)=0.50_JPRB 
                    
              ENDIF

            ELSE

              IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 ) THEN
                IF (.NOT. LMONITOR_OBSTATFC) THEN
                  ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = &
                    & ZCHSTAT_REJECT( ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                  ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
                    & ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY), ND1EVENT%CONTAM_CLD_FLAG)
                ENDIF
              ENDIF

! below addition to be considered, for consistency with all-sky route
!IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == -1 ) THEN
!  IF (.NOT. LMONITOR_OBSTATFC) THEN
!    ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = &
! & ZCHSTAT_REJECT( ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
!    ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
! & ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%CONTAM_AEROSOL_FLAG)
!  ENDIF
!ENDIF

            ENDIF                

              IF ((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS) THEN
                IF((ZEFF_NE(JOBS,3)==0._JPRB) .OR. (YDGP5%LS(JOBS,IH) >= 0.1_JPRB) .OR.&
                  & (ZEFF_PTOP(JOBS,3)<600_JPRB) .OR. (ZEFF_PTOP(JOBS,3)>950_JPRB)) THEN
                    ! Nothing, we are in the case we do not want to modify anything
                  SATHDR%DATA(JOBS,SATHDR%CLDPTOP_AT_RADIANCE(2))= 500._JPRB
                  SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(2))= 0._JPRB
                ELSE
                  SATHDR%DATA(JOBS,SATHDR%CLDPTOP_AT_RADIANCE(2))=ZEFF_PTOP(JOBS,3)
                  SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(2))=ZEFF_NE(JOBS,3)
                  IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1) THEN
                    ! White-list activation of cloud-affected radiance
                    ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
                      & ZCHEV1(ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
& ND1EVENT%ASSIM_CLD_FLAG)
                    ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY)&
&  = ZCHSTAT_UNREJECT(ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                  ENDIF
                ENDIF
              ENDIF

              IF ((ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI) THEN
                IF (SATHDR%DATA(JOBS,SATHDR%CLDCOVER_AT_RADIANCE) < 100) THEN
                  ZEFF_PTOP(JOBS,3) = 500._JPRB
                  ZEFF_NE(JOBS,3) = 0._JPRB
                  SATHDR%DATA(JOBS,SATHDR%CLDPTOP_AT_RADIANCE(2))=ZEFF_PTOP(JOBS,3)
                  SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(2))=ZEFF_NE(JOBS,3)
                ELSE
                  IF((ZEFF_NE(JOBS,3)<1._JPRB) .OR.&
                    & (ZEFF_PTOP(JOBS,3)<650_JPRB) .OR. (ZEFF_PTOP(JOBS,3)>900_JPRB).OR.&
                    & (YDGP5%LS(JOBS,IH) >= 0.1_JPRB) .OR.&! land
                    & ((YDGP5%LS(JOBS,IH) < 0.1_JPRB).AND.(ZTS5_UPDATED(JOBS) < 275.))) THEN  ! sea ice
                    SATHDR%DATA(JOBS,SATHDR%CLDPTOP_AT_RADIANCE(2))= 500._JPRB
                    SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(2))= 0._JPRB
                  ELSE
                    SATHDR%DATA(JOBS,SATHDR%CLDPTOP_AT_RADIANCE(2))=ZEFF_PTOP(JOBS,3)
                    SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(2))=ZEFF_NE(JOBS,3)
                    IF (ICHAN >= 323) THEN
                      ! Nothing, we are in the case we do not want to modify anything
                    ELSE
                      IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1) THEN
                        ! White-list activation of cloud-affected radiance
                        ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) =&
                          & ZCHEV1(ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%ASSIM_CLD_FLAG)
                        ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY)&
&  = ZCHSTAT_UNREJECT(ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                      ENDIF
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF

            SATBODY%DATA(IBODY,SATBODY%TAUSFC_AT_RADIANCE_BODY)= ZTAUSFC(JOBS,ICOUNT(JOBS))
          ENDIF
        ENDIF

        IF(ISENSOR == INST_ID_SEVIRI ) THEN
          IF(LTOVSCV .AND. LCLDSINK) THEN
            IF ( ZEFF_NE(JOBS,2) <= 0.99_JPRB )THEN
              ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY) = ROBODY%DATA(IBODY+1,ROBODY%OBSVALUE_AT_BODY) 
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDIF
  ENDDO

! 2: effective cloud parameters from the 2D-cost function (HIRS/AIRS/IASI)

  IF(LTOVSCV .AND. LCLDSINK) THEN
    IF(ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR.&
      & ISENSOR == INST_ID_HIRS .OR. ISENSOR == INST_ID_IRAS .OR.&
      & ISENSOR == INST_ID_SEVIRI  .OR. ISENSOR == INST_ID_CRIS ) THEN
      DO JOBS = 1,YDGP5%NDLEN
        IF (ZEFF_PTOP(JOBS,2) /= RMDI .OR. ZEFF_PTOP(JOBS,3) /= RMDI) THEN
          SATHDR%DATA(JOBS,SATHDR%CLDPTOP_AT_RADIANCE(1)) = ZEFF_PTOP(JOBS,1)
          SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(1)) = ZEFF_NE(JOBS,1)
          SATHDR%DATA(JOBS,SATHDR%CLDPTOP_AT_RADIANCE(2)) = ZEFF_PTOP(JOBS,2)
          SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(2)) = ZEFF_NE(JOBS,2)
          SATHDR%DATA(JOBS,SATHDR%CLDPTOP_AT_RADIANCE(3)) = ZEFF_PTOP(JOBS,3)
          SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(3)) = ZEFF_NE(JOBS,3)
        ENDIF
      ENDDO
    ENDIF
    IF (ISENSOR==INST_ID_IASI) THEN
      DO JOBS=1,YDGP5%NDLEN
        SATHDR%DATA(JOBS,SATHDR%AVHRR_FG_IR1_AT_COLLOCATED_IMAGER_INFORMATION)     = ZTBCLR_IMAGER(JOBS,2)
        SATHDR%DATA(JOBS,SATHDR%AVHRR_FG_IR2_AT_COLLOCATED_IMAGER_INFORMATION)     = ZTBCLR_IMAGER(JOBS,3)
        SATHDR%DATA(JOBS,SATHDR%AVHRR_CLOUD_FLAG_AT_COLLOCATED_IMAGER_INFORMATION) = IMAGER_CLOUD_FLAG(JOBS)
      ENDDO
    ENDIF
  ENDIF
  IF(((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS).OR.&
    & ((ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI)) THEN
    DO JOBS = 1,YDGP5%NDLEN
      IF (ZEFF_PTOP(JOBS,2) /= RMDI .OR. ZEFF_PTOP(JOBS,3) /= RMDI) THEN
        SATHDR%DATA(JOBS,SATHDR%CLDPTOP_AT_RADIANCE(1)) = ZEFF_PTOP(JOBS,1)
        SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(1)) = ZEFF_NE(JOBS,1)
        SATHDR%DATA(JOBS,SATHDR%CLDPTOP_AT_RADIANCE(3)) = ZEFF_PTOP(JOBS,3)
        SATHDR%DATA(JOBS,SATHDR%CLDNE_AT_RADIANCE(3)) = ZEFF_NE(JOBS,3)
      ENDIF
    ENDDO
  ENDIF


  IF (ALLOCATED(ZEM5))                 DEALLOCATE(ZEM5)
  IF (ALLOCATED(ZVPOBS))               DEALLOCATE(ZVPOBS)
  IF (ALLOCATED(ZOBSC))                DEALLOCATE(ZOBSC)
  IF (ALLOCATED(ZTBCLR))               DEALLOCATE(ZTBCLR)
  IF (ALLOCATED(ZTBTOT))               DEALLOCATE(ZTBTOT)
  IF (ALLOCATED(ZTAU))                 DEALLOCATE(ZTAU)
  IF (ALLOCATED(ZRADCLDLEV))           DEALLOCATE(ZRADCLDLEV)
  IF (ALLOCATED(ZCLDLEV))              DEALLOCATE(ZCLDLEV)
  IF (ALLOCATED(ICLDFLG))              DEALLOCATE(ICLDFLG)
  IF (ALLOCATED(ZTAUSFC))              DEALLOCATE(ZTAUSFC)
  IF (ALLOCATED(ZVPOBS_IMAGER))        DEALLOCATE(ZVPOBS_IMAGER)
  IF (ALLOCATED(ZEM5_IMAGER))          DEALLOCATE(ZEM5_IMAGER)
  IF (ALLOCATED(ZTBCLR_IMAGER))        DEALLOCATE(ZTBCLR_IMAGER)
  IF (ALLOCATED(ZTBTOT_IMAGER))        DEALLOCATE(ZTBTOT_IMAGER)
  IF (ALLOCATED(ZTAU_IMAGER))          DEALLOCATE(ZTAU_IMAGER)
  IF (ALLOCATED(ZRADCLDLEV_IMAGER))    DEALLOCATE(ZRADCLDLEV_IMAGER)
  IF (ALLOCATED(IMAGER_CLOUD_FLAG))    DEALLOCATE(IMAGER_CLOUD_FLAG)
  IF (ALLOCATED(Z_IMAGER_CL_FRACTION)) DEALLOCATE(Z_IMAGER_CL_FRACTION)
  IF (ALLOCATED(Z_IMAGER_CL_MEAN))     DEALLOCATE(Z_IMAGER_CL_MEAN)
  IF (ALLOCATED(Z_IMAGER_OV_STDDEV))   DEALLOCATE(Z_IMAGER_OV_STDDEV)
  IF (ALLOCATED(I_AER_FLAG))           DEALLOCATE(I_AER_FLAG)
  IF (ALLOCATED(ZPPLEV))               DEALLOCATE(ZPPLEV)
  IF (ALLOCATED(ZTPLEV))               DEALLOCATE(ZTPLEV)


ENDIF ! IF (LRTCALC_HRETR(ISENSOR)) THEN ...

IF (ALLOCATED(ZVPOBS)) DEALLOCATE(ZVPOBS)

! FOR AVERAGED OBS. CHECK STANDARD DEVIATION
IF( .NOT.LECMWF .AND. ISENSOR == INST_ID_ATMS ) THEN
  CALL SAT_AVG_STDEV_FILTER(ROBODY,SATBODY,&
                          & JOBS,ISENSOR)
ENDIF

IF(ALLOCATED(ZPS5))       DEALLOCATE(ZPS5)
IF(ALLOCATED(ZTAU))       DEALLOCATE(ZTAU)
IF(ALLOCATED(ZRADCLDLEV)) DEALLOCATE(ZRADCLDLEV)
IF(ALLOCATED(ZTQOPP5))    DEALLOCATE(ZTQOPP5)
IF(ALLOCATED(ZPRES))      DEALLOCATE(ZPRES)
IF(ALLOCATED(ZVPOBS))     DEALLOCATE(ZVPOBS)
IF(ALLOCATED(ZVARBC))     DEALLOCATE(ZVARBC)
IF(ALLOCATED(ZXPRED))     DEALLOCATE(ZXPRED)
IF(ALLOCATED(IXVARBC))    DEALLOCATE(IXVARBC)
IF(ALLOCATED(ZTBCLR))     DEALLOCATE(ZTBCLR)
IF(ALLOCATED(ZPEAKP))     DEALLOCATE(ZPEAKP)
IF(ALLOCATED(IPEAKL))     DEALLOCATE(IPEAKL)
IF(ALLOCATED(ZTBTOT))     DEALLOCATE(ZTBTOT)
IF(ALLOCATED(ZEM5))       DEALLOCATE(ZEM5)
IF(ALLOCATED(ZOBS))       DEALLOCATE(ZOBS)
IF(ALLOCATED(ZVAROUT))    DEALLOCATE(ZVAROUT)
IF(ALLOCATED(IC2I))       DEALLOCATE(IC2I)
IF(ALLOCATED(ZCLDLEV))    DEALLOCATE(ZCLDLEV)
IF(ALLOCATED(ZOBSC))      DEALLOCATE(ZOBSC)
IF(ALLOCATED(ICLDFLG))    DEALLOCATE(ICLDFLG)
IF(ALLOCATED(ZTAUSFC))   DEALLOCATE(ZTAUSFC)

IF (LHOOK) CALL DR_HOOK('HRETR_RAD',1,ZHOOK_HANDLE)

END SUBROUTINE HRETR_RAD
