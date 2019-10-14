SUBROUTINE MWAVE_EMIS (ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                     & KOBS, KLEV, KMAXCHANNELS, &     ! in    : dimensions       
                     & yd_mwave_phys_fw, yd_mwave_rad, YDGP5, YDVARBC) ! in/out2 d/3d fields, FW

!**** Observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Call RTTOV-interface of observation operator

!     MWAVE_EMIS is called from MWAVE_SCREEN (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Recoded to outsource phys operators to CALLPAR and 
!                               Use new F90   types
!     21-Nov-2007     A. Geer   RTTOV9 compatible
!     16-Apr-2008    Alan Geer  Extension to multiple sensors
!     23-Sep-2008    Alan Geer  Initialisations now done in ec_phys; code is now
!                               diffable with ad and tl versions.
!     09 Mar  2009    W. Bell   Add azimuth angles for windsat-like sensors
!     10-Jun-2009    Alan Geer  Per-channel status flag; normalised polarisation 
!                               difference calculated at 19 and 37 GHz.
!     16-Dec-2009     F. Karbou Surface emissivity estimation
!     11-Aug-2010    Alan Geer  Revised observation & profile indexing
!     01-Feb-2013    F.Baordo  New emis implementation within rttov_scatt
!     01-Apr-2013    F.Baordo  Assign Emissivity from mwave_assign_emis function
!     09-Aug-2013    Alan Geer MHS; sea-ice
!     10-Feb-2014    Alan Geer  Optional M. Kazumori azimuth scheme
!     18-Feb-2014    Alan Geer  Cleaner more maintainable emissivity assignments
!     19-Nove-2014   C. Lupu    Updates to sensors and platform lists from rttov_consts
!     03-Jun-2014    Niels Bormann  ATMS all-sky
!     21-Nov-2014    H. Lawrence Add MWHS-2
!     06-Oct-2014    Alan Geer  Extend to possible snow situations
!     13-Jan-2015    Alan Geer  Variable zenith angles for Windsat and GMI
!     28-Jul-2015    Alan Geer  Pre-OOPS cleaning: main VarBC work moved to hop
!     15-Jun-2016    P. Weston  Add support for AMSU-A all sky over land
!     14-Oct-2016    P. Weston  Relax missing emissivity check for high peaking channels, use dummy emissivity instead
!     28-Feb-2017    C. Lupu RTTOV 12.1 updates

!**** MODULES      

!* KIND     
USE PARKIND1,   ONLY: JPIM, JPRB
USE YOMHOOK ,   ONLY: LHOOK, DR_HOOK
USE VARBC_CLASS, ONLY : CLASS_VARBC

!* IFS
USE YOMMWAVE,   ONLY: MWAVE_PHYS_TYPE, MWAVE_RAD_TYPE, MWAVE_ID, &
                    & MWAVE_LAND, MWAVE_SERIOUS, IDEMIS_ASSIGN, MWAVE_EM_RET_FAILURE, MWAVE_TAU, &
                    & EMIS_FROM_ATLAS, EMIS_FROM_RETRIEVAL_AND_ATLAS,  &
                    & MWAVE_SEA_ICE_ASSIM, MWAVE_SNOW_ASSIM, MWAVE_CHAN_MIDATMOS
USE PARMWAVE,   ONLY: RMISSING_ANGLE, IMWAVE_CFRAC, RMWAVE_NO_EMIS 
USE YOMCST  ,   ONLY: RG
USE RTTOV_CONST,    ONLY: INST_ID_SSMIS, INST_ID_MHS, INST_ID_MWHS2, INST_ID_ATMS, INST_ID_AMSUA, INST_ID_SAPHIR
USE YOMANCS,    ONLY: RMDI, NMDI
USE YOMCOCTP,   ONLY: NSSMI
USE YOMVAR,     ONLY: LVARBC
USE GOM_PLUS, ONLY: TYPE_GOM_PLUS
USE VARBC_PRED, ONLY: TYPE_VARBC_PRED
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW


IMPLICIT NONE
          
!* Common variables
TYPE(IFS_DBASE_VIEW), INTENT(INOUT)        :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER (KIND=JPIM), INTENT    (IN)    :: KOBS, KLEV, KMAXCHANNELS
TYPE (MWAVE_PHYS_TYPE), INTENT (INOUT) :: YD_MWAVE_PHYS_FW (KOBS)
TYPE (MWAVE_RAD_TYPE) , INTENT (INOUT) :: YD_MWAVE_RAD     (KOBS)
TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP5    
TYPE(CLASS_VARBC), INTENT(IN) :: YDVARBC 

!* OTHER
INTEGER (KIND=JPIM) :: IPROF, INPROC, INRT, I, INCHAN, ICH, JSAT, IRT
INTEGER (KIND=JPIM), DIMENSION (KOBS) :: JPROF, JRT
INTEGER (KIND=JPIM)               :: fastem_version       = 6 

REAL    (KIND=JPRB) :: ZDUMMY_EMIS
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV+1) :: ZPHYS_PH_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_RAIN_FW, ZPHYS_SNOW_FW, ZPHYS_CRAIN_FW, ZPHYS_CSNOW_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_CWC_FW, ZPHYS_CIC_FW , ZPHYS_CC_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_P_FW, ZPHYS_T_FW, ZPHYS_Z_FW, ZPHYS_Q_FW
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_U10_FW, ZPHYS_V10_FW , ZPHYS_T2M_FW , ZPHYS_Q2M_FW
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_LSM, ZPHYS_SIM, ZPHYS_TSFC_FW, ZPHYS_LAT, ZPHYS_LON, ZPHYS_ELEVATION
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZRAD_AZI

REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_ZEN
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_TB_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_TB_CLR
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_BIAS
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_OBS
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_EE_OUT
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_EE_RET
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_EE_ATLAS
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_EE_IN
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_TAUSFC_CLR
REAL    (KIND=JPRB), DIMENSION (KOBS)              :: ZCFRAC_FW

! Varbc stuff
INTEGER (KIND=JPIM), DIMENSION (KOBS)              :: ICOUNT
REAL    (KIND=JPRB), DIMENSION (KOBS)              :: ZLON, ZLAT
INTEGER (KIND=JPIM), DIMENSION (KOBS)              :: IOBDATE, IOBTIME   
INTEGER (KIND=JPIM), DIMENSION (KOBS,KMAXCHANNELS) :: IXVARBC
REAL    (KIND=JPRB), DIMENSION (0:YDVARBC%MXNPRED,KOBS)  :: ZXPRED
REAL    (KIND=JPRB), POINTER :: ZBODYPRED(:,:,:)=>NULL()
INTEGER (KIND=JPIM)                                :: ISCANPOS(1)
REAL    (KIND=JPRB)                                :: ZZEANG(1), ZNVANG(1)
TYPE(TYPE_VARBC_PRED) :: YEXTRA_PRED

LOGICAL :: LLPROCESS, LLATLAS(KMAXCHANNELS), LLRETOK(KMAXCHANNELS), LLSNOW_OR_ICE
LOGICAL            , DIMENSION (KOBS,KMAXCHANNELS) :: LLRET_EM

REAL    (KIND=JPRB), DIMENSION (KMAXCHANNELS)      :: ZEMIS_MIN, ZDEMIS
INTEGER (KIND=JPIM), DIMENSION (KMAXCHANNELS)      :: IMAP

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
#include "mwave_diags.intfb.h"
#include "mwave_emis_rttov.intfb.h"
#include "mwave_flux_to_mmr.intfb.h"
#include "mwave_cpfrac.intfb.h"
#include "hsatang.intfb.h"
#include "mwave_assign_emis_mhs.intfb.h"
#include "mwave_assign_emis_atms.intfb.h"
#include "mwave_assign_emis_amsua.intfb.h"
#include "mwave_assign_emis_mwhs2.intfb.h"
#include "mwave_assign_emis_ssmis.intfb.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_EMIS',0,ZHOOK_HANDLE)

LLRET_EM(:,:) = .FALSE.

! Assume only one sensor per call
JSAT = YD_MWAVE_RAD (1) % ISAT 
INCHAN = MWAVE_ID (JSAT) % NCHANNELS 

! Preparations
DO I = 1, KOBS

  !* Calculate condensate paths 
  CALL MWAVE_DIAGS (       &
   & KLEV,                 &  ! in  : dimensions   
   & jsat,                 &  ! in : satellite ID (for mwave) 
   & yd_mwave_phys_fw (i), &  ! in: 2d/3d fields, FW
   & yd_mwave_rad (i) % diag) ! inout: diagnostics array

  !* Calculate cloud / precip fraction
  CALL MWAVE_CPFRAC (            &
   & KLEV,                       &  ! in  : dimensions   
   & jsat,                       &  ! in : satellite ID (for mwave) 
   & yd_mwave_phys_fw (i),       &  ! in: 2d/3d fields, FW
   & yd_mwave_rad (i) % diag (imwave_cfrac)) ! out: cloud / precip fraction
      
  !* Get zenith (if not already known) and nadir viewing angles
  ISCANPOS = YD_MWAVE_RAD (I) % SCANPOS
  CALL HSATANG( SATHDR, 1, 0, MWAVE_ID(JSAT) % SATGRP, ZNVANG, ZZEANG, ISCANPOS)

  DO ICH = 1, INCHAN
    IF ( YD_MWAVE_RAD (I) % ZENITH (ICH) == RMISSING_ANGLE ) THEN 
      YD_MWAVE_RAD (I) % ZENITH (ICH) = ZZEANG(1) ! Not in ODB for SSM/I, SSMIS, AMSR-E
    ENDIF
  ENDDO

  YD_MWAVE_RAD (I) % NVANG = ZNVANG(1)

ENDDO

INPROC = 0
INRT   = 0

! Preview the VarBC bias correction
IF (LVARBC) THEN

  CALL YEXTRA_PRED%SETUP(YDGP5%NDLEN,(/YEXTRA_PRED%NVANG/))

  ZXPRED(:,:) = RMDI
  IXVARBC(:,:)= NMDI

  ! Fill arrays for varbc
  DO I = 1, KOBS
    ICOUNT(I)            = INCHAN
    IXVARBC(I,1:INCHAN)  = YD_MWAVE_RAD (I) % VARBC_IX (1:INCHAN)
    YEXTRA_PRED%VALUE(I,1) = YD_MWAVE_RAD (I) % NVANG
    ZLON(I)    = YD_MWAVE_RAD (I) % LON
    ZLAT(I)    = YD_MWAVE_RAD (I) % LAT
    IOBTIME(I) = YD_MWAVE_RAD (I) % OBTIME 
    IOBDATE(I) = YD_MWAVE_RAD (I) % OBDATE 
  ENDDO

  CALL YDVARBC%PREDICTORS(YDGP5, IOBDATE, IOBTIME, ZLAT, ZLON, ZXPRED, YEXTRA_PRED, LD_MWAVE=.TRUE.)

  ! VarBC bias computation 
  CALL YDVARBC%BIAS (IXVARBC(:,1:MAXVAL(ICOUNT)), MAXVAL(ICOUNT), ICOUNT, KOBS, &
   & ZXPRED, ZRAD_BIAS(:,1:MAXVAL(ICOUNT)), ZBODYPRED)

ELSE
  ZRAD_BIAS(:,:) = RMDI
ENDIF

! Store bias 
DO I = 1, KOBS
  DO ICH = 1, INCHAN
    ! Make bias safe for use in following computations (remove RMDIs)
    IF ( ZRAD_BIAS (I,ICH) == RMDI ) ZRAD_BIAS (I,ICH) = 0.0_JPRB
    YD_MWAVE_RAD (I) % BIAS (ICH) = ZRAD_BIAS (I,ICH)
  ENDDO
ENDDO

! COMPUTE EMISSIVITY RETRIEVAL
DO I = 1, KOBS

  IF( YD_MWAVE_RAD (I) % ISAT /= JSAT ) CYCLE 

  !* Process any profile over land with at least one channel with no serious errors
  LLPROCESS = .FALSE.

  DO ICH = 1, INCHAN

    IF ( ( .NOT. MWAVE_SERIOUS(YD_MWAVE_RAD (I) % SCREEN(ICH)) ) .AND. &
      &  ( BTEST(YD_MWAVE_RAD (I) % SCREEN(ICH), MWAVE_LAND) .OR. &
      &    BTEST(YD_MWAVE_RAD (I) % SCREEN(ICH), MWAVE_SEA_ICE_ASSIM) )) THEN 
      LLPROCESS = .TRUE.
      EXIT
    ENDIF

  ENDDO

  IF (LLPROCESS) THEN 

    INPROC = INPROC + 1
    JPROF (INPROC) = I
    
    INRT = INRT + 1
    JRT(INPROC) = INRT

    ZPHYS_P_FW    (INRT,1:KLEV)   = YD_MWAVE_PHYS_FW (I) % P   (1:KLEV)
    ZPHYS_PH_FW   (INRT,1:KLEV+1) = YD_MWAVE_PHYS_FW (I) % PH  (1:KLEV+1)
    ZPHYS_T_FW    (INRT,1:KLEV)   = YD_MWAVE_PHYS_FW (I) % T   (1:KLEV) 
    ZPHYS_Z_FW    (INRT,1:KLEV)   = YD_MWAVE_PHYS_FW (I) % Z   (1:KLEV) 
    ZPHYS_Q_FW    (INRT,1:KLEV)   = YD_MWAVE_PHYS_FW (I) % Q   (1:KLEV) 

    ZPHYS_CWC_FW  (INRT,1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CWC (1:KLEV) 
    ZPHYS_CIC_FW  (INRT,1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CIC (1:KLEV) 
    ZPHYS_CC_FW   (INRT,1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CC  (1:KLEV)

    ! Convert to kg/kg - no fluxes in RTTOV-SCATT now
    CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN=.TRUE., PFLUX_FW=YD_MWAVE_PHYS_FW(I) % RFL, &
      & PCONT_FW=ZPHYS_RAIN_FW  (INRT,1:KLEV), PPRES_FW=YD_MWAVE_PHYS_FW(I) % P, &
      & PTEMP_FW=YD_MWAVE_PHYS_FW(I) % T )

    CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN=.TRUE., PFLUX_FW=YD_MWAVE_PHYS_FW(I) % CRFL, &
      & PCONT_FW=ZPHYS_CRAIN_FW (INRT,1:KLEV), PPRES_FW=YD_MWAVE_PHYS_FW(I) % P, &
      & PTEMP_FW=YD_MWAVE_PHYS_FW(I) % T )

    CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN=.FALSE., PFLUX_FW=YD_MWAVE_PHYS_FW(I) % SFL, &
      & PCONT_FW=ZPHYS_SNOW_FW (INRT,1:KLEV),  PPRES_FW=YD_MWAVE_PHYS_FW(I) % P, &
      & PTEMP_FW=YD_MWAVE_PHYS_FW(I) % T )

    CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN=.FALSE., PFLUX_FW=YD_MWAVE_PHYS_FW(I) % CSFL, &
      & PCONT_FW=ZPHYS_CSNOW_FW (INRT,1:KLEV), PPRES_FW=YD_MWAVE_PHYS_FW(I) % P, & 
      & PTEMP_FW=YD_MWAVE_PHYS_FW(I) % T )

    ZPHYS_T2M_FW  (INRT) = YD_MWAVE_PHYS_FW (I) % T2M
    ZPHYS_Q2M_FW  (INRT) = YD_MWAVE_PHYS_FW (I) % Q2M
    ZPHYS_U10_FW  (INRT) = YD_MWAVE_PHYS_FW (I) % U10
    ZPHYS_V10_FW  (INRT) = YD_MWAVE_PHYS_FW (I) % V10
    ZPHYS_TSFC_FW (INRT) = YD_MWAVE_PHYS_FW (I) % TSK 

    ZPHYS_LSM     (INRT) = YD_MWAVE_PHYS_FW (I) % LSM
    ZPHYS_SIM     (INRT) = YD_MWAVE_PHYS_FW (I) % SIM
    ZPHYS_ELEVATION (INRT) = YD_MWAVE_PHYS_FW (I) % OROG / RG ! convert to metres

    ZCFRAC_FW (INRT) = YD_MWAVE_RAD (I) % DIAG (IMWAVE_CFRAC)
    ZRAD_ZEN  (INRT,1:INCHAN) = YD_MWAVE_RAD (I) % ZENITH (1:INCHAN)

    ZPHYS_LAT (INRT) = YD_MWAVE_RAD (I) % LAT 
    ZPHYS_LON (INRT) = YD_MWAVE_RAD (I) % LON

    IF ( YD_MWAVE_RAD (I) % AZIMUTH /= RMISSING_ANGLE .AND. fastem_version==6) THEN 
      ! Windsat requires azimuth angle for emissivity calculation
      ZRAD_AZI (INRT) = YD_MWAVE_RAD (I) % AZIMUTH
    ELSE
      ! Set azimuth angle to RMDI to trigger FASTEM-2 behaviour, i.e.
      ! no azimuth dependence.
      ZRAD_AZI (INRT) = RMDI 
    ENDIF

    ZRAD_EE_IN (INRT,1:INCHAN) = RMWAVE_NO_EMIS

    !* set observation and channel for emissivity retrieval 
    DO ICH = 1, INCHAN

      IF  ( .NOT. MWAVE_SERIOUS( YD_MWAVE_RAD (I) % SCREEN(ICH) ) ) THEN

        ! add bias correction        
        ZRAD_OBS (INRT,ICH) = YD_MWAVE_RAD (I) % OBS (ICH) - YD_MWAVE_RAD (I) % BIAS (ICH)

        LLRET_EM (INRT,ICH) = .TRUE.
      
      ENDIF

    ENDDO  ! Channels

  ENDIF  ! llprocess

ENDDO   ! Obs                       

IF (INRT > 0) THEN

  !* CALL RTTOV-SCATT
  CALL MWAVE_EMIS_RTTOV (KLEV, INRT,   &  ! in: levels, profiles
    &  INCHAN                           , &  ! in: channels
    &  JSAT                             , &  ! in: satellite/sensor index
    &  ZPHYS_P_FW    (1:INRT,:)       , &  ! in: pressure
    &  ZPHYS_PH_FW   (1:INRT,:)       , &  ! in: pressure half levels
    &  ZPHYS_T_FW    (1:INRT,:)       , &  ! in: temperature
    &  ZPHYS_Q_FW    (1:INRT,:)       , &  ! in: spec. humidity
    &  ZPHYS_RAIN_FW (1:INRT,:)       , &  ! in: rain (large-scale) 
    &  ZPHYS_SNOW_FW (1:INRT,:)       , &  ! in: snow 
    &  ZPHYS_CRAIN_FW(1:INRT,:)       , &  ! in: rain (convective) 
    &  ZPHYS_CSNOW_FW(1:INRT,:)       , &  ! in: snow 
    &  ZPHYS_CWC_FW  (1:INRT,:)       , &  ! in: cloud water content 
    &  ZPHYS_CIC_FW  (1:INRT,:)       , &  ! in: cloud ice content 
    &  ZPHYS_CC_FW   (1:INRT,:)       , &  ! in: cloud coverage    
    &  ZPHYS_T2M_FW  (1:INRT)         , &  ! in: 2m-temperature
    &  ZPHYS_Q2M_FW  (1:INRT)         , &  ! in: 2m-spec. humdity                            
    &  ZPHYS_U10_FW  (1:INRT)         , &  ! in: 10m-u windspeed
    &  ZPHYS_V10_FW  (1:INRT)         , &  ! in: 10m-v windspeed
    &  ZPHYS_TSFC_FW (1:INRT)         , &  ! in: skin temperature
    &  ZCFRAC_FW     (1:INRT)         , &  ! in: cloud frac 
    &  ZPHYS_LSM     (1:INRT)         , &  ! in: land fraction
    &  ZPHYS_LAT     (1:INRT)         , &  ! in: latitude (degrees)
    &  ZPHYS_LON     (1:INRT)         , &  ! in: longitude (degrees)
    &  ZPHYS_ELEVATION (1:INRT)       , &  ! in: surface elevation (m)
    &  ZRAD_ZEN        (1:INRT,1:INCHAN), &  ! in: satellite zenith angle
    &  ZRAD_AZI        (1:INRT)         , &  ! in: satellite azimuth angle
    &  ZRAD_OBS        (1:INRT,1:INCHAN), &  ! in: observation
    &  LLRET_EM        (1:INRT,1:INCHAN), &  ! in: profiles and channels where emissivity retrieval must be computed
    &  ZRAD_EE_IN      (1:INRT,1:INCHAN), &  ! in: rttov emissivity in
    &  ZRAD_EE_OUT     (1:INRT,1:INCHAN), &  ! out: rttov emissivity out 
    &  ZRAD_EE_RET     (1:INRT,1:INCHAN), &  ! out: Emissivity retrieved over land 
    &  ZRAD_EE_ATLAS   (1:INRT,1:INCHAN), &  ! out: Emissivity over land from atlas
    &  ZRAD_TAUSFC_CLR (1:INRT,1:INCHAN), &  ! out: trasmittance from surface clear column
    &  ZRAD_TB_FW    (1:INRT,1:INCHAN), &  ! out: TB's
    &  ZRAD_TB_CLR   (1:INRT,1:INCHAN))    ! out: TB's assuming clear sky (forward only)

  DO IPROF = 1, INPROC
    
    I   = JPROF (IPROF)
    IRT = JRT   (IPROF) 

    !* emis_rtin will be assinged within mwave_assign_emis function (call below)
    ! yd_mwave_rad (i) % emis_rtin (1:inchan) = zrad_ee_in  (irt,1:inchan)  

    ! STORE emissivityies and transmittance
    DO ICH = 1, INCHAN

     !* SAFE CHECKS 
     IF ( LLRET_EM (IRT,ICH) ) THEN

      !* emis_rtout is constant emis from RTTOV 
      YD_MWAVE_RAD (I) % EMIS_RTOUT (ICH) = ZRAD_EE_OUT (IRT,ICH)  

      ! EMIS RETRIEVED
      IF ( ( ZRAD_EE_RET (IRT,ICH) >  0.0_JPRB ) .AND. &
         & ( ZRAD_EE_RET (IRT,ICH) <  1.0_JPRB ) ) THEN
        YD_MWAVE_RAD (I) % EMIS_RTRET (ICH) = ZRAD_EE_RET (IRT,ICH)              
      ELSE
        YD_MWAVE_RAD (I) % EMIS_RTRET (ICH) = RMDI              
      ENDIF

      ! EMIS FROM ATLAS AVAILABLE FOR SSMIS only
      IF ( ( ZRAD_EE_ATLAS (IRT,ICH) >  0.0_JPRB ) .AND. &
         & ( ZRAD_EE_ATLAS (IRT,ICH) <  1.0_JPRB ) ) THEN
        YD_MWAVE_RAD (I) % EMIS_ATLAS (ICH) = ZRAD_EE_ATLAS (IRT,ICH)             
      ELSE
        YD_MWAVE_RAD (I) % EMIS_ATLAS (ICH) = RMDI              
      ENDIF

      ! TRANSMITTANCE FROM SURFACE (CLEAR COLUMN)
      IF ( ( ZRAD_TAUSFC_CLR (IRT,ICH) >  0.0_JPRB ) .AND. &
         & ( ZRAD_TAUSFC_CLR (IRT,ICH) <  1.0_JPRB ) ) THEN
        YD_MWAVE_RAD (I) % TAUSFC_CLR (ICH) = ZRAD_TAUSFC_CLR (IRT,ICH)             
      ELSE
        YD_MWAVE_RAD (I) % TAUSFC_CLR (ICH) = RMDI
      ENDIF

      ELSE
        YD_MWAVE_RAD (I) % EMIS_RTOUT (ICH) = RMDI              
        YD_MWAVE_RAD (I) % EMIS_RTRET (ICH) = RMDI              
        YD_MWAVE_RAD (I) % EMIS_ATLAS (ICH) = RMDI              
        YD_MWAVE_RAD (I) % TAUSFC_CLR (ICH) = RMDI          
      ENDIF

    ENDDO ! CHANNELS

    LLSNOW_OR_ICE = BTEST(YD_MWAVE_RAD (I) % SCREEN(MWAVE_ID(JSAT)%I183PM1), MWAVE_SEA_ICE_ASSIM) &
      &        .OR. BTEST(YD_MWAVE_RAD (I) % SCREEN(MWAVE_ID(JSAT)%I183PM1), MWAVE_SNOW_ASSIM) 

    IF ( MWAVE_ID(JSAT) % SENSID == INST_ID_SSMIS) THEN 
      CALL MWAVE_ASSIGN_EMIS_SSMIS (JSAT, INCHAN, LLSNOW_OR_ICE, ZEMIS_MIN(1:INCHAN), ZDEMIS(1:INCHAN), IMAP(1:INCHAN))
    ELSEIF ( MWAVE_ID(JSAT) % SENSID == INST_ID_MHS) THEN 
      CALL MWAVE_ASSIGN_EMIS_MHS (JSAT, INCHAN, LLSNOW_OR_ICE, ZEMIS_MIN(1:INCHAN), ZDEMIS(1:INCHAN), IMAP(1:INCHAN))
    ELSEIF ( MWAVE_ID(JSAT) % SENSID == INST_ID_MWHS2) THEN 
      CALL MWAVE_ASSIGN_EMIS_MWHS2 (JSAT, INCHAN, LLSNOW_OR_ICE, ZEMIS_MIN(1:INCHAN), ZDEMIS(1:INCHAN), IMAP(1:INCHAN))
    ELSEIF ( MWAVE_ID(JSAT) % SENSID == INST_ID_ATMS) THEN
      CALL MWAVE_ASSIGN_EMIS_ATMS (JSAT, INCHAN, LLSNOW_OR_ICE, ZEMIS_MIN(1:INCHAN), ZDEMIS(1:INCHAN), IMAP(1:INCHAN))
    ELSEIF ( MWAVE_ID(JSAT) % SENSID == INST_ID_AMSUA) THEN
      CALL MWAVE_ASSIGN_EMIS_AMSUA (JSAT, INCHAN, LLSNOW_OR_ICE, ZEMIS_MIN(1:INCHAN), ZDEMIS(1:INCHAN), IMAP(1:INCHAN))
    ELSEIF ( MWAVE_ID(JSAT) % SENSID == INST_ID_SAPHIR) THEN
      ! AJGDB SAHPIR over land probably needs to rely on atlas directly, but just to get it technically running: 
      ZEMIS_MIN(1:INCHAN)=0.7_JPRB
      ZDEMIS(1:INCHAN)=0.3_JPRB
      IMAP(6)=-1
      IMAP(1:5)=6 ! Use lowest-peaking channel as retrieval (probably impossible due to opaque tropical atmospheres)
    ELSE
      CALL ABOR1('All-sky microwave emissivity retrieval: Unknown instrument')
    ENDIF

    ! Relax minimum emissivity over possible land-snow
    IF(BTEST(YD_MWAVE_RAD (I) % SCREEN(MWAVE_ID(JSAT)%I183PM1), MWAVE_SNOW_ASSIM).AND.MWAVE_ID(JSAT)%I150H /= -1) THEN
      ZEMIS_MIN( MWAVE_ID(JSAT)%I150H) = 0.5_JPRB
    ENDIF

    ! Emissivity checking, mapping and final assignments
    ! --------------------------------------------------

    ! Check retrieved emissivities in channels where mapping has been set up
    LLRETOK(:) = .FALSE.
    DO ICH = 1, INCHAN
      IF( IMAP(ICH) >= 1 .AND. IMAP(ICH) <= INCHAN ) THEN

        IF( YD_MWAVE_RAD(I) % EMIS_ATLAS(IMAP(ICH)) /= RMDI .AND. (.NOT. LLSNOW_OR_ICE) .AND. &
         &  YD_MWAVE_RAD(I) % EMIS_RTRET(IMAP(ICH)) /= RMDI ) THEN

          ! Valid retrieval and atlas, over land: check retrieval against atlas
          LLRETOK(ICH) = ABS(YD_MWAVE_RAD(I) % EMIS_RTRET(IMAP(ICH)) - &
            & YD_MWAVE_RAD(I) % EMIS_ATLAS(IMAP(ICH))) < ZDEMIS(IMAP(ICH))

        ELSEIF (YD_MWAVE_RAD(I) % EMIS_RTRET(IMAP(ICH)) /= RMDI) THEN

          ! Valid retrieval but no atlas or over ice/snow: check retrieval against thresholds
          LLRETOK(ICH) = YD_MWAVE_RAD(I) % EMIS_RTRET (IMAP(ICH)) < 1.0_JPRB .AND. &
                      & YD_MWAVE_RAD(I) % EMIS_RTRET (IMAP(ICH)) > ZEMIS_MIN(IMAP(ICH))

        ENDIF   
   
      ENDIF
    ENDDO
  
    ! Decide if we want to use atlas in any channels
    LLATLAS(:) = .FALSE.
    IF( .NOT. LLSNOW_OR_ICE) THEN
      IF( IDEMIS_ASSIGN == EMIS_FROM_RETRIEVAL_AND_ATLAS) THEN
        LLATLAS(:) = .NOT. LLRETOK(:) ! Use atlas over land where retrieval is no good
      ELSEIF( IDEMIS_ASSIGN == EMIS_FROM_ATLAS ) THEN 
        LLATLAS(:) = .TRUE.
      ENDIF
    ENDIF

    !Temporary for SAPHIR
    IF ( MWAVE_ID(JSAT) % SENSID == INST_ID_SAPHIR) THEN
       LLATLAS(:) = .TRUE. ! Use atlas over land
       LLRETOK(:) = .FALSE.

       !Additionnal protection for SAPHIR low peaking channels sensitive to surface over very dry surfaces
       DO ICH = 1, INCHAN
          IF (YD_MWAVE_RAD(I) % TAUSFC_CLR (ICH) > 0.25) THEN 
            YD_MWAVE_RAD (I) % SCREEN(ICH) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICH), MWAVE_TAU)
          ENDIF
       ENDDO
    ENDIF

    ! Set dummy emissivity value for use with high peaking channels when emissivity retrieval fails
    ZDUMMY_EMIS = 0.55_JPRB * (1.0_JPRB - YD_MWAVE_PHYS_FW (I) % LSM) &
                & + 0.95_JPRB * YD_MWAVE_PHYS_FW (I) % LSM

    ! Final emissivity assignments
    DO ICH = 1, INCHAN

      IF( IMAP(ICH) >= 1 .AND. IMAP(ICH) <= INCHAN ) THEN

        IF( LLATLAS(ICH) ) THEN
          IF( YD_MWAVE_RAD(I) % EMIS_ATLAS(ICH) /= RMDI ) THEN

            ! Use atlas
            YD_MWAVE_RAD(I)  % EMIS_RTIN (ICH) = YD_MWAVE_RAD(I) % EMIS_ATLAS (ICH)

          ELSE

            ! Atlas values are missing.
            IF ( MWAVE_ID(JSAT) % CHANTYPE(ICH) == MWAVE_CHAN_MIDATMOS) THEN
              YD_MWAVE_RAD (I) % EMIS_RTIN (ICH) = ZDUMMY_EMIS
            ELSE
              YD_MWAVE_RAD (I) % EMIS_RTIN (ICH) = RMWAVE_NO_EMIS
              YD_MWAVE_RAD (I) % SCREEN (ICH) = IBSET (YD_MWAVE_RAD(I) % SCREEN(ICH), MWAVE_EM_RET_FAILURE)
            ENDIF

          ENDIF 
        ELSEIF( LLRETOK(ICH) ) THEN

          ! Use retrieved emissivity
          YD_MWAVE_RAD(I)  % EMIS_RTIN (ICH) = YD_MWAVE_RAD(I) % EMIS_RTRET (IMAP(ICH))

          ! AJGDB a future enhancement?
          ! Additional protection - the retrieval channel needs some surface visibility
          !if (yd_mwave_rad(i) % tausfc_clr (imap(ich)) < 0.3) then 
          !  yd_mwave_rad (i) % screen(ich) = ibset (yd_mwave_rad (i) % screen(ich), mwave_tau)
          !endif

        ELSE

          ! No decent retrieval available.
          IF ( MWAVE_ID(JSAT) % CHANTYPE(ICH) == MWAVE_CHAN_MIDATMOS) THEN
            YD_MWAVE_RAD (I) % EMIS_RTIN (ICH) = ZDUMMY_EMIS
          ELSE
            YD_MWAVE_RAD (I) % EMIS_RTIN (ICH) = RMWAVE_NO_EMIS
            YD_MWAVE_RAD (I) % SCREEN (ICH) = IBSET (YD_MWAVE_RAD(I) % SCREEN(ICH), MWAVE_EM_RET_FAILURE)
          ENDIF

        ENDIF
      ELSE

        ! No channel mapping has been set (typical of some emissivity retrieval channels)
        IF( YD_MWAVE_RAD(I) % EMIS_ATLAS(ICH) /= RMDI .AND. .NOT. LLSNOW_OR_ICE) THEN
          YD_MWAVE_RAD(I)  % EMIS_RTIN (ICH) = YD_MWAVE_RAD(I) % EMIS_ATLAS (ICH)
        ELSE
          IF ( MWAVE_ID(JSAT) % CHANTYPE(ICH) == MWAVE_CHAN_MIDATMOS) THEN
            YD_MWAVE_RAD (I) % EMIS_RTIN (ICH) = ZDUMMY_EMIS
          ELSE
            YD_MWAVE_RAD (I) % EMIS_RTIN (ICH) = RMWAVE_NO_EMIS
            YD_MWAVE_RAD (I) % SCREEN (ICH) = IBSET (YD_MWAVE_RAD(I) % SCREEN(ICH), MWAVE_EM_RET_FAILURE)
          ENDIF
        ENDIF

      ENDIF

    ENDDO

  ENDDO  ! iprof
ENDIF    ! inrt

IF (LHOOK) CALL DR_HOOK ('MWAVE_EMIS',1,ZHOOK_HANDLE) 

END SUBROUTINE MWAVE_EMIS
