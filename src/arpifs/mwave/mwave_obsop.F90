SUBROUTINE MWAVE_OBSOP (ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                      & KOBS, KLEV, KMAXCHANNELS, &  ! in    : dimensions       
                      & yd_mwave_phys_fw, yd_mwave_rad, YDGP5, YDVARBC)  ! in/out: 2d/3d fields, FW/TL

!**** Observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Call RTTOV-interface of observation operator

!     MWAVE_OBSOP is called from CALLPAR (ifs/phys_ec)

!     In normal incremental 4D-Var, this will happen once in each of:
!       1) Screening trajectory (full resolution)
!       2) First minimisation (reduced resolution)
!       3) Second outer loop (full resolution)
!       4) Second minimsation (reduced resolution)
!       -) Possible additional outer loops
!       -) Possible additional minimsations
!       5) Analysis trajectory (full resolution)

!     See Tech. Memos. 618, 619 and 620 for documentation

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
!     07-Apr-2010    Alan Geer  Cloud / precip fraction consistent with physics 
!     15-Apr-2010    Alan Geer  Revised snow quality check based on P37  
!     21-Sep-2010    Alan Geer  All-sky AMSU-A
!     20-Apr-2011    Alan Geer  Rescale snow only for AMSU-A 
!     02-Jun-2011    Alan Geer  Runs in obs space (HOP) rather than model (CALLPAR)
!     13-Dec-2012    Alan Geer  Use mass mixing ratio; remove snow rescaling
!     01-Feb-2013    F. Baordo obs over land passive + store rttov emis out
!     10-Feb-2014    Alan Geer  Optional M. Kazumori azimuth scheme
!     01-Nov-2012    Alan Geer  Compute weighting function peak for EnKF localisation
!     13-Jan-2015    Alan Geer  Variable zenith angles for Windsat and GMI
!     13-Jan-2015    Alan Geer  "Clear-sky in all-sky" option
!     28-Jul-2015    Alan Geer  Pre-OOPS cleaning: main VarBC work moved to hop
!     14-Oct-2016    P. Weston  Relax coast screening for sounder channels
!     28-Feb-2017    C. Lupu    RTTOV 12.1 updates

!**** MODULES      

!* KIND     
USE PARKIND1,   ONLY: JPIM, JPRB
USE YOMHOOK ,   ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMMWAVE,   ONLY: MWAVE_PHYS_TYPE, MWAVE_RAD_TYPE, MWAVE_ID, &
                    & MWAVE_NEGATIVE_Q, NICA_NUMBER, &
                    & MWAVE_LAND, MWAVE_OCEAN, MWAVE_COAST, MWAVE_CONTAMINATED, &
                    & MWAVE_SERIOUS, MWAVE_NO_OBS, &
                    & MWAVE_CHAN_TROP, MWAVE_SEA_ICE_ASSIM, MWAVE_SNOW_ASSIM
USE PARMWAVE,   ONLY: RMISSING_ANGLE, IMWAVE_CFRAC, RMOSTLY_OCEAN, RMOSTLY_LAND
USE YOMCST  ,   ONLY: RG
USE YOMCT0  ,   ONLY: LIFSTRAJ
USE YOMANCS,    ONLY: RMDI
USE YOMVAR,     ONLY: LVARBC, LREPRO4DVAR
USE YOMCOCTP,   ONLY: NSSMI
USE VARBC_PRED, ONLY: TYPE_VARBC_PRED
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE GOM_PLUS, ONLY: TYPE_GOM_PLUS

IMPLICIT NONE
          
!* Common variables
TYPE(IFS_DBASE_VIEW), INTENT(INOUT)        :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER (KIND=JPIM), INTENT    (IN)    :: KOBS, KLEV, KMAXCHANNELS
TYPE (MWAVE_PHYS_TYPE), INTENT (INOUT) :: YD_MWAVE_PHYS_FW (KOBS)
TYPE (MWAVE_RAD_TYPE) , INTENT (INOUT) :: YD_MWAVE_RAD     (KOBS)
TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP5 
TYPE(CLASS_VARBC), INTENT(IN) :: YDVARBC 

!* OTHER
INTEGER (KIND=JPIM) :: IPROF, INPROC, INRT, I, INCHAN, ICH, JSAT, JDUPLICATE, IRT
INTEGER (KIND=JPIM) :: IDUPLICATE
INTEGER (KIND=JPIM), DIMENSION (KOBS) :: JPROF, JRT
INTEGER (KIND=JPIM)               :: fastem_version       = 6 

REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV+1) :: ZPHYS_PH_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_RAIN_FW, ZPHYS_SNOW_FW, ZPHYS_CRAIN_FW, ZPHYS_CSNOW_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_CWC_FW, ZPHYS_CIC_FW, ZPHYS_CC_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_P_FW, ZPHYS_T_FW, ZPHYS_Z_FW, ZPHYS_Q_FW
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_U10_FW, ZPHYS_V10_FW , ZPHYS_T2M_FW , ZPHYS_Q2M_FW
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_LSM, ZPHYS_SIM, ZPHYS_TSFC_FW, ZPHYS_LAT, ZPHYS_ELEVATION
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZRAD_AZI

REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_ZEN

REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_TB_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_TB_CLR
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_EE_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_EE_OUT
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_TAUSFC_CLR
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_BIAS

REAL    (KIND=JPRB), DIMENSION (KOBS)              :: ZCFRAC_FW

! Varbc stuff
INTEGER (KIND=JPIM), DIMENSION (KOBS)              :: ICOUNT
REAL    (KIND=JPRB), DIMENSION (KOBS)              :: ZLON, ZLAT
INTEGER (KIND=JPIM), DIMENSION (KOBS)              :: IOBTIME, IOBDATE
INTEGER (KIND=JPIM), DIMENSION (KOBS,KMAXCHANNELS) :: IXVARBC
REAL    (KIND=JPRB), ALLOCATABLE :: ZXPRED(:,:)
REAL    (KIND=JPRB), POINTER :: ZBODYPRED(:,:,:)=>NULL()
INTEGER (KIND=JPIM)                                :: ISCANPOS(1)
REAL    (KIND=JPRB)                                :: ZZEANG(1), ZNVANG(1)
TYPE(TYPE_VARBC_PRED) :: YEXTRA_PRED

LOGICAL :: LLPROCESS
LOGICAL :: LLRTSIM

INTEGER (KIND=JPIM), DIMENSION (KMAXCHANNELS) :: ICHANID
INTEGER (KIND=JPIM), DIMENSION (KMAXCHANNELS,2) :: IPEAKL
REAL    (KIND=JPRB), DIMENSION (KMAXCHANNELS,2) :: ZPEAKP
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS,KLEV+1) :: ZTAU

LOGICAL, ALLOCATABLE :: LLUSE_CHANNEL(:,:)

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
#include "mwave_obsop_rttov.intfb.h"
#include "mwave_diags.intfb.h"
#include "mwave_cpfrac.intfb.h"
#include "mwave_flux_to_mmr.intfb.h"
#include "hsatang.intfb.h"
#include "mwave_obsop_traj.intfb.h"
#include "jacobian_peak.intfb.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_OBSOP',0,ZHOOK_HANDLE)

ICHANID(:) = 0 ! AJGDB Gotcha k__chanid in jacobian_peak.F90 does nothing more than reject channels!

! Assume only one sensor per call
JSAT = YD_MWAVE_RAD (1) % ISAT 
INCHAN = MWAVE_ID (JSAT) % NCHANNELS 

! Preparations
DO I = 1, KOBS

  !* Re-check land-sea contamination (resolution dependent) and for negative q after screening
  IF ( MWAVE_ID(JSAT) % OBS_OVER_LAND) THEN

    WHERE (MWAVE_ID(JSAT) % CHANTYPE(:) < MWAVE_CHAN_TROP)
      WHERE ( ( YD_MWAVE_PHYS_FW (I) % LSM > RMOSTLY_OCEAN ) .AND. ( BTEST(YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_OCEAN) ) ) &
        & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_COAST)


      WHERE ( ( YD_MWAVE_PHYS_FW (I) % LSM <= RMOSTLY_LAND ) .AND. ( BTEST(YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_LAND) ) ) &
        & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_COAST)
    ENDWHERE

    WHERE ( BTEST(YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_SNOW_ASSIM) )
      WHERE ( ( YD_MWAVE_PHYS_FW (I) % LSM <= RMOSTLY_LAND ) .AND. ( BTEST(YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_LAND) ) ) &
        & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_COAST)
    ENDWHERE

    WHERE ( BTEST(YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_SEA_ICE_ASSIM) )
      WHERE ( ( YD_MWAVE_PHYS_FW (I) % LSM > RMOSTLY_OCEAN ) .AND. ( BTEST(YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_OCEAN) ) ) &
        & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_COAST)
    ENDWHERE

  ELSE

    ! obs over land not active - "mwave_coast" applies to both coast and land surfaces and means the data are rejected
    IF (YD_MWAVE_PHYS_FW (I) % LSM > RMOSTLY_OCEAN) &
        & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_COAST)

  ENDIF

  IF (ANY (YD_MWAVE_PHYS_FW (I) % Q (1:KLEV) < 0.0_JPRB)) &
    & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_NEGATIVE_Q)

  !* Calculate condensate paths 
  CALL MWAVE_DIAGS ( &
   & KLEV,                       &  ! in  : dimensions   
   & jsat,            &  ! in : satellite ID (for mwave) 
   & yd_mwave_phys_fw (i),       &  ! in: 2d/3d fields, FW
   & yd_mwave_rad (i) % diag)       ! inout: diagnostics array

  !* Calculate cloud / precip fraction
  CALL MWAVE_CPFRAC ( &
   & KLEV,                       &  ! in  : dimensions   
   & jsat,                       &  ! in : satellite ID (for mwave) 
   & yd_mwave_phys_fw (i),       &  ! in: 2d/3d fields, FW
   & yd_mwave_rad (i) % diag (imwave_cfrac)) ! out: cloud / precip fraction

  !* Get zenith (if not already known) and nadir viewing angles
  ISCANPOS = YD_MWAVE_RAD (I) % SCANPOS
  CALL HSATANG(SATHDR, 1, 0, MWAVE_ID(JSAT) % SATGRP, ZNVANG, ZZEANG, ISCANPOS)

  DO ICH = 1, INCHAN
    IF ( YD_MWAVE_RAD (I) % ZENITH (ICH) == RMISSING_ANGLE ) THEN 
      YD_MWAVE_RAD (I) % ZENITH (ICH) = ZZEANG(1) ! Not in ODB for SSM/I, SSMIS, AMSR-E
    ENDIF
  ENDDO

  YD_MWAVE_RAD (I) % NVANG = ZNVANG(1)

ENDDO

INPROC = 0
INRT   = 0

DO I = 1, KOBS

  !* Process any profile with at least one channel with no serious errors
  LLPROCESS = .FALSE.
  DO ICH = 1, INCHAN
    IF ( .NOT. MWAVE_SERIOUS(YD_MWAVE_RAD (I) % SCREEN(ICH)) ) THEN 
      LLPROCESS = .TRUE.
      EXIT
    ENDIF
  ENDDO
  IF (LLPROCESS) THEN 

    INPROC = INPROC + 1
    JPROF (INPROC) = I
    
    ! avoid simulating the same grid point more than once, if we don't need to
    LLRTSIM = .TRUE.
    DO JDUPLICATE = 1, INPROC-1  
      IDUPLICATE = JPROF(JDUPLICATE)     

      IF (     (YD_MWAVE_RAD (IDUPLICATE) % JROF == YD_MWAVE_RAD (I) % JROF) &
        & .AND. (YD_MWAVE_RAD (IDUPLICATE) % PROC == YD_MWAVE_RAD (I) % PROC) ) THEN
        IF( (.NOT. LREPRO4DVAR) .AND. (MWAVE_ID(JSAT) % LGRIDPOINT  .OR. &
          &  ALL(ABS(ZRAD_ZEN(JRT(JDUPLICATE),1:INCHAN) - YD_MWAVE_RAD (I) % ZENITH(1:INCHAN)) < 0.2_JPRB)) ) THEN

          LLRTSIM = .FALSE. 
          EXIT

        ENDIF
      ENDIF
    ENDDO                          
    IF(LLRTSIM) THEN
  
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

      IF ( YD_MWAVE_RAD (I) % AZIMUTH /= RMISSING_ANGLE .AND. fastem_version==6) THEN 
        ZRAD_AZI (INRT) = YD_MWAVE_RAD (I) % AZIMUTH
      ELSE
        ! Set azimuth angle to RMDI to trigger FASTEM-2 behaviour, i.e.
        ! no azimuth dependence.
        ZRAD_AZI (INRT) = RMDI 
      ENDIF

      ZRAD_EE_FW (INRT,1:INCHAN) = YD_MWAVE_RAD (I) % EMIS_RTIN (1:INCHAN)

    ELSE

      ! This observation will not be explicitly simulated but will
      ! use R/T output from another observation at same grid point
      JRT(INPROC) = JRT(JDUPLICATE)

      ! But watch out for big variations in emissivity (e.g. at land/sea/ice boundaries)
      DO ICH = 1, INCHAN
        IF (ABS(ZRAD_EE_FW (JRT(INPROC),ICH) - YD_MWAVE_RAD (I) % EMIS_RTIN (ICH)) > 0.05_JPRB) &
          & YD_MWAVE_RAD (I) % SCREEN (ICH) = IBSET (YD_MWAVE_RAD (I) % SCREEN (ICH), MWAVE_CONTAMINATED)
      ENDDO

    ENDIF
  ENDIF
ENDDO                          

IF (INRT > 0) THEN

  ! Avoid simulating unused channels, specifically in the intermediate trajectories
  ! AJGDB this is crucial for passive monitoring of windsat, for which RTTOV fails if we ask it to compute polarimetric channels
  ! without the right zenith angle (which is unknown, because the channel is not in the CCMA)
  ALLOCATE(LLUSE_CHANNEL(INRT,INCHAN))
  LLUSE_CHANNEL(:,:) = .FALSE.
  DO IPROF = 1, INPROC
    I = JPROF (IPROF)
    IRT = JRT (IPROF)
    DO ICH = 1, INCHAN
      ! Default value of screening flag indicates a channel that does not exist in CCMA
      IF(.NOT.BTEST(YD_MWAVE_RAD (I) % SCREEN (ICH),MWAVE_NO_OBS)) THEN
        LLUSE_CHANNEL(IRT,ICH) = .TRUE.
      ENDIF
    ENDDO
  ENDDO

  !* RTTOV-SCATT
  CALL MWAVE_OBSOP_RTTOV (KLEV, INRT,   &  ! in: levels, profiles
    &  INCHAN                           , &  ! in: channels
    &  LLUSE_CHANNEL, &                    ! in: T=simulate this channel
    &  JSAT                             , &  ! in: satellite/sensor index
    &  NICA_NUMBER                    , &  ! in: number of independent columns (normally 1 => no ICA)
    &  ZPHYS_P_FW    (1:INRT,:)       , &  ! in: pressure
    &  ZPHYS_PH_FW   (1:INRT,:)       , &  ! in: pressure half levels
    &  ZPHYS_T_FW    (1:INRT,:)       , &  ! in: temperature
    &  ZPHYS_Q_FW    (1:INRT,:)       , &  ! in: spec. humidity
    &  ZPHYS_RAIN_FW  (1:INRT,:)       , &  ! in: rain mmr
    &  ZPHYS_SNOW_FW  (1:INRT,:)       , &  ! in: snow mmr
    &  ZPHYS_CRAIN_FW (1:INRT,:)       , &  ! in: rain mmr (covnective)
    &  ZPHYS_CSNOW_FW (1:INRT,:)       , &  ! in: snow mmr (convective)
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
    &  ZPHYS_ELEVATION (1:INRT)       , &  ! in: surface elevation (m)
    &  ZRAD_ZEN      (1:INRT,1:INCHAN), &  ! in: satellite zenith angle
    &  ZRAD_AZI      (1:INRT)         , &  ! in: satellite azimuth angle
    &  ZRAD_EE_FW    (1:INRT,1:INCHAN), &  ! inout: emissivity
    &  ZRAD_EE_OUT   (1:INRT,1:INCHAN), &  ! out: rttov emis out
    &  ZRAD_TAUSFC_CLR (1:INRT,1:INCHAN), & ! out: rttov trasmittance from surface (clear column)
    &  ZRAD_TB_FW      (1:INRT,1:INCHAN), &  ! out: TB's
    &  ZRAD_TB_CLR     (1:INRT,1:INCHAN), &  ! out: TB's assuming clear sky 
    &  ZTAU          (1:INRT,1:INCHAN,:))  ! out: space-to-level transmittances

  !* Restore to kproma-array                     
  DO IPROF = 1, INPROC
    I = JPROF (IPROF)
    IRT = JRT   (IPROF) 

    DO ICH = 1, INCHAN
      IF(LLUSE_CHANNEL(IRT,ICH)) THEN
        IF( .NOT. MWAVE_ID (JSAT) % LCLEAR (ICH) ) THEN
          ! Normal all-sky path
          YD_MWAVE_RAD (I) % FW  (ICH) = ZRAD_TB_FW  (IRT,ICH)
          YD_MWAVE_RAD (I) % CLR (ICH) = ZRAD_TB_CLR (IRT,ICH)
        ELSE
          ! "Clear-sky in all-sky" - watch out for tbclear, which now contains all-sky FG Tb!
          YD_MWAVE_RAD (I) % FW  (ICH) = ZRAD_TB_CLR (IRT,ICH)
          YD_MWAVE_RAD (I) % CLR (ICH) = ZRAD_TB_FW  (IRT,ICH)
        ENDIF
        YD_MWAVE_RAD (I) % EMIS_RTIN  (ICH) = ZRAD_EE_FW      (IRT,ICH)
        YD_MWAVE_RAD (I) % EMIS_RTOUT (ICH) = ZRAD_EE_OUT     (IRT,ICH)
        YD_MWAVE_RAD (I) % TAUSFC_CLR (ICH) = ZRAD_TAUSFC_CLR (IRT,ICH)
      ENDIF
    ENDDO

    ! Compute "jacobian" (really weighting function) peak and half-width for EnKF localisation    
    CALL JACOBIAN_PEAK( MWAVE_ID(JSAT) % SENSID, INCHAN, ICHANID(1:INCHAN), KLEV+1, &
      & ZTAU(IRT,1:INCHAN,:), ZPHYS_PH_FW(IRT,:), ZPEAKP(1:INCHAN,:), &
      & IPEAKL(1:INCHAN,:))

    YD_MWAVE_RAD (I) % JACOBIAN_PEAK  (1:INCHAN) = ZPEAKP (1:INCHAN,1)
    YD_MWAVE_RAD (I) % JACOBIAN_HPEAK (1:INCHAN) = ZPEAKP (1:INCHAN,2)

  ENDDO

  DEALLOCATE(LLUSE_CHANNEL)

ENDIF
   
! Preview the VarBC bias correction
IF (LVARBC .AND. LIFSTRAJ) THEN

  ALLOCATE(ZXPRED(0:YDVARBC%MXNPRED,KOBS))

  CALL YEXTRA_PRED%SETUP(YDGP5%NDLEN,(/YEXTRA_PRED%NVANG/))

  ZXPRED(:,:) = RMDI
  IXVARBC(:,:)=0.0_JPRB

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

  DEALLOCATE(ZXPRED)

ELSE
  ZRAD_BIAS(:,:) = RMDI
ENDIF

! Store bias
DO I = 1, KOBS     
  YD_MWAVE_RAD (I) % BIAS (1:INCHAN) = ZRAD_BIAS (I,1:INCHAN)
ENDDO

! Setup observation errors, perform further QC, and get diagnostics
IF (LIFSTRAJ) CALL MWAVE_OBSOP_TRAJ(KOBS, KLEV, KMAXCHANNELS, YD_MWAVE_RAD)

IF (LHOOK) CALL DR_HOOK ('MWAVE_OBSOP',1,ZHOOK_HANDLE) 

END SUBROUTINE MWAVE_OBSOP
