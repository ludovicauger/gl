SUBROUTINE MWAVE_OBSOP_TL (KOBS, KLEV, KMAXCHANNELS, &     ! in: dimensions  
                      &  yd_mwave_phys_fw, yd_mwave_phys_tl, yd_mwave_rad, &  ! in/out: 2d/3d fields, FW/TL
                      &  ldmwave_adtest)

!**** Tangent-linear of observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Call TL of RTTOV-interface of observation operator

!     MWAVE_OBSOP_TL is called from CALLPARTL (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Recoded to outsource phys operators to CALLPAR and 
!                               Use new F90   types
!     21-Nov-2007     A. Geer   RTTOV9 compatible
!     23 April 2008   A. Geer   Extension to multiple sensors
!     07 May   2008   A. Geer   Calculate diags and correct obs error
!     23 Sep   2008   A. Geer   Zenith and elevation; tidying to make it diffable.
!     09 Mar  2009    W. Bell   Add azimuth angles for windsat-like sensors
!     10 June  2009   A. Geer   Per-channel status flag; passive mode enabled
!     16-Dec-2009     F. Karbou Surface emissivity estimation
!     07-Apr-2010     A. Geer   Cloud / precip fraction consistent with physics 
!     21-Sep-2010     A. Geer   All-sky AMSU-A
!     20-Apr-2011     A. Geer   Rescale snow only for AMSU-A 
!     14-Dec-2011     A. Geer   Runs in obs space (HOP) rather than model (CALLPAR)
!     13-Dec-2012     A. Geer   Use mass mixing ratio; remove snow rescaling
!     10-Feb-2014     A. Geer   Optional M. Kazumori azimuth scheme

!**** MODULES      

!* KIND     
USE PARKIND1,   ONLY: JPIM, JPRB
USE YOMHOOK ,   ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMMWAVE,   ONLY: MWAVE_PHYS_TYPE, MWAVE_RAD_TYPE, MWAVE_ID, & 
                    & RLIMIT_OBS_ERR, MWAVE_LAND, MWAVE_OCEAN, MWAVE_COAST, MWAVE_NEGATIVE_Q, &
                    & MWAVE_OK, MWAVE_OK_A1, LDMWAVE_TEST, &
                    & MWAVE_LAST_TIMESTEP, LDREVISED_AZIMUTH
USE PARMWAVE,   ONLY: RMISSING_ANGLE, IMWAVE_CFRAC, RMOSTLY_OCEAN, RMOSTLY_LAND
USE YOMCST  ,   ONLY: RG
USE YOMANCS,    ONLY: RMDI
USE YOMVAR,     ONLY: LVARBC, LREPRO4DVAR
USE VARBC_EVAL, ONLY: VARBC_BIASTL
USE VARBC_PRED, ONLY: JPMXNPRED, VARBC_PRED_RAD
USE YOMCOCTP,   ONLY: NSSMI

IMPLICIT NONE
          
!* Common variables
INTEGER (KIND=JPIM), INTENT    (IN)    :: KOBS, KLEV, KMAXCHANNELS

TYPE (MWAVE_PHYS_TYPE), INTENT (INOUT) :: YD_MWAVE_PHYS_FW (KOBS), YD_MWAVE_PHYS_TL (KOBS)
TYPE (MWAVE_RAD_TYPE) , INTENT (INOUT) :: YD_MWAVE_RAD     (KOBS)

LOGICAL, INTENT(IN), OPTIONAL :: LDMWAVE_ADTEST

!* OTHER
INTEGER (KIND=JPIM) :: IPROF, INPROC, INRT, I, INCHAN, ICH, JSAT, JDUPLICATE, IRT
INTEGER (KIND=JPIM) :: IDUPLICATE
INTEGER (KIND=JPIM), DIMENSION (KOBS) :: JPROF, JRT

REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV+1) :: ZPHYS_PH_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_RAIN_FW, ZPHYS_SNOW_FW, ZPHYS_CRAIN_FW, ZPHYS_CSNOW_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_CWC_FW, ZPHYS_CIC_FW , ZPHYS_CC_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_P_FW, ZPHYS_T_FW, ZPHYS_Z_FW, ZPHYS_Q_FW
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_U10_FW, ZPHYS_V10_FW , ZPHYS_T2M_FW , ZPHYS_Q2M_FW
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_LSM, ZPHYS_SIM, ZPHYS_TSFC_FW, ZPHYS_LAT, ZPHYS_ELEVATION
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZRAD_ZEN,ZRAD_AZI

REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV+1) :: ZPHYS_PH_TL  
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_RAIN_TL, ZPHYS_SNOW_TL, ZPHYS_CRAIN_TL, ZPHYS_CSNOW_TL  
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_CWC_TL, ZPHYS_CIC_TL , ZPHYS_CC_TL
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_P_TL  , ZPHYS_T_TL   , ZPHYS_Q_TL  
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_U10_TL, ZPHYS_V10_TL , ZPHYS_T2M_TL , ZPHYS_Q2M_TL
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_TSFC_TL
             
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_TB_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_TB_TL
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_EE_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_BIAS_TL
             
REAL    (KIND=JPRB), DIMENSION (KOBS)              :: ZCFRAC_FW, ZCFRAC_TL, ZCFRAC_PHYS_TL

! Varbc stuff
INTEGER (KIND=JPIM), DIMENSION (KOBS)              :: ICOUNT
REAL    (KIND=JPRB), DIMENSION (KOBS)              :: ZNV, ZSOLZENANG, ZSOLHOUR
REAL    (KIND=JPRB), DIMENSION (KOBS)              :: ZLAT,ZLON
INTEGER (KIND=JPIM), DIMENSION (KOBS,KMAXCHANNELS) :: IXVARBC
REAL    (KIND=JPRB), DIMENSION (0:JPMXNPRED,KOBS)  :: ZXPRED
INTEGER (KIND=JPIM)                                :: ISCANPOS(1)
REAL    (KIND=JPRB)                                :: ZZEANG(1), ZNVANG(1)

LOGICAL :: LLUSE_CHANNEL(KOBS,KMAXCHANNELS)
LOGICAL :: LLTESTAD
LOGICAL :: LLRTSIM

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
!#include "mwave_obsop_rttov_tl.intfb.h"
#include "mwave_cpfrac.intfb.h"
#include "mwave_flux_to_mmr.intfb.h"
#include "hsatang.intfb.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_OBSOP_TL',0,ZHOOK_HANDLE)

IF (PRESENT(LDMWAVE_ADTEST)) THEN 
  LLTESTAD = LDMWAVE_ADTEST 
ELSE 
  LLTESTAD = .FALSE.
ENDIF

! Assume only one sensor per call
JSAT = YD_MWAVE_RAD (1) % ISAT 
INCHAN = MWAVE_ID (JSAT) % NCHANNELS 

! Preparations
DO I = 1, KOBS

  ! AJGDB (this and ad): is there a nicer way of doing land and q check which is "inelegant" as below?

  !* Check that the GP model TL/AD is actually available (it's not in last timestep)
  IF ( ABS(YD_MWAVE_PHYS_TL (I) % CC (KLEV) - RMDI) < 1E-2_JPRB ) THEN
    YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_LAST_TIMESTEP)
  ENDIF

  !* Re-check land-sea contamination (resolution dependent) and for negative q after screening
  IF (MWAVE_ID(JSAT) % OBS_OVER_LAND) THEN
  
    WHERE ( ( YD_MWAVE_PHYS_FW (I) % LSM > RMOSTLY_OCEAN ) .AND. ( BTEST(YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_OCEAN) ) ) &
      & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_COAST)


    WHERE ( ( YD_MWAVE_PHYS_FW (I) % LSM <= RMOSTLY_LAND ) .AND. ( BTEST(YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_LAND) ) ) &
      & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_COAST)
  
  ELSE

    ! obs over land not active - "mwave_coast" applies to both coast and land surfaces and means the data are rejected
    IF (YD_MWAVE_PHYS_FW (I) % LSM > RMOSTLY_OCEAN) &
        & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_COAST)

  ENDIF

  IF (ANY (YD_MWAVE_PHYS_FW (I) % Q (1:KLEV) < 0.0_JPRB)) &
    & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_NEGATIVE_Q)
   
  !* Calculate cloud / precip fraction
  CALL MWAVE_CPFRAC ( &
   & KLEV, &                 ! in  : dimensions   
   & jsat,            &      ! in : satellite ID (for mwave) 
   & yd_mwave_phys_fw (i), & ! in: 2d/3d fields, FW
   & yd_mwave_rad (i) % diag (imwave_cfrac), &   ! out: cloud/precip fraction
   & yd_mwave_phys_tl (i), & ! in: 2d/3d fields, TL
   & zcfrac_phys_tl(i))      ! out: TL cloud/precip fraction

  !* Get zenith (if not already known) and nadir viewing angles
  ISCANPOS = YD_MWAVE_RAD (I) % SCANPOS
  CALL HSATANG( 1, 1, 0, MWAVE_ID(JSAT) % SATSERIES, NSSMI, &
    & MWAVE_ID(JSAT) % SATGRP, ZNVANG, ZZEANG, ISCANPOS)
  IF ( YD_MWAVE_RAD (I) % ZENITH == RMISSING_ANGLE ) THEN 
    YD_MWAVE_RAD (I) % ZENITH = ZZEANG(1) ! Not in ODB for SSM/I, SSMIS, AMSR-E
  ENDIF
  YD_MWAVE_RAD (I) % NVANG = ZNVANG(1)

ENDDO

INPROC = 0
INRT   = 0
LLUSE_CHANNEL(:,:) = .FALSE.

DO I = 1, KOBS

  IF ( MWAVE_OK_A1(YD_MWAVE_RAD (I) % SCREEN(1:INCHAN)) ) THEN 

    INPROC = INPROC + 1
    JPROF (INPROC) = I

    ! avoid simulating the same grid point more than once, if we don't need to
    LLRTSIM = .TRUE.
    DO JDUPLICATE = 1, INPROC-1  
      IDUPLICATE = JPROF(JDUPLICATE)   

    IF (     (YD_MWAVE_RAD (IDUPLICATE) % JROF == YD_MWAVE_RAD (I) % JROF) &
      & .AND. (YD_MWAVE_RAD (IDUPLICATE) % PROC == YD_MWAVE_RAD (I) % PROC) ) THEN
        IF( (.NOT. LREPRO4DVAR) .AND. (MWAVE_ID(JSAT) % LGRIDPOINT  .OR. &
          &  ABS(ZRAD_ZEN(JRT(JDUPLICATE)) - YD_MWAVE_RAD (I) % ZENITH) < 0.2_JPRB) ) THEN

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

      ZPHYS_T2M_FW  (INRT) = YD_MWAVE_PHYS_FW (I) % T2M
      ZPHYS_Q2M_FW  (INRT) = YD_MWAVE_PHYS_FW (I) % Q2M
      ZPHYS_U10_FW  (INRT) = YD_MWAVE_PHYS_FW (I) % U10
      ZPHYS_V10_FW  (INRT) = YD_MWAVE_PHYS_FW (I) % V10
      ZPHYS_TSFC_FW (INRT) = YD_MWAVE_PHYS_FW (I) % TSK 

      ZPHYS_LSM     (INRT) = YD_MWAVE_PHYS_FW (I) % LSM
      ZPHYS_SIM     (INRT) = YD_MWAVE_PHYS_FW (I) % SIM
      ZPHYS_ELEVATION (INRT) = YD_MWAVE_PHYS_FW (I) % OROG / RG ! convert to metres

      ZCFRAC_FW (INRT) = YD_MWAVE_RAD (I) % DIAG (IMWAVE_CFRAC)

      ZRAD_ZEN  (INRT) = YD_MWAVE_RAD (I) % ZENITH
      ZPHYS_LAT (INRT) = YD_MWAVE_RAD (I) % LAT 

      IF ( YD_MWAVE_RAD (I) % AZIMUTH /= RMISSING_ANGLE .AND. LDREVISED_AZIMUTH) THEN 
        ZRAD_AZI (INRT) = YD_MWAVE_RAD (I) % AZIMUTH
      ELSE
        ! Set azimuth angle to RMDI to trigger FASTEM-2 behaviour, i.e.
        ! no azimuth dependence.
        ZRAD_AZI (INRT) = RMDI 
      ENDIF

      ZRAD_EE_FW (INRT,1:INCHAN) = YD_MWAVE_RAD (I) % EMIS_RTIN (1:INCHAN)

      ZPHYS_P_TL    (INRT,1:KLEV)   = YD_MWAVE_PHYS_TL (I) % P   (1:KLEV)
      ZPHYS_PH_TL   (INRT,1:KLEV+1) = YD_MWAVE_PHYS_TL (I) % PH  (1:KLEV+1)
      ZPHYS_T_TL    (INRT,1:KLEV)   = YD_MWAVE_PHYS_TL (I) % T   (1:KLEV) 
      ZPHYS_Q_TL    (INRT,1:KLEV)   = YD_MWAVE_PHYS_TL (I) % Q   (1:KLEV) 
 
      ZPHYS_CWC_TL  (INRT,1:KLEV)   = YD_MWAVE_PHYS_TL (I) % CWC (1:KLEV) 
      ZPHYS_CIC_TL  (INRT,1:KLEV)   = YD_MWAVE_PHYS_TL (I) % CIC (1:KLEV) 
      ZPHYS_CC_TL   (INRT,1:KLEV)   = YD_MWAVE_PHYS_TL (I) % CC  (1:KLEV)

      ZPHYS_T2M_TL  (INRT) = YD_MWAVE_PHYS_TL (I) % T2M
      ZPHYS_Q2M_TL  (INRT) = YD_MWAVE_PHYS_TL (I) % Q2M
      ZPHYS_U10_TL  (INRT) = YD_MWAVE_PHYS_TL (I) % U10
      ZPHYS_V10_TL  (INRT) = YD_MWAVE_PHYS_TL (I) % V10
      ZPHYS_TSFC_TL (INRT) = YD_MWAVE_PHYS_TL (I) % TSK 

      ZCFRAC_TL (INRT) = ZCFRAC_PHYS_TL(I)

      ! Convert to kg/kg 
      CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN=.TRUE., &
        & PFLUX_FW = YD_MWAVE_PHYS_FW(I) % RFL, PCONT_FW = ZPHYS_RAIN_FW (INRT,1:KLEV), &
        & PPRES_FW = YD_MWAVE_PHYS_FW(I) % P,   PTEMP_FW = YD_MWAVE_PHYS_FW(I) % T,     &
        & PFLUX_TL = YD_MWAVE_PHYS_TL(I) % RFL, PCONT_TL = ZPHYS_RAIN_TL (INRT,1:KLEV), &
        & PPRES_TL = YD_MWAVE_PHYS_TL(I) % P,   PTEMP_TL = YD_MWAVE_PHYS_TL(I) % T      )

      CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN=.FALSE., &
        & PFLUX_FW = YD_MWAVE_PHYS_FW(I) % SFL, PCONT_FW = ZPHYS_SNOW_FW (INRT,1:KLEV), &
        & PPRES_FW = YD_MWAVE_PHYS_FW(I) % P,   PTEMP_FW = YD_MWAVE_PHYS_FW(I) % T,     &
        & PFLUX_TL = YD_MWAVE_PHYS_TL(I) % SFL, PCONT_TL = ZPHYS_SNOW_TL (INRT,1:KLEV), &
        & PPRES_TL = YD_MWAVE_PHYS_TL(I) % P,   PTEMP_TL = YD_MWAVE_PHYS_TL(I) % T      )

      CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN=.TRUE., &
        & PFLUX_FW = YD_MWAVE_PHYS_FW(I) % CRFL, PCONT_FW = ZPHYS_CRAIN_FW (INRT,1:KLEV), &
        & PPRES_FW = YD_MWAVE_PHYS_FW(I) % P,    PTEMP_FW = YD_MWAVE_PHYS_FW(I) % T,      &
        & PFLUX_TL = YD_MWAVE_PHYS_TL(I) % CRFL, PCONT_TL = ZPHYS_CRAIN_TL (INRT,1:KLEV), &
        & PPRES_TL = YD_MWAVE_PHYS_TL(I) % P,    PTEMP_TL = YD_MWAVE_PHYS_TL(I) % T      )

      CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN=.FALSE., &
        & PFLUX_FW = YD_MWAVE_PHYS_FW(I) % CSFL, PCONT_FW = ZPHYS_CSNOW_FW (INRT,1:KLEV), &
        & PPRES_FW = YD_MWAVE_PHYS_FW(I) % P,    PTEMP_FW = YD_MWAVE_PHYS_FW(I) % T,      &
        & PFLUX_TL = YD_MWAVE_PHYS_TL(I) % CSFL, PCONT_TL = ZPHYS_CSNOW_TL (INRT,1:KLEV), &
        & PPRES_TL = YD_MWAVE_PHYS_TL(I) % P,    PTEMP_TL = YD_MWAVE_PHYS_TL(I) % T      )

    ELSE

      ! This observation will not be explicitly simulated but will
      ! use R/T output from another observation at same grid point
      JRT(INPROC) = JRT(JDUPLICATE)

    ENDIF

    ! Adjoint & TL only : save time by not computing channels with v. high errors.
    ! Where several observations are grouped into one R/T calculation, the smallest 
    ! error will apply.
    DO ICH = 1, INCHAN
      IF (YD_MWAVE_RAD (I) % OERR(ICH) < RLIMIT_OBS_ERR &
       &  .AND. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (ICH)) ) THEN
          LLUSE_CHANNEL(JRT(INPROC),ICH) = LLUSE_CHANNEL(JRT(INPROC),ICH) .OR. .TRUE.
      ENDIF
    ENDDO

  ENDIF
ENDDO                          

IF (INRT > 0) THEN
                              
  !* RTTOV-SCATT
  CALL MWAVE_OBSOP_RTTOV_TL (KLEV, INRT, & ! in: levels, profiles
    &  INCHAN                           , &  ! in: channels
    &  LLUSE_CHANNEL  (1:INRT,1:INCHAN), & ! in: which channels to do computations for
    &  LDREVISED_AZIMUTH              , &  ! in: new RWD ocean emis scheme
    &  JSAT                             , &  ! in: satellite/sensor index
    &  ZPHYS_P_FW    (1:INRT,:)       , &  ! in: pressure
    &  ZPHYS_PH_FW   (1:INRT,:)       , &  ! in: pressure half levels
    &  ZPHYS_T_FW    (1:INRT,:)       , &  ! in: temperature
    &  ZPHYS_Q_FW    (1:INRT,:)       , &  ! in: spec. humidity
    &  ZPHYS_RAIN_FW  (1:INRT,:)      , &  ! in: rain mmr (large scale)
    &  ZPHYS_SNOW_FW  (1:INRT,:)      , &  ! in: snow mmr (large scale)
    &  ZPHYS_CRAIN_FW (1:INRT,:)      , &  ! in: rain mmr (convective)
    &  ZPHYS_CSNOW_FW (1:INRT,:)      , &  ! in: snow mmr (convective)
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
    &  ZRAD_ZEN      (1:INRT)         , &  ! in: satellite zenith angle
    &  ZRAD_AZI      (1:INRT)         , &  ! in: satellite azimuth angle
    &  ZPHYS_P_TL    (1:INRT,:)       , &  ! in: pressure, TL
    &  ZPHYS_PH_TL   (1:INRT,:)       , &  ! in: pressure half levels, TL
    &  ZPHYS_T_TL    (1:INRT,:)       , &  ! in: temperature, TL
    &  ZPHYS_Q_TL    (1:INRT,:)       , &  ! in: spec. humidity, TL
    &  ZPHYS_RAIN_TL  (1:INRT,:)      , &  ! in: rain mmr (large scale)
    &  ZPHYS_SNOW_TL  (1:INRT,:)      , &  ! in: snow mmr (large scale)
    &  ZPHYS_CRAIN_TL (1:INRT,:)      , &  ! in: rain mmr (convective)
    &  ZPHYS_CSNOW_TL (1:INRT,:)      , &  ! in: snow mmr (convective)
    &  ZPHYS_CWC_TL  (1:INRT,:)       , &  ! in: cloud water content, TL 
    &  ZPHYS_CIC_TL  (1:INRT,:)       , &  ! in: cloud ice content, TL 
    &  ZPHYS_CC_TL   (1:INRT,:)       , &  ! in: cloud coverage, TL    
    &  ZPHYS_T2M_TL  (1:INRT)         , &  ! in: 2m-temperature, TL
    &  ZPHYS_Q2M_TL  (1:INRT)         , &  ! in: 2m-spec. humdity, TL                            
    &  ZPHYS_U10_TL  (1:INRT)         , &  ! in: 10m-u windspeed, TL
    &  ZPHYS_V10_TL  (1:INRT)         , &  ! in: 10m-v windspeed, TL
    &  ZPHYS_TSFC_TL (1:INRT)         , &  ! in: skin temperature, TL      
    &  ZCFRAC_TL     (1:INRT)         , &  ! in: cloud frac TL  
    &  ZRAD_EE_FW    (1:INRT,1:INCHAN), &  ! inout: emissivity
    &  ZRAD_TB_FW    (1:INRT,1:INCHAN), &  ! out: TB's
    &  ZRAD_TB_TL    (1:INRT,1:INCHAN))    ! out: TB's, TL

  !* Restore to kproma-array                     
  DO IPROF = 1, INPROC
    I = JPROF (IPROF)
    IRT = JRT (IPROF)

    YD_MWAVE_RAD (I) % FW    (1:INCHAN) = ZRAD_TB_FW (IRT,1:INCHAN)
    YD_MWAVE_RAD (I) % EMIS_RTIN (1:INCHAN) = ZRAD_EE_FW (IRT,1:INCHAN)
    DO ICH = 1, INCHAN
      IF (MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (ICH))) THEN
        YD_MWAVE_RAD (I) % TL (ICH) = ZRAD_TB_TL (IRT,ICH)
      ELSE
        YD_MWAVE_RAD (I) % TL (ICH) = 0.0_JPRB
      ENDIF
    ENDDO
  ENDDO
ENDIF

IF (LDMWAVE_TEST .AND. INRT > 0) THEN

  !* Adjoint test
  CALL MWAVE_OBSOP_RTTOV_ADTEST (KLEV, INRT, &
    &  INCHAN                           , &  ! in: channels, max. channels
    &  lluse_channel  (1:inrt,1:inchan), & ! in: which channels to do computations for
    &  ldrevised_azimuth              , &  ! in: new RWD ocean emis scheme
    &  jsat                             , &  ! in: satellite/sensor index
    &  zphys_p_fw    (1:inrt,:)       , &  ! in: pressure
    &  zphys_ph_fw   (1:inrt,:)       , &  ! in: pressure half levels
    &  zphys_t_fw    (1:inrt,:)       , &  ! in: temperature
    &  zphys_q_fw    (1:inrt,:)       , &  ! in: spec. humidity
    &  zphys_rain_fw (1:inrt,:)       , &  ! in: rain mmr (large scale)
    &  zphys_snow_fw (1:inrt,:)       , &  ! in: snow mmr (large scale)
    &  zphys_crain_fw(1:inrt,:)       , &  ! in: rain mmr (convective)
    &  zphys_csnow_fw(1:inrt,:)       , &  ! in: snow mmr (convective)
    &  zphys_cwc_fw  (1:inrt,:)       , &  ! in: cloud water content 
    &  zphys_cic_fw  (1:inrt,:)       , &  ! in: cloud ice content 
    &  zphys_cc_fw   (1:inrt,:)       , &  ! in: cloud coverage    
    &  zphys_t2m_fw  (1:inrt)         , &  ! in: 2m-temperature
    &  zphys_q2m_fw  (1:inrt)         , &  ! in: 2m-spec. humdity                            
    &  zphys_u10_fw  (1:inrt)         , &  ! in: 10m-u windspeed
    &  zphys_v10_fw  (1:inrt)         , &  ! in: 10m-v windspeed
    &  zphys_tsfc_fw (1:inrt)         , &  ! in: skin temperature 
    &  zcfrac_fw     (1:inrt)         , &  ! in: cloud frac FW 
    &  zphys_sim     (1:inrt)         , &  ! in: sea-ice mask 
    &  zphys_lat     (1:inrt)         , &  ! in: latitude (degrees)    
    &  zphys_elevation (1:inrt)       , &  ! in: surface elevation (m)   
    &  zrad_zen      (1:inrt)         , &  ! in: satellite zenith angle        
    &  zrad_azi      (1:inrt)         , &  ! in: satellite azimuth angle      
    &  zphys_p_tl    (1:inrt,:)       , &  ! in: pressure, TL
    &  zphys_ph_tl   (1:inrt,:)       , &  ! in: pressure half levels, TL
    &  zphys_t_tl    (1:inrt,:)       , &  ! in: temperature, TL
    &  zphys_q_tl    (1:inrt,:)       , &  ! in: spec. humidity, TL
    &  zphys_rain_tl (1:inrt,:)       , &  ! in: rain mmr (large scale)
    &  zphys_snow_tl (1:inrt,:)       , &  ! in: snow mmr (large scale)
    &  zphys_crain_tl(1:inrt,:)       , &  ! in: rain mmr (convective)
    &  zphys_csnow_tl(1:inrt,:)       , &  ! in: snow mmr (convective)
    &  zphys_cwc_tl  (1:inrt,:)       , &  ! in: cloud water content, TL 
    &  zphys_cic_tl  (1:inrt,:)       , &  ! in: cloud ice content, TL 
    &  zphys_cc_tl   (1:inrt,:)       , &  ! in: cloud coverage, TL    
    &  zphys_t2m_tl  (1:inrt)         , &  ! in: 2m-temperature, TL
    &  zphys_q2m_tl  (1:inrt)         , &  ! in: 2m-spec. humdity, TL                            
    &  zphys_u10_tl  (1:inrt)         , &  ! in: 10m-u windspeed, TL
    &  zphys_v10_tl  (1:inrt)         , &  ! in: 10m-v windspeed, TL
    &  zphys_tsfc_tl (1:inrt)         , &
    &  zcfrac_tl     (1:inrt)         , &  ! in: cloud frac TL 
    &  zrad_ee_fw    (1:inrt,1:inchan) )            !     
ENDIF

! Perform VarBC bias correction
IF (LVARBC .AND. .NOT. LLTESTAD) THEN

  ! Fill arrays for varbc
  DO I = 1, KOBS    

    ICOUNT(I)            = INCHAN
    IXVARBC(I,1:INCHAN)  = YD_MWAVE_RAD (I) % VARBC_IX (1:INCHAN)
    ZNV(I)               = YD_MWAVE_RAD (I) % NVANG
    ZSOLZENANG(I)        = RMDI ! not needed for all-sky yet
    ZSOLHOUR(I)          = MOD( YD_MWAVE_RAD (I) % OBTIME / 10000 &
                       & + MOD( YD_MWAVE_RAD (I) % OBTIME / 100, 100) / 60.0_JPRB &
                       & + YD_MWAVE_RAD (I) % LON / 15.0_JPRB + 24.0_JPRB, 24.0_JPRB) 
    ZLAT(I)              = YD_MWAVE_RAD (I) % LAT
    ZLON(I)              = YD_MWAVE_RAD (I) % LON
    IF (ZLON(I) < 0.0_JPRB) ZLON(I) = ZLON(I) + 360.0_JPRB 
    ZRAD_BIAS_TL(I,:)    = 0.0_JPRB
    ZPHYS_P_FW(I,1:KLEV) = YD_MWAVE_PHYS_FW (I) % P (1:KLEV) ! ugly to copy but F90 leaves no choice?
    ZPHYS_Z_FW(I,1:KLEV) = YD_MWAVE_PHYS_FW (I) % Z (1:KLEV)
    ZPHYS_Q_FW(I,1:KLEV) = YD_MWAVE_PHYS_FW (I) % Q (1:KLEV)
    ZPHYS_LSM(I)         = YD_MWAVE_PHYS_FW (I) % LSM
    ZPHYS_SIM(I)         = YD_MWAVE_PHYS_FW (I) % SIM
    ZPHYS_TSFC_FW(I)     = YD_MWAVE_PHYS_FW (I) % TSK
    ZPHYS_U10_FW(I)      = YD_MWAVE_PHYS_FW (I) % U10
    ZPHYS_V10_FW(I)      = YD_MWAVE_PHYS_FW (I) % V10

  ENDDO

  ! VarBC predictor computations  
  ZXPRED(:,:)=RMDI
  CALL VARBC_PRED_RAD (KOBS, KOBS, &
   & ZPHYS_P_FW, ZPHYS_Z_FW, ZPHYS_Q_FW, ZPHYS_LSM, &
   & ZPHYS_SIM, ZPHYS_TSFC_FW, ZPHYS_U10_FW, ZPHYS_V10_FW, &
   & ZNV, ZSOLZENANG, ZSOLHOUR, &
   & KLEV, JPMXNPRED, ZXPRED, LDSTATS=.FALSE.)

  ! VarBC bias computation 
  CALL VARBC_BIASTL (IXVARBC(:,1:MAXVAL(ICOUNT)), MAXVAL(ICOUNT), ICOUNT, KOBS, KOBS, &
   & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZRAD_BIAS_TL(:,1:MAXVAL(ICOUNT)))

ELSE
  ZRAD_BIAS_TL(:,:) = 0.0_JPRB
ENDIF

! Store bias
DO I = 1, KOBS
  DO ICH = 1,INCHAN
    IF ( MWAVE_OK(YD_MWAVE_RAD (I) % SCREEN(ICH)) ) THEN 
      YD_MWAVE_RAD (I) % TL (ICH) = YD_MWAVE_RAD (I) % TL (ICH) &
                                 & + ZRAD_BIAS_TL (I,ICH)
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK ('MWAVE_OBSOP_TL',1,ZHOOK_HANDLE) 

END SUBROUTINE MWAVE_OBSOP_TL
