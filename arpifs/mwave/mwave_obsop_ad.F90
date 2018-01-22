SUBROUTINE MWAVE_OBSOP_AD (ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                         & KOBS, KLEV, KMAXCHANNELS, &   ! in: dimensions
      &  kbl, &                                          ! in: gp block         
      &  yd_mwave_phys_fw, yd_mwave_phys_ad, yd_mwave_rad, & ! in/out: 2d/3d fields, FW/AD
      &  ldmwave_adtest)

!**** Adjoint of observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    December 2005

!     1. Call AD of RTTOV-interface of observation operator

!     MWAVE_OBSOP_AD is called from CALLPARAD (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Recoded to outsource phys operators to CALLPAR and 
!                               Use new F90   types
!     21-Nov-2007     A. Geer   RTTOV9 compatible
!     23 April 2008   A. Geer   Extension to multiple sensors
!     23 Sept  2008   A. Geer   Deal with zenith angles and elevation; recalculate obs error
!     09 Mar  2009    W. Bell   Add azimuth angles for windsat-like sensors
!     10 June  2009   A. Geer   Per-channel status flag and passive mode enabled.
!     16-Dec-2009     F. Karbou Surface emissivity estimation
!     07-Apr-2010     A. Geer   Cloud / precip fraction consistent with physics 
!     21-Sep-2010     A. Geer   All-sky AMSU-A
!     20-Apr-2011     A. Geer   Rescale snow only for AMSU-A 
!     14-Dec-2011     A. Geer   Runs in obs space (HOP) rather than model (CALLPAR)
!     20-Nov-2012     A. Geer   Bugfix: ignore adjoint when status is not OK
!     13-Dec-2012     A. Geer   Use mass mixing ratio; remove snow rescaling
!     10-Feb-2014     A. Geer   Optional M. Kazumori azimuth scheme
!     13-Jan-2015     A. Geer   Variable zenith angles for Windsat and GMI
!     13-Jan-2015     A. Geer   "Clear-sky in all-sky" option
!     28-Jul-2015     A. Geer   Pre-OOPS cleaning: VarBC moved to hopad 
!     14-Oct-2016     P. Weston Relax coast screening for sounder channels
!     28-Feb-2017     C. Lupu   RTTOV 12.1 updates

!**** MODULES      

!* KIND     
USE PARKIND1,   ONLY: JPIM, JPRB
USE YOMHOOK ,   ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMMWAVE,   ONLY: MWAVE_PHYS_TYPE, MWAVE_RAD_TYPE, MWAVE_ID, & 
                    & RLIMIT_OBS_ERR, MWAVE_LAND, MWAVE_OCEAN, MWAVE_COAST, MWAVE_NEGATIVE_Q, &
                    & MWAVE_OK, MWAVE_OK_A1, MWAVE_CHAN_TROP, &
                    & MWAVE_SEA_ICE_ASSIM, MWAVE_SNOW_ASSIM
USE PARMWAVE,   ONLY: RMISSING_ANGLE, IMWAVE_CFRAC, RMOSTLY_OCEAN, RMOSTLY_LAND
USE YOMCST  ,   ONLY: RG
USE YOMANCS,    ONLY: RMDI
USE YOMVAR,     ONLY: LREPRO4DVAR
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE YOMCOCTP,   ONLY: NSSMI

IMPLICIT NONE
          
!* Common variables
TYPE(IFS_DBASE_VIEW), INTENT(INOUT)        :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER (KIND=JPIM), INTENT    (IN)    :: KOBS, KLEV, KMAXCHANNELS
INTEGER (KIND=JPIM), INTENT    (IN)    :: KBL

TYPE (MWAVE_PHYS_TYPE), INTENT (INOUT) :: YD_MWAVE_PHYS_FW (KOBS), YD_MWAVE_PHYS_AD (KOBS)
TYPE (MWAVE_RAD_TYPE) , INTENT (INOUT) :: YD_MWAVE_RAD     (KOBS)

LOGICAL, INTENT(IN), OPTIONAL :: LDMWAVE_ADTEST

!* OTHER
INTEGER (KIND=JPIM) :: IPROF, INPROC, INRT, I, INCHAN, ICH, JSAT, JDUPLICATE, IRT
INTEGER (KIND=JPIM) :: IDUPLICATE
INTEGER (KIND=JPIM), DIMENSION (KOBS) :: JRT
INTEGER (KIND=JPIM), DIMENSION (KOBS) :: JPROF
INTEGER (KIND=JPIM)                   :: fastem_version       = 6 

REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV+1) :: ZPHYS_PH_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_RAIN_FW, ZPHYS_SNOW_FW, ZPHYS_CRAIN_FW, ZPHYS_CSNOW_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_CWC_FW, ZPHYS_CIC_FW , ZPHYS_CC_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_P_FW, ZPHYS_T_FW, ZPHYS_Z_FW, ZPHYS_Q_FW
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_U10_FW, ZPHYS_V10_FW , ZPHYS_T2M_FW , ZPHYS_Q2M_FW
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_LSM, ZPHYS_SIM, ZPHYS_TSFC_FW, ZPHYS_LAT, ZPHYS_ELEVATION
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZRAD_AZI
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_ZEN

REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV+1) :: ZPHYS_PH_AD  
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_RAIN_AD, ZPHYS_SNOW_AD, ZPHYS_CRAIN_AD, ZPHYS_CSNOW_AD  
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_CWC_AD, ZPHYS_CIC_AD , ZPHYS_CC_AD
REAL    (KIND=JPRB), DIMENSION (KOBS,KLEV)   :: ZPHYS_P_AD  , ZPHYS_T_AD   , ZPHYS_Q_AD  
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_U10_AD, ZPHYS_V10_AD , ZPHYS_T2M_AD , ZPHYS_Q2M_AD
REAL    (KIND=JPRB), DIMENSION (KOBS)        :: ZPHYS_TSFC_AD
             
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_TB_FW
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_TB_AD
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_TB_AD_CLR
REAL    (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZRAD_EE_FW

REAL    (KIND=JPRB), DIMENSION (KOBS)              :: ZCFRAC_FW, ZCFRAC_AD

INTEGER (KIND=JPIM)                                :: ISCANPOS(1)
REAL    (KIND=JPRB)                                :: ZZEANG(1), ZNVANG(1)

LOGICAL :: LLUSE_CHANNEL(KOBS,KMAXCHANNELS)
LOGICAL :: LLTESTAD
LOGICAL :: LLRTSIM(KOBS)

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
#include "mwave_obsop_rttov_ad.intfb.h"
#include "mwave_cpfrac.intfb.h"
#include "mwave_flux_to_mmr.intfb.h"
#include "hsatang.intfb.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_OBSOP_AD',0,ZHOOK_HANDLE)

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

!* Re-check land-sea contamination (resolution dependent) and for negative q after screening
  IF (MWAVE_ID(JSAT) % OBS_OVER_LAND) THEN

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

  !* Calculate cloud / precip fraction
  CALL MWAVE_CPFRAC ( &
   & KLEV, &                 ! in  : dimensions   
   & jsat,            &      ! in : satellite ID (for mwave) 
   & yd_mwave_phys_fw (i), & ! in: 2d/3d fields, FW
   & yd_mwave_rad (i) % diag (imwave_cfrac))  ! out: cloud/precip fraction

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
LLUSE_CHANNEL(:,:) = .FALSE.

ZRAD_TB_AD (:,:) = 0.0_JPRB
ZRAD_TB_AD_CLR (:,:) = 0.0_JPRB

DO I = 1, KOBS

  IF ( MWAVE_OK_A1(YD_MWAVE_RAD (I) % SCREEN(1:INCHAN)) ) THEN 

    INPROC = INPROC + 1
    JPROF (INPROC) = I

    ! avoid simulating the same grid point more than once, if we don't need to
    LLRTSIM(INPROC) = .TRUE.
    DO JDUPLICATE = 1, INPROC-1  
      IDUPLICATE = JPROF(JDUPLICATE)     

      IF (     (YD_MWAVE_RAD (IDUPLICATE) % JROF == YD_MWAVE_RAD (I) % JROF) &
       & .AND. (YD_MWAVE_RAD (IDUPLICATE) % PROC == YD_MWAVE_RAD (I) % PROC) ) THEN
        IF( (.NOT. LREPRO4DVAR) .AND. (MWAVE_ID(JSAT) % LGRIDPOINT  .OR. &
         &  ALL(ABS(ZRAD_ZEN(JRT(JDUPLICATE),1:INCHAN) - YD_MWAVE_RAD (I) % ZENITH(1:INCHAN)) < 0.2_JPRB)) ) THEN

          LLRTSIM(INPROC) = .FALSE. 
          EXIT

        ENDIF
      ENDIF
    ENDDO    

    IF(LLRTSIM(INPROC)) THEN

      INRT = INRT + 1
      JRT(INPROC) = INRT

      ZPHYS_P_FW    (INRT,1:KLEV)   = YD_MWAVE_PHYS_FW (I) % P   (1:KLEV)
      ZPHYS_PH_FW   (INRT,1:KLEV+1) = YD_MWAVE_PHYS_FW (I) % PH  (1:KLEV+1)
      ZPHYS_T_FW    (INRT,1:KLEV)   = YD_MWAVE_PHYS_FW (I) % T   (1:KLEV) 
      ZPHYS_Z_FW    (INRT,1:KLEV)   = YD_MWAVE_PHYS_FW (I) % Z   (1:KLEV) 
      ZPHYS_Q_FW    (INRT,1:KLEV)   = YD_MWAVE_PHYS_FW (I) % Q   (1:KLEV) 

      ! Convert to kg/kg 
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

    !* Set input perturbations
    DO ICH = 1, INCHAN
      IF (MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (ICH))) THEN
        IF( .NOT. MWAVE_ID (JSAT) % LCLEAR (ICH) ) THEN
          ! Normal all-sky approach
          ZRAD_TB_AD (JRT(INPROC),ICH) = ZRAD_TB_AD (JRT(INPROC),ICH) + &
            & YD_MWAVE_RAD (I) % AD (ICH)
        ELSE
          ! Optional clear-sky approach
          ZRAD_TB_AD_CLR (JRT(INPROC),ICH) = ZRAD_TB_AD_CLR (JRT(INPROC),ICH) + &
            & YD_MWAVE_RAD (I) % AD (ICH)
        ENDIF
      ENDIF
    ENDDO
  ENDIF
ENDDO                          

IF (INRT > 0) THEN
                              
  !* RTTOV-SCATT
  ZPHYS_P_AD    (:,:) = 0.0_JPRB 
  ZPHYS_PH_AD   (:,:) = 0.0_JPRB
  ZPHYS_T_AD    (:,:) = 0.0_JPRB
  ZPHYS_Q_AD    (:,:) = 0.0_JPRB
  
  ZPHYS_T2M_AD  (:)   = 0.0_JPRB
  ZPHYS_Q2M_AD  (:)   = 0.0_JPRB
  ZPHYS_U10_AD  (:)   = 0.0_JPRB
  ZPHYS_V10_AD  (:)   = 0.0_JPRB
  ZPHYS_TSFC_AD (:)   = 0.0_JPRB
  
  ZPHYS_RAIN_AD  (:,:) = 0.0_JPRB 
  ZPHYS_SNOW_AD  (:,:) = 0.0_JPRB 
  ZPHYS_CRAIN_AD (:,:) = 0.0_JPRB 
  ZPHYS_CSNOW_AD (:,:) = 0.0_JPRB 
  ZPHYS_CWC_AD  (:,:) = 0.0_JPRB 
  ZPHYS_CIC_AD  (:,:) = 0.0_JPRB 
  ZPHYS_CC_AD   (:,:) = 0.0_JPRB 
  ZCFRAC_AD     (:) = 0.0_JPRB 

  CALL MWAVE_OBSOP_RTTOV_AD (KLEV, INRT, & ! in: levels, profiles
    &  INCHAN                           , &  ! in: channels
    &  LLUSE_CHANNEL  (1:INRT,1:INCHAN), & ! in: which channels to do computations for
    &  JSAT                             , &  ! in: satellite/sensor index
    &  ZPHYS_P_FW    (1:INRT,:)       , &  ! in: pressure
    &  ZPHYS_PH_FW   (1:INRT,:)       , &  ! in: pressure half levels
    &  ZPHYS_T_FW    (1:INRT,:)       , &  ! in: temperature
    &  ZPHYS_Q_FW    (1:INRT,:)       , &  ! in: spec. humidity
    &  ZPHYS_RAIN_FW (1:INRT,:)       , &  ! in: rain mmr (large scale)
    &  ZPHYS_SNOW_FW (1:INRT,:)       , &  ! in: snow mmr (large scale)
    &  ZPHYS_CRAIN_FW(1:INRT,:)       , &  ! in: rain mmr (convective)
    &  ZPHYS_CSNOW_FW(1:INRT,:)       , &  ! in: snow mmr (convective)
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
    &  ZPHYS_P_AD    (1:INRT,:)       , &  ! inout: pressure, AD
    &  ZPHYS_PH_AD   (1:INRT,:)       , &  ! inout: pressure half levels, AD
    &  ZPHYS_T_AD    (1:INRT,:)       , &  ! inout: temperature, AD
    &  ZPHYS_Q_AD    (1:INRT,:)       , &  ! inout: spec. humidity, AD
    &  ZPHYS_RAIN_AD (1:INRT,:)       , &  ! in: rain mmr (large scale)
    &  ZPHYS_SNOW_AD (1:INRT,:)       , &  ! in: snow mmr (large scale)
    &  ZPHYS_CRAIN_AD(1:INRT,:)       , &  ! in: rain mmr (convective)
    &  ZPHYS_CSNOW_AD(1:INRT,:)       , &  ! in: snow mmr (convective)
    &  ZPHYS_CWC_AD  (1:INRT,:)       , &  ! inout: cloud water content, AD 
    &  ZPHYS_CIC_AD  (1:INRT,:)       , &  ! inout: cloud ice content, AD 
    &  ZPHYS_CC_AD   (1:INRT,:)       , &  ! inout: cloud coverage, AD    
    &  ZPHYS_T2M_AD  (1:INRT)         , &  ! inout: 2m-temperature, AD
    &  ZPHYS_Q2M_AD  (1:INRT)         , &  ! inout: 2m-spec. humdity, AD                            
    &  ZPHYS_U10_AD  (1:INRT)         , &  ! inout: 10m-u windspeed, AD
    &  ZPHYS_V10_AD  (1:INRT)         , &  ! inout: 10m-v windspeed, AD
    &  ZPHYS_TSFC_AD (1:INRT)         , &  ! inout: skin temperature, AD      
    &  ZCFRAC_AD     (1:INRT)         , &  ! inout: cloud frac AD     
    &  ZRAD_EE_FW    (1:INRT,1:INCHAN), &  ! inout: emissivity  
    &  ZRAD_TB_FW    (1:INRT,1:INCHAN), &  ! out: TB's
    &  ZRAD_TB_AD    (1:INRT,1:INCHAN), &  ! in:  TB's, AD - all-sky
    &  ZRAD_TB_AD_CLR(1:INRT,1:INCHAN))    ! in:  TB's, AD - clear-sky

  !* Restore to kproma-array                     
  DO IPROF = 1, INPROC
    I = JPROF (IPROF)
    IRT = JRT (IPROF)

    YD_MWAVE_RAD (I) % FW (1:INCHAN) = ZRAD_TB_FW (IRT,1:INCHAN)
    YD_MWAVE_RAD (I) % EMIS_RTIN (1:INCHAN) = ZRAD_EE_FW (IRT,1:INCHAN)

    IF(LLRTSIM(IPROF)) THEN
  
      !* Calculate condensate paths and cloud / precip fraction - adjoint
      CALL MWAVE_CPFRAC ( &
        & KLEV, &                  ! in  : dimensions   
        & jsat, &                  ! in : satellite ID (for mwave) 
        & yd_mwave_phys_fw (i), &  ! in: 2d/3d fields, FW
        & zcfrac_fw(irt), &        ! out: cloud/precip fraction
        & yd_mwave_phys_ad = yd_mwave_phys_ad (i), &  ! inout: 2d/3d fields, AD
        & pcfrac_ad        = zcfrac_ad(irt))          ! in: AD cloud/precip fraction

      YD_MWAVE_PHYS_AD (I) % U10 = YD_MWAVE_PHYS_AD (I) % U10 + ZPHYS_U10_AD  (IRT)           
      YD_MWAVE_PHYS_AD (I) % V10 = YD_MWAVE_PHYS_AD (I) % V10 + ZPHYS_V10_AD  (IRT)                
      YD_MWAVE_PHYS_AD (I) % T2M = YD_MWAVE_PHYS_AD (I) % T2M + ZPHYS_T2M_AD  (IRT)             
      YD_MWAVE_PHYS_AD (I) % Q2M = YD_MWAVE_PHYS_AD (I) % Q2M + ZPHYS_Q2M_AD  (IRT)                               
      YD_MWAVE_PHYS_AD (I) % TSK = YD_MWAVE_PHYS_AD (I) % TSK + ZPHYS_TSFC_AD (IRT) 
              
      ZPHYS_U10_AD  (IRT) = 0.0_JPRB           
      ZPHYS_V10_AD  (IRT) = 0.0_JPRB                
      ZPHYS_T2M_AD  (IRT) = 0.0_JPRB             
      ZPHYS_Q2M_AD  (IRT) = 0.0_JPRB                               
      ZPHYS_TSFC_AD (IRT) = 0.0_JPRB 
       
      YD_MWAVE_PHYS_AD (I) % P  (1:KLEV)   = YD_MWAVE_PHYS_AD (I) % P  (1:KLEV)   + ZPHYS_P_AD   (IRT,1:KLEV)
      YD_MWAVE_PHYS_AD (I) % PH (1:KLEV+1) = YD_MWAVE_PHYS_AD (I) % PH (1:KLEV+1) + ZPHYS_PH_AD  (IRT,1:KLEV+1)
      YD_MWAVE_PHYS_AD (I) % T  (1:KLEV)   = YD_MWAVE_PHYS_AD (I) % T  (1:KLEV)   + ZPHYS_T_AD   (IRT,1:KLEV)
      YD_MWAVE_PHYS_AD (I) % Q  (1:KLEV)   = YD_MWAVE_PHYS_AD (I) % Q  (1:KLEV)   + ZPHYS_Q_AD   (IRT,1:KLEV)

      ZPHYS_P_AD   (IRT,1:KLEV)   = 0.0_JPRB
      ZPHYS_PH_AD  (IRT,1:KLEV+1) = 0.0_JPRB
      ZPHYS_T_AD   (IRT,1:KLEV)   = 0.0_JPRB
      ZPHYS_Q_AD   (IRT,1:KLEV)   = 0.0_JPRB
                                
      CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN = .TRUE., &
        & PFLUX_FW = YD_MWAVE_PHYS_FW(I) % RFL, PCONT_FW = ZPHYS_RAIN_FW (IRT,1:KLEV), &
        & PPRES_FW = YD_MWAVE_PHYS_FW(I) % P,   PTEMP_FW = YD_MWAVE_PHYS_FW(I) % T,    &
        & PFLUX_AD = YD_MWAVE_PHYS_AD(I) % RFL, PCONT_AD = ZPHYS_RAIN_AD (IRT,1:KLEV), &
        & PPRES_AD = YD_MWAVE_PHYS_AD(I) % P,   PTEMP_AD = YD_MWAVE_PHYS_AD(I) % T     )

      CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN = .FALSE., &
        & PFLUX_FW = YD_MWAVE_PHYS_FW(I) % SFL, PCONT_FW = ZPHYS_SNOW_FW (IRT,1:KLEV), &
        & PPRES_FW = YD_MWAVE_PHYS_FW(I) % P,   PTEMP_FW = YD_MWAVE_PHYS_FW(I) % T,    &
        & PFLUX_AD = YD_MWAVE_PHYS_AD(I) % SFL, PCONT_AD = ZPHYS_SNOW_AD (IRT,1:KLEV), &
        & PPRES_AD = YD_MWAVE_PHYS_AD(I) % P,   PTEMP_AD = YD_MWAVE_PHYS_AD(I) % T     )

      CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN = .TRUE., &
        & PFLUX_FW = YD_MWAVE_PHYS_FW(I) % CRFL, PCONT_FW = ZPHYS_CRAIN_FW (IRT,1:KLEV), &
        & PPRES_FW = YD_MWAVE_PHYS_FW(I) % P,    PTEMP_FW = YD_MWAVE_PHYS_FW(I) % T,     &
        & PFLUX_AD = YD_MWAVE_PHYS_AD(I) % CRFL, PCONT_AD = ZPHYS_CRAIN_AD (IRT,1:KLEV), &
        & PPRES_AD = YD_MWAVE_PHYS_AD(I) % P,    PTEMP_AD = YD_MWAVE_PHYS_AD(I) % T      )

      CALL MWAVE_FLUX_TO_MMR(KLEV, JSAT, LDRAIN = .FALSE., &
        & PFLUX_FW = YD_MWAVE_PHYS_FW(I) % CSFL, PCONT_FW = ZPHYS_CSNOW_FW (IRT,1:KLEV), &
        & PPRES_FW = YD_MWAVE_PHYS_FW(I) % P,    PTEMP_FW = YD_MWAVE_PHYS_FW(I) % T,     &
        & PFLUX_AD = YD_MWAVE_PHYS_AD(I) % CSFL, PCONT_AD = ZPHYS_CSNOW_AD (IRT,1:KLEV), &
        & PPRES_AD = YD_MWAVE_PHYS_AD(I) % P,    PTEMP_AD = YD_MWAVE_PHYS_AD(I) % T      )

      YD_MWAVE_PHYS_AD (I) % CWC (1:KLEV) = YD_MWAVE_PHYS_AD (I) % CWC (1:KLEV) + ZPHYS_CWC_AD (IRT,1:KLEV)
      YD_MWAVE_PHYS_AD (I) % CIC (1:KLEV) = YD_MWAVE_PHYS_AD (I) % CIC (1:KLEV) + ZPHYS_CIC_AD (IRT,1:KLEV)
      YD_MWAVE_PHYS_AD (I) % CC  (1:KLEV) = YD_MWAVE_PHYS_AD (I) % CC  (1:KLEV) + ZPHYS_CC_AD  (IRT,1:KLEV)

      ZPHYS_RAIN_AD  (IRT,1:KLEV) = 0.0_JPRB
      ZPHYS_SNOW_AD  (IRT,1:KLEV) = 0.0_JPRB
      ZPHYS_CRAIN_AD (IRT,1:KLEV) = 0.0_JPRB
      ZPHYS_CSNOW_AD (IRT,1:KLEV) = 0.0_JPRB
      ZPHYS_CWC_AD (IRT,1:KLEV) = 0.0_JPRB
      ZPHYS_CIC_AD (IRT,1:KLEV) = 0.0_JPRB
      ZPHYS_CC_AD  (IRT,1:KLEV) = 0.0_JPRB

    ENDIF
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK ('MWAVE_OBSOP_AD',1,ZHOOK_HANDLE) 

END SUBROUTINE MWAVE_OBSOP_AD
