SUBROUTINE MWAVE_SCREEN (ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
 & KOBS, KLEV, KMAXCHANNELS, &   ! in    : dimensions        
 & yd_mwave_phys, yd_mwave_rad, YDGP5, YDVARBC)                  ! in/out: 2d/3d fields


!**** Observation screening for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Pre-screening        

!     MWAVE_SCREEN is called from CALLPAR (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Recoded to outsource phys operators to CALLPAR
!                               Use new F90 types
!     February 2008 , P. Bauer, Added AD-based sensitivity check
!     16-Apr-2008     A. Geer   Extension to multiple sensors
!     01-Oct-2008     A. Geer   Tidied and now works properly with multiple sensors 
!     10-Jun-2009     A. Geer   Status flag is now per-channel; passive monitoring
!                               is possible; reject obs if important channels are missing.
!     16-Dec-2009     F. Karbou Surface emissivity estimation
!     21-Sep-2010     A. Geer   All-sky AMSU-A
!     01-Feb-2013     F. Baordo Passive ssmis obs over land + emissivity estimation implemented within rttov_scatt
!     04-Oct-2013     A. Geer   MHS; obs over sea-ice
!     19-Nove-2014     C. Lupu  Updates to sensors and platform lists from rttov_consts
!     02-Jun-2014     N. Bormann  ATMS all-sky
!     21-Nov-2014     H. Lawrence add MWHS-2
!     22-Oct-2014     A. Geer   Remove sensitivity test as it's never used
!     16-Dec-2014     A. Geer   More generic treatment of cloud-proxy computation
!     28-Jul-2015     Alan Geer Pre-OOPS cleaning: VarBC refactoring
!     30-Jun-2016     P. Weston Remove check on missing AMSU-A channel 5 to allow assimilation of Aqua observations
!     05-Aug-2016     P. Weston Remove deprecated AMSU-A sea ice routines
!     18-Aug-2016     P. Weston Correct MWHS2 118GHz orography screening
!     23-Aug-2016     P. Weston Add orography screening for AMSU-A
!     07-Sep-2016     P. Weston Replace AMSU-A channel check with more general checks based on cloud proxies
!     14-Oct-2016     P. Weston Relax coast screening for sounder channels

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE VARBC_CLASS, ONLY : CLASS_VARBC

!* IFS
USE YOMMWAVE, ONLY: MWAVE_ID, RLIMIT_LAT, MWAVE_PHYS_TYPE, MWAVE_RAD_TYPE, &
 & MWAVE_MISSING, &
 & MWAVE_OBS_TB,  MWAVE_NEGATIVE_Q, MWAVE_TSFC, MWAVE_LAND, MWAVE_OCEAN, MWAVE_COAST,         &
 & MWAVE_IFS_SEA_ICE, MWAVE_LATITUDE, MWAVE_ACTIVE, MWAVE_OROG, MWAVE_TAU, &
 & MWAVE_OK, MWAVE_SEA_ICE_ASSIM, MWAVE_SNOW_ASSIM, &
 & MWAVE_MISSING_TB, LDMWAVE_LAND, &
 & MWAVE_CHAN_IMAGER, MWAVE_CHAN_TROP, LUSE_TAU_SCREENING, &
 & CPROX_TYPE_P37, CPROX_TYPE_SI, CPROX_TYPE_LWP   
USE PARMWAVE, ONLY: RMWAVE_NO_EMIS, RMOSTLY_LAND
USE RTTOV_CONST,  ONLY: INST_ID_AMSUA, INST_ID_MWHS2
USE YOMANCS,  ONLY: RMDI, RADIANS, RDEGREES
USE YOMCST,   ONLY: RG
USE GOM_PLUS, ONLY: TYPE_GOM_PLUS
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

IMPLICIT NONE

!* Common variables
TYPE(IFS_DBASE_VIEW), INTENT(INOUT)           :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER (KIND=JPIM), INTENT (IN)       :: KOBS, KLEV, KMAXCHANNELS

TYPE (MWAVE_PHYS_TYPE), INTENT (INOUT) :: YD_MWAVE_PHYS (KOBS)
TYPE (MWAVE_RAD_TYPE) , INTENT (INOUT) :: YD_MWAVE_RAD  (:)
TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP5    
TYPE(CLASS_VARBC), INTENT(IN) :: YDVARBC

!* Local variables

! Orography
REAL(KIND=JPRB) :: Z_OROG

INTEGER (KIND=JPIM) :: I, ICHAN, JSAT

! Adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE

!* INTERFACES
#include "mwave_emis.intfb.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_SCREEN',0,ZHOOK_HANDLE)

! (1) Screening

!* Loop over active profiles
DO I = 1, KOBS

  JSAT = YD_MWAVE_RAD (I) % ISAT 

  !* set for active observations
  YD_MWAVE_RAD (I) % SCREEN(1:MWAVE_ID(JSAT) % NCHANNELS) = IBSET(0,MWAVE_ACTIVE) 

  !* TB limits
  DO ICHAN = 1, MWAVE_ID(JSAT) % NCHANNELS
  IF (YD_MWAVE_RAD (I) % OBS (ICHAN) == RMDI ) THEN
    YD_MWAVE_RAD (I) % SCREEN (ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN (ICHAN), MWAVE_MISSING_TB)
  ELSEIF (YD_MWAVE_RAD (I) % OBS (ICHAN) < -10.0_JPRB .OR. YD_MWAVE_RAD (I) % OBS (ICHAN) > 350.0_JPRB) THEN
    YD_MWAVE_RAD (I) % SCREEN (ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN (ICHAN), MWAVE_OBS_TB)
    ENDIF
  ENDDO

  !* Check important channels and if data is missing or bad, reject whole obs
  IF (  MWAVE_ID(JSAT) % CPROX_TYPE_OCEAN == CPROX_TYPE_LWP ) THEN

    IF (MWAVE_ID(JSAT) % I22V /= -1 .AND. MWAVE_ID(JSAT) % I37V /= -1) THEN
      IF (     (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (MWAVE_ID(JSAT) % I22V))) &
        & .OR. (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (MWAVE_ID(JSAT) % I37V)))) THEN 
        YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_MISSING)
      ENDIF
    ELSE
      YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_MISSING)
    ENDIF

  ENDIF

  IF (  MWAVE_ID(JSAT) % CPROX_TYPE_OCEAN == CPROX_TYPE_SI .OR. &
     & (MWAVE_ID(JSAT) % CPROX_TYPE_LAND  == CPROX_TYPE_SI .AND. MWAVE_ID(JSAT) % OBS_OVER_LAND) ) THEN 
   
    IF (MWAVE_ID(JSAT) % I91H /= -1 .AND. MWAVE_ID(JSAT) % I150H /= -1) THEN
      IF (     (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (MWAVE_ID(JSAT) % I91H))) &
        & .OR. (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (MWAVE_ID(JSAT) % I150H)))) THEN 
        YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_MISSING)
      ENDIF
    ELSEIF (MWAVE_ID(JSAT) % I183PM11 /= -1) THEN
      IF (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (MWAVE_ID(JSAT) % I183PM11))) THEN 
        YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_MISSING)
      ENDIF
    ELSEIF (MWAVE_ID(JSAT) % I22V /= -1 .AND. MWAVE_ID(JSAT) % I91V /= -1) THEN
      IF (     (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (MWAVE_ID(JSAT) % I22V))) &
        & .OR. (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (MWAVE_ID(JSAT) % I91V)))) THEN 
        YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_MISSING)
      ENDIF
    ELSE
      YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_MISSING)
    ENDIF

  ENDIF

  IF ( MWAVE_ID(JSAT) % CPROX_TYPE_OCEAN == CPROX_TYPE_P37 ) THEN

    ! Imagers: for observation error
    IF ( MWAVE_ID(JSAT) % I37V /= -1 .AND. MWAVE_ID(JSAT) % I37H /= -1) THEN
      IF ( .NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (MWAVE_ID(JSAT) % I37V) )) &
      & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_MISSING)
      IF ( .NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (MWAVE_ID(JSAT) % I37H) )) &
      & YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_MISSING)
    ELSE
      YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_MISSING)
    ENDIF

  ENDIF

  !* Check for negative q
  IF (ANY (YD_MWAVE_PHYS (I) % Q (1:KLEV) < 0.0_JPRB)) &
   & YD_MWAVE_RAD  (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_NEGATIVE_Q)

  DO ICHAN = 1, MWAVE_ID(JSAT) % NCHANNELS
 
    ! Classify surface type: land-ocean
    IF ( (LDMWAVE_LAND) .AND. (MWAVE_ID(JSAT) % OBS_OVER_LAND) ) THEN

      ! For sounder channels obs are considered land if lsm>0.01
      IF (MWAVE_ID(JSAT) % CHANTYPE(ICHAN) >= MWAVE_CHAN_TROP) THEN
        IF (YD_MWAVE_PHYS (I) % LSM > 0.01_JPRB) THEN
          YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_LAND)   
        ELSE 
          YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OCEAN)
        ENDIF
      ! For imager channels obs are considered over land if lsm > rmostly_land
      ELSE
        IF ( (YD_MWAVE_PHYS (I) % LSM /= 0.0_JPRB) .AND. (YD_MWAVE_PHYS (I) % LSM <= RMOSTLY_LAND) ) THEN
          YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_COAST)
        ELSEIF (YD_MWAVE_PHYS (I) % LSM > RMOSTLY_LAND) THEN
          YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_LAND)   
        ELSE 
          YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OCEAN)
        ENDIF
      ENDIF

    ELSE

    ! mwave_coast here signifies coast OR land; both are unwanted
      IF (YD_MWAVE_PHYS (I) % LSM /=  0.0_JPRB) &
        &  YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_COAST)

    ENDIF

    ! Latitude check (only for imager/very low peaking channels)
    IF ( MWAVE_ID(JSAT) % CHANTYPE(ICHAN) == MWAVE_CHAN_IMAGER ) THEN

      IF (ABS (YD_MWAVE_RAD (I) % LAT) > (ASIN(RLIMIT_LAT) * RDEGREES) ) &
        & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_LATITUDE)

    ENDIF
 
    IF ( .NOT. BTEST(YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_LAND) ) THEN

      ! Obs over ocean

      ! Sea temperature check (but not for sounding channels)
      IF ( MWAVE_ID(JSAT) % CHANTYPE(ICHAN) == MWAVE_CHAN_IMAGER ) THEN
        IF (YD_MWAVE_PHYS (I) % TSK < 274.0_JPRB) &
          & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_TSFC)
      ENDIF

      ! Sea ice: a failure condition for some channels, but OK for others
      IF (YD_MWAVE_PHYS (I) % SIM /=  0.0_JPRB) THEN

        ! Don't ever assimilate imager channels over sea-ice
        IF ( MWAVE_ID(JSAT) % CHANTYPE(ICHAN) == MWAVE_CHAN_IMAGER ) THEN
          YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_IFS_SEA_ICE)
        ENDIF

        ! Sounding channels 
        IF ( MWAVE_ID(JSAT) % CHANTYPE(ICHAN) >= MWAVE_CHAN_TROP ) THEN
          IF( MWAVE_ID(JSAT) % OBS_OVER_SEAICE ) THEN
            ! Assimilated with dynamic emissivity retrieval
            YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_SEA_ICE_ASSIM)
          ELSE
            ! Rejected
            YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_IFS_SEA_ICE)
          ENDIF
        ENDIF

      ENDIF

    ELSE

      ! * OBS OVER LAND
      IF (.NOT. LUSE_TAU_SCREENING) THEN 

        ! low surface temperature = possible snow     
        IF (YD_MWAVE_PHYS (I) % TSK < 278.0_JPRB) THEN

          ! Don't ever assimilate imager channels over possible snow
          IF ( MWAVE_ID(JSAT) % CHANTYPE(ICHAN) == MWAVE_CHAN_IMAGER ) THEN
            YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_TSFC)
          ENDIF

          ! Sounding channels 
          IF ( MWAVE_ID(JSAT) % CHANTYPE(ICHAN) >= MWAVE_CHAN_TROP ) THEN
            ! Assimilated with dynamic emissivity retrieval (some channels still blacklisted!)
            YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_SNOW_ASSIM)
          ENDIF

        ENDIF

        ! Over possible snow or sea ice reject sounding channels over coastal areas
        IF ( (YD_MWAVE_PHYS (I) % TSK < 278.0_JPRB) .OR. (YD_MWAVE_PHYS (I) % SIM /=  0.0_JPRB) ) THEN
          IF ( (YD_MWAVE_PHYS (I) % LSM /= 0.0_JPRB) .AND. (YD_MWAVE_PHYS (I) % LSM <= RMOSTLY_LAND) &
            & .AND. ( MWAVE_ID(JSAT) % CHANTYPE(ICHAN) >= MWAVE_CHAN_TROP ) ) THEN
            YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_COAST)
          ENDIF
        ENDIF

        ! OROGRAPHY
        Z_OROG = YD_MWAVE_PHYS (I) % OROG / RG  !convert to metres

        ! SCREEN OUT OROGRAPHY FOR SURFACE SENSITIVE CHANNELS
        IF (MWAVE_ID(JSAT) % CHANTYPE(ICHAN) == MWAVE_CHAN_IMAGER) THEN
        
          IF (Z_OROG > 800.0_JPRB) &
             & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

        ENDIF

        ! 183GHz channels orography screening
        IF ( (Z_OROG > 1000.0_JPRB) .AND. (ICHAN == MWAVE_ID(JSAT) % I183PM3 .OR. ICHAN == MWAVE_ID(JSAT) % I183PM4_5) ) &
            & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

        IF ( (Z_OROG > 1500.0_JPRB) .AND. (ICHAN == MWAVE_ID(JSAT) % I183PM1 .OR. ICHAN == MWAVE_ID(JSAT) % I183PM1_8) ) &
            & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

        ! 118GHz channel orography screening
        IF ( MWAVE_ID(JSAT) % SENSID == INST_ID_MWHS2 ) THEN

          IF( ABS(YD_MWAVE_RAD (I) % LAT) > 30.0_JPRB ) THEN

            IF ( (Z_OROG > 500.0_JPRB) .AND. (ICHAN >= 7 .AND. ICHAN <= 9) ) &
              & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

            IF ( (Z_OROG > 1500.0_JPRB) .AND. (ICHAN == 5 .OR. ICHAN == 6) ) & 
            & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

          ELSE

            IF ( (Z_OROG > 1000.0_JPRB) .AND. (ICHAN >= 7 .AND. ICHAN <= 9) ) &
            & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

            IF ( (Z_OROG > 2000.0_JPRB) .AND. (ICHAN == 5 .OR. ICHAN == 6) ) & 
            & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

          ENDIF
        ENDIF

        ! AMSU-A orography screening
        IF ( MWAVE_ID(JSAT) % SENSID == INST_ID_AMSUA ) THEN

          IF( ABS(YD_MWAVE_RAD (I) % LAT) > 30.0_JPRB ) THEN

            IF ( (Z_OROG > 500.0_JPRB) .AND. (ICHAN == 5) ) &
              & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

            IF ( (Z_OROG > 1500.0_JPRB) .AND. (ICHAN == 6) ) & 
            & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

          ELSE

            IF ( (Z_OROG > 1000.0_JPRB) .AND. (ICHAN == 5) ) &
            & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

            IF ( (Z_OROG > 2000.0_JPRB) .AND. (ICHAN == 6) ) & 
            & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

          ENDIF
        ENDIF

      ENDIF  
    ENDIF 

  ENDDO 

ENDDO  ! OBS

! (2) Land or sea-ice emissivity computation according to instrument type set in mwave_setup
IF ( MWAVE_ID(JSAT) % OBS_OVER_LAND .OR. MWAVE_ID(JSAT) % OBS_OVER_SEAICE ) THEN

  !* calculate the surface emissivity
  CALL MWAVE_EMIS (ROBHDR, ROBODY, SATHDR, SATBODY, ROBSU, &
                 & KOBS, KLEV, KMAXCHANNELS, YD_MWAVE_PHYS, YD_MWAVE_RAD, YDGP5, YDVARBC)

  !* tausfc_clr has been stored within emis calculations
  IF (LUSE_TAU_SCREENING) THEN 
    DO I = 1, KOBS
      IF ( BTEST(YD_MWAVE_RAD (I) % SCREEN(1), MWAVE_LAND) ) THEN
        DO ICHAN = 1, MWAVE_ID(JSAT) % NCHANNELS
             IF ( (YD_MWAVE_RAD (I) % TAUSFC_CLR(ICHAN) == RMDI) .OR. (YD_MWAVE_RAD (I) % TAUSFC_CLR(ICHAN) > 0.01_JPRB) ) &
                & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_TAU)
        ENDDO
      ENDIF
    ENDDO
  ENDIF

  DO I = 1, KOBS
    DO ICHAN = 1, MWAVE_ID(JSAT) % NCHANNELS
      IF ( BTEST(YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_SNOW_ASSIM) ) THEN

        ! Snow assimilation only operates in a narrow zone where 150 GHz is transparent enough to do a tolerable retrieval
        ! yet the channel to be assimilated is not too sensitive to the surface itself!
        ! AJGDB ideally you might consider applying this to sea-ice, which is the same, but sea-ice biases help the scores...
        IF ( (YD_MWAVE_RAD (I) % TAUSFC_CLR(ICHAN) == RMDI) .OR. (YD_MWAVE_RAD (I) % TAUSFC_CLR(ICHAN) > 0.2_JPRB) ) THEN
          YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_TAU)
        ENDIF

      ENDIF
    ENDDO
  ENDDO

ENDIF


DO I = 1, KOBS

  JSAT = YD_MWAVE_RAD (I) % ISAT

  ! Further emissivity assignments - AJGDB - tidy all the emissivity assignment
  DO ICHAN = 1, MWAVE_ID(JSAT) % NCHANNELS

    IF( BTEST(YD_MWAVE_RAD (I) % SCREEN(ICHAN),  MWAVE_IFS_SEA_ICE) ) THEN 

      IF (YD_MWAVE_PHYS (I) % SIM > 0.5_JPRB) THEN 
        ! Use a default sea ice emissivity if none has been set so far
        IF ( YD_MWAVE_RAD (I) % EMIS_RTIN (ICHAN) == RMWAVE_NO_EMIS ) THEN
          YD_MWAVE_RAD (I) % EMIS_RTIN (ICHAN)   = 0.7_JPRB
        ENDIF
      ELSE
        ! "Open ocean" - force RTTOV to compute sea surface emissivity   
        YD_MWAVE_RAD (I) % EMIS_RTIN (ICHAN) = RMWAVE_NO_EMIS
      ENDIF

    ELSEIF ( (.NOT. BTEST(YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_LAND)) .AND. &
        &    (.NOT. BTEST(YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_SEA_ICE_ASSIM)) ) THEN

      ! Open ocean - force RTTOV to compute surface emissivity      
      YD_MWAVE_RAD (I) % EMIS_RTIN (ICHAN) = RMWAVE_NO_EMIS

    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK ('MWAVE_SCREEN',1,ZHOOK_HANDLE)

END SUBROUTINE MWAVE_SCREEN
