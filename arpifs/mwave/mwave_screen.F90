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
!     28-Jul-2015    Alan Geer  Pre-OOPS cleaning: VarBC refactoring

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE VARBC_CLASS, ONLY : CLASS_VARBC

!* IFS
USE YOMMWAVE, ONLY: MWAVE_ID, RLIMIT_LAT, MWAVE_PHYS_TYPE, MWAVE_RAD_TYPE, &
 & MWAVE_MISSING, &
 & MWAVE_OBS_TB,  MWAVE_NEGATIVE_Q, MWAVE_TSFC, MWAVE_LAND, MWAVE_OCEAN, MWAVE_COAST,         &
 & MWAVE_IFS_SEA_ICE, MWAVE_OBS_SEA_ICE, MWAVE_LATITUDE, MWAVE_ACTIVE, MWAVE_OROG, MWAVE_TAU, &
 & MWAVE_OK, MWAVE_SEA_ICE_ASSIM, MWAVE_SNOW_ASSIM, &
 & MWAVE_MISSING_TB, LDMWAVE_LAND, &
 & MWAVE_CHAN_IMAGER, MWAVE_CHAN_TROP, LUSE_TAU_SCREENING, &
 & CPROX_TYPE_P37, CPROX_TYPE_SI   
USE PARMWAVE, ONLY: RMWAVE_NO_EMIS, RMOSTLY_LAND
USE RTTOV_CONST,  ONLY: INST_ID_AMSUA, INST_ID_MWHS2
USE YOMANCS,  ONLY: RMDI, RADIANS, RDEGREES
USE YOMCST,   ONLY: RG
USE GOM_PLUS, ONLY: TYPE_GOM_PLUS
USE ODB_INTERFACE, ONLY: AVIEW

IMPLICIT NONE

!* Common variables
TYPE(AVIEW), INTENT(INOUT)                :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER (KIND=JPIM), INTENT (IN)       :: KOBS, KLEV, KMAXCHANNELS

TYPE (MWAVE_PHYS_TYPE), INTENT (INOUT) :: YD_MWAVE_PHYS (KOBS)
TYPE (MWAVE_RAD_TYPE) , INTENT (INOUT) :: YD_MWAVE_RAD  (:)
TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP5    
TYPE(CLASS_VARBC), INTENT(IN) :: YDVARBC

!* Local variables

! AMSU-A surface emissivity parameters
REAL(KIND=JPRB) :: ZFREQ(4), ZE_RET(4), Z_TB_ERR(4)
REAL(KIND=JPRB) :: ZLPW, Z_ICE, Z_OROG
INTEGER (KIND=JPIM)  :: ID_SFC

INTEGER (KIND=JPIM) :: I, ICHAN, JSAT, INCHAN, ICHAN_GRODY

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
  IF ( MWAVE_ID(JSAT) % SENSID == INST_ID_AMSUA ) THEN 

    ! AMSU-A: for observation error (1-2), sea-ice detection (1,2,3,15), snow scattering (5) 
    IF (     (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (1 ))) &
      & .OR. (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (2 ))) &
      & .OR. (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (3 ))) &
      & .OR. (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (5 ))) &
      & .OR. (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (15))) ) THEN
      YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_MISSING)
    ENDIF

  ENDIF

  IF (  MWAVE_ID(JSAT) % CPROX_TYPE_OCEAN == CPROX_TYPE_SI .OR. &
     & (MWAVE_ID(JSAT) % CPROX_TYPE_LAND  == CPROX_TYPE_SI .AND. MWAVE_ID(JSAT) % OBS_OVER_LAND) ) THEN 
   
    ! Scattering index to drive obs error needs these channels
    IF ( MWAVE_ID(JSAT) % I91H /= -1 .AND. MWAVE_ID(JSAT) % I150H /= -1) THEN
      IF (     (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (MWAVE_ID(JSAT) % I91H))) &
        & .OR. (.NOT. MWAVE_OK( YD_MWAVE_RAD (I) % SCREEN (MWAVE_ID(JSAT) % I150H)))) THEN 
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

  ! Classify surface type: land-ocean
  IF ( (LDMWAVE_LAND) .AND. (MWAVE_ID(JSAT) % OBS_OVER_LAND) ) THEN

    ! Obs is considered over land if lsm > rmostly_land
    IF ( (YD_MWAVE_PHYS (I) % LSM /= 0.0_JPRB) .AND. (YD_MWAVE_PHYS (I) % LSM <= RMOSTLY_LAND) ) THEN
      YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_COAST)
    ELSEIF (YD_MWAVE_PHYS (I) % LSM > RMOSTLY_LAND) THEN
      YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_LAND)   
    ELSE 
      YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_OCEAN)
    ENDIF

  ELSE

    ! mwave_coast here signifies coast OR land; both are unwanted
    IF (YD_MWAVE_PHYS (I) % LSM /=  0.0_JPRB) &
      &  YD_MWAVE_RAD (I) % SCREEN(:) = IBSET (YD_MWAVE_RAD (I) % SCREEN(:), MWAVE_COAST)

  ENDIF

  DO ICHAN = 1, MWAVE_ID(JSAT) % NCHANNELS
 
    ! Latitude check (only for imager/very low peaking channels)
    IF ( MWAVE_ID(JSAT) % CHANTYPE(ICHAN) == MWAVE_CHAN_IMAGER ) THEN

      IF (ABS (YD_MWAVE_RAD (I) % LAT) > (ASIN(RLIMIT_LAT) * RDEGREES) ) &
        & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_LATITUDE)

    ENDIF
 
    IF ( .NOT. BTEST(YD_MWAVE_RAD (I) % SCREEN(1), MWAVE_LAND) ) THEN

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

          IF( ABS(YD_MWAVE_RAD (I) % LAT) <= 30.0_JPRB ) THEN

            IF ( (Z_OROG > 500.0_JPRB) .AND. (ICHAN >= 7 .AND. ICHAN <= 9) ) &
              & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

            IF ( (Z_OROG > 1500.0_JPRB) .AND. (ICHAN == 6) ) & 
            & YD_MWAVE_RAD (I) % SCREEN(ICHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICHAN), MWAVE_OROG)

          ELSE

            IF ( (Z_OROG > 1000.0_JPRB) .AND. (ICHAN >= 7 .AND. ICHAN <= 9) ) &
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
  INCHAN = MWAVE_ID(JSAT) % NCHANNELS

  IF ( MWAVE_ID(JSAT) % SENSID == INST_ID_AMSUA .AND. ABS(YD_MWAVE_RAD (I) % LAT) > 45.0_JPRB .AND. &
        & .NOT. BTEST(YD_MWAVE_RAD (I) % SCREEN(1), MWAVE_LAND) ) THEN

    ! AMSU-A - check for sea-ice in observations and compute sea ice emissivity from them (as emis_mw_n.F90)
    ! (NB latitude restriction beacuse in tropical and midlat oceans this identifies deep 
    ! convection as sea-ice, which is undesirable)
    ZFREQ(1:4) = (/ YD_MWAVE_RAD (I) % OBS(1), YD_MWAVE_RAD (I) % OBS(2), &
               &    YD_MWAVE_RAD (I) % OBS(3), YD_MWAVE_RAD (I) % OBS(15) /)

    CALL AMSU_SFC ( COS(YD_MWAVE_RAD (I) % ZENITH * RADIANS), NINT(YD_MWAVE_PHYS (I) % LSM), &
               &    YD_MWAVE_PHYS (I) % TSK, ZFREQ, ID_SFC, Z_ICE, ZLPW, ZE_RET, Z_TB_ERR)       

    IF( Z_ICE > 0.5_JPRB ) THEN 

      ! Snow over sea-ice surfaces and sea-ice border regions also included
      WHERE( MWAVE_ID(JSAT) % CHANTYPE(1:INCHAN) <= MWAVE_CHAN_TROP )
        YD_MWAVE_RAD (I) % SCREEN (1:INCHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(1:INCHAN), MWAVE_OBS_SEA_ICE)
      ENDWHERE

    ENDIF
  ENDIF

  ! Further emissivity assignments - AJGDB - tidy all the emissivity assignment
  DO ICHAN = 1, MWAVE_ID(JSAT) % NCHANNELS

    IF( BTEST(YD_MWAVE_RAD (I) % SCREEN(ICHAN),  MWAVE_OBS_SEA_ICE) ) THEN

      ! AMSU-A specific sea-ice processing
      IF (Z_ICE > 0.5_JPRB) THEN

        ! Use Grody sea-ice / snow surface emissivity estimate
        SELECT CASE (ICHAN)
          CASE (1)
            ICHAN_GRODY=1
          CASE (2)
            ICHAN_GRODY=2
          CASE (3:14)
            ICHAN_GRODY=3
          CASE (15)
            ICHAN_GRODY=4
          CASE DEFAULT
            ICHAN_GRODY=1
        END SELECT
        YD_MWAVE_RAD (I) % EMIS_RTIN (ICHAN) = ZE_RET(ICHAN_GRODY)

      ELSE

        ! "Open ocean" - force RTTOV to compute sea surface emissivity   
        ! AJGDB for consistency with clear-sky behaviour, but should actually deal with fractional ice...   
        YD_MWAVE_RAD (I) % EMIS_RTIN (ICHAN) = RMWAVE_NO_EMIS

      ENDIF

    ELSEIF( BTEST(YD_MWAVE_RAD (I) % SCREEN(ICHAN),  MWAVE_IFS_SEA_ICE) ) THEN 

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
