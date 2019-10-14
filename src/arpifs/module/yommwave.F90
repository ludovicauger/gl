!**** Emissivity assignments for MWHS2 over land and sea-ice 

!     ECMWF 2007

!     Modifications:
!     15-Dec-2014      H. Lawrence    Blend linear and quadratic error models   
!     16-Dec-2015      A. Geer        Keep track of how the cloud proxy variable is made

MODULE YOMMWAVE
      
USE PARKIND1, ONLY: JPIM, JPRB
USE PARMWAVE, ONLY: NMWAVE_DIAG, NMWAVE_P, NMWAVE_GNRM, NMAX_CHAN
USE RTTOV_CONST  , ONLY: INST_ID_AMSUA
USE YOMANCS  , ONLY: RADIANS

IMPLICIT NONE

SAVE

REAL    (KIND=JPRB) :: RLIMIT_SD   ! obs-grid search distance limit  [m]
REAL    (KIND=JPRB) :: RLIMIT_LAT  ! upper sin(latitude) limit       []

REAL    (KIND=JPRB) :: RLIMIT_OBS_ERR ! max obs. err. for which to compute gradients [K]

REAL (KIND=JPRB) :: RSPLIT_OBS_ERR ! proportion of error model allocated to obs or fg []

! There is the possibility of using the indepedent column approximation (ICA) in RTTOV-SCATT
! in the direct model, but not TL or AD. The idea is to improve the outer loop trajectory.
! nica_number should normally be set to 1, indicating no ICA and just standard cloud overlap, 
! but otherwise set this to the number of independent columns required. The recommended 
! minimum is 20, given that otherwise it would be impossible to properly represent
! the 5% precipitation fraction associated with convection.
INTEGER (KIND=JPIM) :: NICA_NUMBER 
INTEGER (KIND=JPIM) :: IDEMIS_ASSIGN  ! emissivity assign type

LOGICAL             :: LDMWAVE_TEST
LOGICAL             :: LDMWAVE_LAND
LOGICAL             :: LDMWAVE_SEAICE
REAL    (KIND=JPRB) :: RLIMIT_SI    ! SI limit screen out obs if si > rlimit_si
LOGICAL             :: LUSE_TAU_SCREENING
LOGICAL             :: LDREVISED_AZIMUTH

INTEGER (KIND=JPIM) :: N_SATSENS = 0            ! Number of satellites being processed
INTEGER (KIND=JPIM) :: ICHAN_SENS               ! Number of satellites being processed

TYPE MWAVE_PHYS_TYPE
  INTEGER (KIND=JPIM) :: NLEVELS                ! number of atmospheric levels

  REAL    (KIND=JPRB), POINTER :: P   (:)       ! full-level model pressure (hPa)
  REAL    (KIND=JPRB), POINTER :: PH  (:)       ! half-level model pressure (hPa)
  REAL    (KIND=JPRB), POINTER :: T   (:)       ! temperature (K)
  REAL    (KIND=JPRB), POINTER :: Z   (:)       ! geopotential (m2/(s2))
  REAL    (KIND=JPRB), POINTER :: Q   (:)       ! specific humidity (kg/kg)
  REAL    (KIND=JPRB), POINTER :: RFL (:)      ! stratiform rain flux (kg/(m2))
  REAL    (KIND=JPRB), POINTER :: SFL (:)      ! stratiform snow flux (kg/(m2))
  REAL    (KIND=JPRB), POINTER :: CRFL (:)      ! convective rain flux (kg/(m2))
  REAL    (KIND=JPRB), POINTER :: CSFL (:)      ! convective snow flux (kg/(m2))
  REAL    (KIND=JPRB), POINTER :: CWC (:)       ! cloud liquid water mixing ratio (kg/kg)
  REAL    (KIND=JPRB), POINTER :: CIC (:)       ! ice water mixing ratio (kg/kg)
  REAL    (KIND=JPRB), POINTER :: CC  (:)       ! cloud cover (0-1)
  REAL    (KIND=JPRB), POINTER :: PFRC (:)      ! stratiform precip fraction (0-1)

  REAL    (KIND=JPRB), POINTER :: U10           ! 10m wind speed, u (m/s)
  REAL    (KIND=JPRB), POINTER :: V10           ! 10m wind speed, v (m/s)
  REAL    (KIND=JPRB), POINTER :: T2M           ! 2m temperature (K)
  REAL    (KIND=JPRB), POINTER :: Q2M           ! 2m specific humidity (kg/kg)
  REAL    (KIND=JPRB), POINTER :: TSK           ! skin temperature (K)
  REAL    (KIND=JPRB), POINTER :: LSM           ! land-sea mask ()
  REAL    (KIND=JPRB), POINTER :: SIM           ! sea-ice mask ()
  REAL    (KIND=JPRB), POINTER :: OROG          ! surface elevation (m * gravity g)
END TYPE MWAVE_PHYS_TYPE  

TYPE MWAVE_RAD_TYPE
  INTEGER (KIND=JPIM) :: SCREEN (NMAX_CHAN)     ! screening flag
  INTEGER (KIND=JPIM) :: ISAT                   ! index into mwave_ids table of sat/sensors

  REAL    (KIND=JPRB) :: DIAG (NMWAVE_DIAG)     ! diagnostic output     
  REAL    (KIND=JPRB) :: CPROX (NMWAVE_P)       ! cloud proxy for obs error   
  REAL    (KIND=JPRB) :: LANDSI (NMWAVE_P)      ! scattering index over land

  REAL    (KIND=JPRB) :: AZIMUTH                ! satellite azimuth angle (degrees,clockwise from N)
  REAL    (KIND=JPRB) :: NVANG                  ! satellite nadir view angle (degrees)
  INTEGER (KIND=JPIM) :: SCANPOS                ! satellite scan position 
  INTEGER (KIND=JPIM) :: OBTIME                 ! observation time (HHMMSS) 
  INTEGER (KIND=JPIM) :: OBDATE                 ! observation date (YYYYMMDD) 
  REAL    (KIND=JPRB) :: LAT                    ! observation latitude (degrees)
  REAL    (KIND=JPRB) :: LON                    ! observation longitude (degrees)

  INTEGER (KIND=JPIM) :: MAPOMM                 ! mapping index to access GOM arrays
  INTEGER (KIND=JPIM) :: JROF                   ! model gridpoint index
  INTEGER (KIND=JPIM) :: PROC                   ! PE associated with that gridpoint
  INTEGER (KIND=JPIM) :: VARBC_IX (NMAX_CHAN)   ! VarBC index

  INTEGER (KIND=JPIM) :: TBCLOUD                ! Cloud / rain test bitfield

  REAL    (KIND=JPRB) :: OBS  (NMAX_CHAN)       ! observed radiances (K)
  REAL    (KIND=JPRB) :: BIAS (NMAX_CHAN)       ! VarBC-predicted bias (K)
  REAL    (KIND=JPRB) :: FW   (NMAX_CHAN)       ! modelled radiances, forward (K)
  REAL    (KIND=JPRB) :: CLR  (NMAX_CHAN)       ! modelled radiances, clear (K)
  REAL    (KIND=JPRB) :: TL   (NMAX_CHAN)       ! modelled radiances, perturbation (K/?)
  REAL    (KIND=JPRB) :: AD   (NMAX_CHAN)       ! modelled radiances, gradient (?)
  REAL    (KIND=JPRB) :: OERR (NMAX_CHAN)       ! observation error (K)
  REAL    (KIND=JPRB) :: ZENITH (NMAX_CHAN)     ! Satellite zenith angle (degress); only channel-dependent for GMI & Windsat

  REAL    (KIND=JPRB) :: JACOBIAN_PEAK (NMAX_CHAN) ! peak pressure of weighting function (Pa)
  REAL    (KIND=JPRB) :: JACOBIAN_HPEAK (NMAX_CHAN)! half-width of weighting function (Pa)

! add entrees for emissivity
  REAL    (KIND=JPRB) :: EMIS_RTIN(NMAX_CHAN)             ! emissivity rttov in
  REAL    (KIND=JPRB) :: EMIS_RTOUT(NMAX_CHAN)            ! emissivity rttov out 
  REAL    (KIND=JPRB) :: EMIS_RTRET(NMAX_CHAN)            ! emissivity retrieved over land 
  REAL    (KIND=JPRB) :: EMIS_ATLAS(NMAX_CHAN)            ! emissivity from TELSEM atlas
  REAL    (KIND=JPRB) :: TAUSFC_CLR(NMAX_CHAN)            ! trasmittance from surface clear column

END TYPE MWAVE_RAD_TYPE  

TYPE MWAVE_IDS
  INTEGER (KIND=JPIM) :: SATGRP    ! index in satgrp table
  INTEGER (KIND=JPIM) :: BUFR_ID   ! satellite buffer ID e.g., 241=F08, 249=SSMIS, etc.
  INTEGER (KIND=JPIM) :: SATSERIES ! satellite series number.  e.g., NOAA=1, DMSP=2, etc.
  INTEGER (KIND=JPIM) :: SATID     ! satellite platform ID.  e.g. NOAA-17=17, F-15=15.
  INTEGER (KIND=JPIM) :: SENSID    ! Sensor ID.  e.g., SSMI=6, TMI=9, AMSUA=3.
  INTEGER (KIND=JPIM) :: NCHANNELS ! No of channels on sensor.  E.g., SSMI=7, AMSUB=5.
  LOGICAL             :: OBS_OVER_LAND ! Trigger obs over land available for a sensor
  LOGICAL             :: OBS_OVER_SEAICE ! Trigger obs over sea-ice available for a sensor
  LOGICAL             :: LGRIDPOINT ! Trigger for grid-point or per-obs processing
  INTEGER (KIND=JPIM) :: CPROX_TYPE_LAND  ! Type of cloud-proxy (37 GHz, LWP, SI...)
  INTEGER (KIND=JPIM) :: CPROX_TYPE_OCEAN !
  INTEGER (KIND=JPIM) :: I19V, I19H, I22V, I37V, I37H, I50V, I50H, I91V, I91H, I150H, & ! channel indices 
   &                     I183PM0_2, I183PM1, I183PM1_8, I183PM3, I183PM4_5, I183PM7, I183PM11

  REAL    (KIND=JPRB) :: RTOT_ERR_CLR(NMAX_CHAN) ! Total error by channel (clear sky)  [K]
  REAL    (KIND=JPRB) :: RTOT_ERR_CLD(NMAX_CHAN) ! Total error by channel (cloud/rain) [K]
  REAL    (KIND=JPRB) :: RTOT_ERR_SI_CLR(NMAX_CHAN) ! Total error by channel (low scattering index area)  [K]
  REAL    (KIND=JPRB) :: RTOT_ERR_SI_CLD(NMAX_CHAN) ! Total error by channel (high scattering index area) [K]
  REAL    (KIND=JPRB) :: RFG_ERR_CLR (NMAX_CHAN) ! FG error estimate in 'clear'  skies [K]
  REAL    (KIND=JPRB) :: RCPROX_CLR  (NMAX_CHAN) ! Definition of `clear'  
  REAL    (KIND=JPRB) :: RCPROX_CLD  (NMAX_CHAN) ! Definition of `cloudy' 
  REAL    (KIND=JPRB) :: SI_CLR  (NMAX_CHAN)     ! Scattering index definition of `low scattering'  
  REAL    (KIND=JPRB) :: SI_CLD  (NMAX_CHAN)     ! Scattering index definition of `hig scattering'  
  REAL    (KIND=JPRB) :: RCWN        (NMAX_CHAN) ! Central wavenmuber of channel [cm-1]
  REAL    (KIND=JPRB) :: ALPHA_SEA  (NMAX_CHAN)  ! fraction of cloudy error variance going to R (as opposed to HBHt)
  REAL    (KIND=JPRB) :: ALPHA_LAND  (NMAX_CHAN) ! fraction of cloudy error variance going to R (as opposed to HBHt)
  REAL    (KIND=JPRB) :: BETA_SEA  (NMAX_CHAN)   ! linear or quadratic error model over sea (=1 quad =0 lin)
  REAL    (KIND=JPRB) :: BETA_LAND  (NMAX_CHAN)  ! linear or quadratic error model over land (=1 quad =0 lin)
  LOGICAL             :: LCLEAR     (NMAX_CHAN)  ! normally false; TRUE simulates "clear-sky" assimilation in this channel
  INTEGER (KIND=JPIM) :: CHANTYPE    (NMAX_CHAN) ! Channel classification (see below)
  REAL    (KIND=JPRB) :: GENERIC_CPROX_CLR_SEA   ! maximum cloud proxy indicating "clear" (sea)  for "clear" diags
  REAL    (KIND=JPRB) :: GENERIC_CPROX_CLR_LAND  ! maximum cloud proxy indicating "clear" (land) for "clear" diags
END TYPE MWAVE_IDS

TYPE (MWAVE_IDS), ALLOCATABLE :: MWAVE_ID (:)  ! Sensor Information Array

! Cloud proxy type - needs to be computed in different ways, depending on the instrument
INTEGER (KIND=JPIM), PARAMETER :: &
 & CPROX_TYPE_P37 = 0, &
 & CPROX_TYPE_LWP = 1, &
 & CPROX_TYPE_SI  = 2

! Emissivity over land assignment classification
INTEGER (KIND=JPIM), PARAMETER :: &
 & EMIS_FROM_RETRIEVAL = 0,           & ! from emissivity retrieved only
 & emis_from_atlas     = 1,           & ! from emissivity atlas only only
 & emis_from_retrieval_and_atlas = 2    ! from emissivity retrieved or from atlas where emis retrieved failed

! Channel classification
INTEGER (KIND=JPIM), PARAMETER :: &
 & MWAVE_CHAN_IMAGER   = 0 , & ! Has surface sensitivity
 & mwave_chan_trop     = 1 , & ! Tropospheric, without much surface sensitivity
 & mwave_chan_lostrat  = 2 , & ! Lower stratospheric (perhaps cloud influence in tropics)
 & mwave_chan_midatmos = 3     ! Pure middle atmospheric channels (no cloud influence)

! Status code bitfield.  
INTEGER (KIND=JPIM), PARAMETER :: &
 & MWAVE_ACTIVE        = 0 , & ! Observation active if only this bit set
 & MWAVE_OBS_TB        = 1 , & ! Observed TB out of bounds
 & MWAVE_NEGATIVE_Q    = 2 , & ! Negative Q in model profile
 & MWAVE_TSFC          = 3 , & ! Surface T < 274K in model
 & MWAVE_LAND          = 4 , & ! Land in model
 & MWAVE_IFS_SEA_ICE   = 5 , & ! Sea ice in model (as a failure condition)
 & MWAVE_LATITUDE      = 6 , & ! Latitude outside bounds
 & MWAVE_NO_OBS        = 7 , & ! No obs for this grid point (grid point space only)
 & MWAVE_OROG          = 8 , & ! Orography over land
 & MWAVE_OBS_SEA_ICE   = 9 , & ! Sea ice in observations (AMSU-A only; this is a failure)
 & MWAVE_PASSIVE       = 10, & ! Passive monitoring (== fail(EXPERIMENTAL))
 & MWAVE_MISSING       = 11, & ! Whole obs rejected if any 'important' channels are bad
 & MWAVE_NO_GRID       = 12, & ! No grid point for this obs
 & MWAVE_COLD_SECTOR   = 13, & ! Winter cold sectors: model has too little water cloud
 & MWAVE_EXCESS_SNOW   = 14, & ! RTTOV-SCATT is way too responsive to snow at higher freq.
 & MWAVE_MISSING_TB    = 15, & ! Observation value is missing (=RMDI)
 & MWAVE_CONTAMINATED  = 16, & ! When the once-per-gridpoint R/T paradigm fails
 & MWAVE_NEW_COLD_SECTOR = 17,&! Winter cold sectors: model has too much water cloud
 & MWAVE_LAST_TIMESTEP   = 18, & ! Last timestep, when the TL/AD gp model doesn't run
 & MWAVE_OCEAN           = 20, & ! Ocean in model
 & MWAVE_COAST           = 21, & ! lsm in model not in agreement with land/ocean assimilation
 & MWAVE_EM_RET_FAILURE  = 22, & ! land emissivity retrieval failure
 & MWAVE_EXCESS_SI       = 23, & ! SI over land too big
 & MWAVE_TAU             = 24, & ! Transmittance screening over land
 & MWAVE_SEA_ICE_ASSIM   = 25, & ! Sea-ice surface type being assimilated
 & MWAVE_SNOW_ASSIM      = 26, & ! Possible-snow surface type being assimilated
 & MWAVE_CLOUD_SCREENING = 27    ! Used in the rare case of a "clear-sky" assimilation strategy

! Signalling flags don't indicate a failure
INTEGER (KIND=JPIM), PARAMETER :: SIGNALLING = &
 &   IBSET(0,MWAVE_ACTIVE) + IBSET(0,MWAVE_PASSIVE)  &
 & + IBSET(0,MWAVE_OCEAN)  + IBSET(0,MWAVE_LAND)     &
 & + IBSET(0,MWAVE_SEA_ICE_ASSIM) + IBSET(0,MWAVE_SNOW_ASSIM)

! The following list of "non-serious errors" are ones for which we would
! still like to calculate FG and analysis departures, for monitoring purposes.
INTEGER (KIND=JPIM), PARAMETER :: NOTSERIOUS = SIGNALLING &
 & + IBSET(0,MWAVE_COLD_SECTOR) + IBSET(0,MWAVE_EXCESS_SNOW) &
 & + IBSET(0,MWAVE_LATITUDE)    + IBSET(0,MWAVE_CONTAMINATED) &
 & + IBSET(0,MWAVE_IFS_SEA_ICE) + IBSET(0,MWAVE_OBS_SEA_ICE) &
 & + IBSET(0,MWAVE_TSFC)        + IBSET(0,MWAVE_NEW_COLD_SECTOR) &
 & + IBSET(0,MWAVE_OROG)        + IBSET(0,MWAVE_EXCESS_SI)       &
 & + IBSET(0,MWAVE_TAU)         + IBSET(0,MWAVE_CLOUD_SCREENING) &
 & + IBSET(0,MWAVE_COAST)

! The following list contains statuses for which no departures should be
! calculated, but which should not cause rejection of the whole
! observation
INTEGER (KIND=JPIM), PARAMETER :: NOREJECTOBS = &
 &   IBSET(0,MWAVE_MISSING_TB ) + IBSET(0,MWAVE_EM_RET_FAILURE ) &
 & + IBSET(0,MWAVE_NO_OBS     ) + IBSET(0,MWAVE_OBS_TB     ) 

! Cloud and rain tests bitfield. The record is partitioned as follows:

! Bits | 32  ...         16 | 15  ...          0 |
!      |     analysis       |     first guess    |

! Each individual record (analysis or first guess) looks like this:

! Bits | >5    | 5 to 4                   | 3 to 2          | 1 to 0             |
!      | spare | generic hydrometeor test | rain test       | cloud test         |
!      |       | based on cloud proxy     | (37v-37h < 40K) | (LWP > 0.01 kgm-2) |

! And each two-bit test field looks like this:

!  Model    Observation   Binary    Decimal    Meaning in contingency table

!  True       True          11         3       Hit
!  True       False         10         2       False alarm
!  False      True          01         1       Miss
!  False      False         00         0       Correct negative

! Note that the observational information is the same for both analysis and FG.

INTEGER (KIND=JPIM), PARAMETER :: CLDBIT_SHIFT = 16 
INTEGER (KIND=JPIM), PARAMETER :: CLDBIT_CLOUD = 0 
INTEGER (KIND=JPIM), PARAMETER :: CLDBIT_RAIN  = 2
INTEGER (KIND=JPIM), PARAMETER :: CLDBIT_HYDRO = 4
 
! ---------------------------------------------------------------------

CONTAINS
 
! ---------------------------------------------------------------------

FUNCTION MWAVE_OK (KSTATUS) 

! Test status flag to see if observation is OK to process.
! Function works for scalar
     
INTEGER (KIND=JPIM), INTENT (IN) :: KSTATUS

INTEGER (KIND=JPIM) :: INOT_SIGNALLING
LOGICAL             :: MWAVE_OK

INOT_SIGNALLING = NOT( SIGNALLING )
MWAVE_OK = IAND( KSTATUS, INOT_SIGNALLING) == 0 

END FUNCTION MWAVE_OK 

! ---------------------------------------------------------------------

FUNCTION MWAVE_OK_A1 (KSTATUS) 

! Test status flag to see if any observation in a 1D array
! is OK to process.
       
INTEGER (KIND=JPIM), DIMENSION(:), INTENT (IN) :: KSTATUS

INTEGER (KIND=JPIM) :: INOT_SIGNALLING
LOGICAL             :: MWAVE_OK_A1

INOT_SIGNALLING = NOT( SIGNALLING )
MWAVE_OK_A1 = ANY( IAND( KSTATUS, INOT_SIGNALLING) == 0 )

END FUNCTION MWAVE_OK_A1 

! ---------------------------------------------------------------------

! NB - F95 allows an "elemental" function which would replace
! the pairs above with a single one able to handle scalars and
! all array shapes/sizes

! ---------------------------------------------------------------------

FUNCTION MWAVE_SERIOUS (KSTATUS) 

! Test status flag to see if observation has "serious" errors. 
! No FG departure should be computed in these cases.
     
INTEGER (KIND=JPIM), INTENT (IN) :: KSTATUS
LOGICAL                          :: MWAVE_SERIOUS

INTEGER (KIND=JPIM) :: ISERIOUS_MASK

ISERIOUS_MASK  = NOT( NOTSERIOUS )
MWAVE_SERIOUS = IAND(KSTATUS, ISERIOUS_MASK) /= 0 
 
END FUNCTION MWAVE_SERIOUS 

! ---------------------------------------------------------------------

FUNCTION MWAVE_REJECTOBS (KSTATUS) 

! Test status flag to see if observation has errors in one channel
! that should cause rejection of the whole observation.
     
INTEGER (KIND=JPIM), INTENT (IN) :: KSTATUS
LOGICAL                          :: MWAVE_REJECTOBS

INTEGER (KIND=JPIM) :: IREJECTOBS_MASK

IREJECTOBS_MASK  = NOT(IOR(NOTSERIOUS,NOREJECTOBS)) 
MWAVE_REJECTOBS = IAND(KSTATUS, IREJECTOBS_MASK) /= 0 
 
END FUNCTION MWAVE_REJECTOBS 

! ---------------------------------------------------------------------

FUNCTION MWAVE_OK_A3 (KLEN, KOBS, YD_MWAVE_RAD) 

! Test status flag to see if any observation is OK to process.
! Function works for 3 dimensional "array" created by checking
! the screening flag for the used part of yd_mwave_rad structure

INTEGER (KIND=JPIM)   , INTENT (IN) :: KLEN, KOBS
TYPE (MWAVE_RAD_TYPE) , INTENT (IN) :: YD_MWAVE_RAD(KLEN)       
LOGICAL              :: MWAVE_OK_A3

INTEGER (KIND=JPIM) :: I

MWAVE_OK_A3 = .FALSE.

DO I = 1, KOBS
  MWAVE_OK_A3 = MWAVE_OK_A3 .OR. MWAVE_OK_A1( &
    & YD_MWAVE_RAD(I) % SCREEN(1:MWAVE_ID(YD_MWAVE_RAD(I) % ISAT) % NCHANNELS))
ENDDO

END FUNCTION MWAVE_OK_A3

! ---------------------------------------------------------------------

FUNCTION MWAVE_ERROR_MODEL (PCPROX, KSAT, KCH, PZENITH, LDOBS, LDLAND) 

! This function returns an estimate of the background or observation error, 
! in observation space.
!
! Our starting point is what we can estimate easily: the total error, i.e
! (obs - FG) error. To describe how this varies with changing cloud and
! rain amounts, we parametrise this as a function of 37GHz polarisation
! difference (an average of FG and obs, to prevent sampling bias). 
! The clear sky error is our baseline, and we arbritrarily assign (usually) 
! 1K of this to the background and the rest to the observations. On top of 
! this, the cloudy error is allocated proportionally either to obs or 
! background.

REAL(KIND=JPRB),    INTENT(IN) :: PCPROX ! Mean cloud/clr proxy
INTEGER(KIND=JPIM), INTENT(IN) :: KSAT  ! Satellite number in mwave_id table
INTEGER(KIND=JPIM), INTENT(IN) :: KCH   ! Channel
REAL(KIND=JPRB),    INTENT(IN) :: PZENITH ! Zenith angle (used for AMSU-A only)
LOGICAL,            INTENT(IN) :: LDOBS  ! .true. = return obs error ; .false. = fg error
LOGICAL, OPTIONAL,  INTENT(IN) :: LDLAND  ! .true. = if obs are over land
REAL(KIND=JPRB)                :: MWAVE_ERROR_MODEL ! Error [K]

REAL(KIND=JPRB) :: ZCLR_TOT, ZCLD_TOT, ZCLR_CPROX, ZCLD_CPROX, ZBETA
REAL(KIND=JPRB) :: ZALPHA
REAL(KIND=JPRB) :: ZREMAINS, ZTOT_ERR, ZERR_LIN, ZERR_QUAD
REAL(KIND=JPRB) :: ZCLR_OBS, ZCLR_FG,  ZCLD_OBS, ZCLD_FG
REAL(KIND=JPRB) :: ZSCALE, ZCPROX_SQ
REAL(KIND=JPRB) :: ZEPS
LOGICAL         :: LLOBSOVERLAND


ZEPS = 1E-6_JPRB

LLOBSOVERLAND = .FALSE.
IF (PRESENT(LDLAND)) THEN
   LLOBSOVERLAND = LDLAND
ENDIF

! OVER OCEAN: Total error, as a function of P37 or LWP, based on our model.
! OVER LAND:  Total error, as a function of SCATTERING INDEX
! For mhs or mwhs2 as a quadratic function of "Ocean SI"

IF (LLOBSOVERLAND) THEN 
  ZCLR_TOT   = MWAVE_ID (KSAT) % RTOT_ERR_SI_CLR(KCH)
  ZCLD_TOT   = MWAVE_ID (KSAT) % RTOT_ERR_SI_CLD(KCH) 
  ZCLR_CPROX = MWAVE_ID (KSAT) % SI_CLR(KCH)
  ZCLD_CPROX = MWAVE_ID (KSAT) % SI_CLD(KCH)
  ZALPHA     = MWAVE_ID (KSAT) % ALPHA_LAND(KCH)
  ZBETA      = MWAVE_ID (KSAT) % BETA_LAND(KCH)
ELSE  
  ZCLR_TOT = MWAVE_ID (KSAT) % RTOT_ERR_CLR(KCH)
  ZCLD_TOT = MWAVE_ID (KSAT) % RTOT_ERR_CLD(KCH) 
  ZCLR_CPROX = MWAVE_ID (KSAT) % RCPROX_CLR(KCH)
  ZCLD_CPROX = MWAVE_ID (KSAT) % RCPROX_CLD(KCH)
  ZALPHA     = MWAVE_ID (KSAT) % ALPHA_SEA(KCH)
  ZBETA      = MWAVE_ID (KSAT) % BETA_SEA(KCH)
ENDIF

IF( ZCLD_CPROX /= ZCLR_CPROX ) THEN 


  ZCPROX_SQ = MAX(PCPROX - ZCLR_CPROX,0.0_JPRB)**2
  ZERR_QUAD = ZCLR_TOT + ZCPROX_SQ*(ZCLD_TOT - ZCLR_TOT)/(ZCLD_CPROX-ZCLR_CPROX)**2
  ZERR_LIN = ( (ZCLR_CPROX - PCPROX) * ZCLD_TOT + (PCPROX - ZCLD_CPROX) * ZCLR_TOT ) &
         & / (ZCLR_CPROX - ZCLD_CPROX)

  IF(ZBETA > (1_JPRB - ZEPS)) THEN
    
    ! quadratic error model
    ZTOT_ERR = ZERR_QUAD


  ELSEIF(ZBETA < ZEPS) THEN

  ! Usual picewise linear model for error 
    ZTOT_ERR = ZERR_LIN

  ELSE

    ! mixture of linear and quadratic error model
    ZTOT_ERR = ZBETA*ZERR_QUAD + (1_JPRB - ZBETA)*ZERR_LIN

  ENDIF

  ELSE
    ! Protection against divide by zero
    IF (PCPROX > ZCLR_CPROX) THEN
      ZTOT_ERR = ZCLD_TOT
    ELSE
      ZTOT_ERR = ZCLR_TOT
    ENDIF
  ENDIF



ZTOT_ERR = MIN(ZTOT_ERR, ZCLD_TOT)
ZTOT_ERR = MAX(ZTOT_ERR, ZCLR_TOT)

! Clear sky FG & obs errors (not rescaled in AMSU-A case)
ZCLR_FG  = MWAVE_ID (KSAT) % RFG_ERR_CLR(KCH)
ZCLR_OBS = SQRT( MAX(ZCLR_TOT**2 - ZCLR_FG**2, 0.0_JPRB))

! Additional contribution from cloudy sky FG & obs errors is split
! between FG and obs 
ZREMAINS = MAX( ZTOT_ERR**2 - ZCLR_FG**2 - ZCLR_OBS**2, 0.0_JPRB )
ZCLD_FG  = SQRT( (1.0_JPRB - ZALPHA) * ZREMAINS )
ZCLD_OBS = SQRT(             ZALPHA  * ZREMAINS )

! Current FG & obs errors
ZCLD_FG  = SQRT(  ZCLR_FG**2 +  ZCLD_FG**2 )
ZCLD_OBS = SQRT( ZCLR_OBS**2 + ZCLD_OBS**2 )

! AMSU-A - certain channels have strong cross-scan variation of
! FG departures. Rescale if necessary.
IF (MWAVE_ID (KSAT) % SENSID == INST_ID_AMSUA) THEN
  ZSCALE = MWAVE_AMSUA_SCALE(KCH,PZENITH)
  ZCLD_FG  = ZCLD_FG  * ZSCALE 
  ZCLD_OBS = ZCLD_OBS * ZSCALE     
ENDIF

! Return calculated error to the user
IF (LDOBS) THEN
  MWAVE_ERROR_MODEL = ZCLD_OBS
ELSE
  MWAVE_ERROR_MODEL = ZCLD_FG
ENDIF

END FUNCTION MWAVE_ERROR_MODEL 

! ---------------------------------------------------------------------

FUNCTION MWAVE_GETSAT (KBUFR_ID, KSENSOR_ID) 

! This function returns the index of a satellite/sensor combination
! inside our own private table (mwave_id)

INTEGER (KIND=JPIM), INTENT(IN) :: KBUFR_ID, KSENSOR_ID
INTEGER (KIND=JPIM) :: MWAVE_GETSAT, I

MWAVE_GETSAT = -1
DO I=1, N_SATSENS 
  IF( KBUFR_ID   == MWAVE_ID(I) % BUFR_ID .AND. &
   &  KSENSOR_ID == MWAVE_ID(I) % SENSID) THEN
    MWAVE_GETSAT = I
    EXIT
  ENDIF
ENDDO

END FUNCTION MWAVE_GETSAT

! ---------------------------------------------------------------------

FUNCTION MWAVE_AMSUA_SCALE (KCH, PZENITH) 

! This function returns a scaling factor for AMSU-A observation
! error appropriate to a particular zenith angle (applicable to
! channels 3 and 4 only)

INTEGER (KIND=JPIM), INTENT(IN) :: KCH
REAL    (KIND=JPRB), INTENT(IN) :: PZENITH
REAL    (KIND=JPRB) :: MWAVE_AMSUA_SCALE

REAL    (KIND=JPRB) :: ZBETA

IF (KCH == 3) THEN 
  ZBETA = 1.25_JPRB
ELSEIF (KCH == 4) THEN 
  ZBETA = 2.00_JPRB
ELSE
  ZBETA = 0.00_JPRB
ENDIF  

MWAVE_AMSUA_SCALE = 0.3_JPRB &
                & + 0.7_JPRB * EXP( -0.5_JPRB * (ZBETA * RADIANS * PZENITH) ** 2 )

END FUNCTION MWAVE_AMSUA_SCALE

! ---------------------------------------------------------------------

END MODULE YOMMWAVE
