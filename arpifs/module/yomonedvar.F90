MODULE YOMONEDVAR
      
USE PARKIND1  , ONLY: JPIM, JPRB
USE PARONEDVAR, ONLY: NPRED_BIAS, NMAX_SATSENS, NMAX_CHANNELS

IMPLICIT NONE

SAVE

REAL (KIND=JPRB), ALLOCATABLE:: RCOR_T (:,:)         ! B for T
REAL (KIND=JPRB), ALLOCATABLE:: RCOR_Q (:,:)         ! B for q
          
REAL    (KIND=JPRB) :: RLIMIT_SF                     ! snow fraction limit        []
REAL    (KIND=JPRB) :: RLIMIT_AN_DEP                 ! AN-departure growth limit  []
REAL    (KIND=JPRB) :: RLIMIT_INC                    ! TCWV increment check limit []
REAL    (KIND=JPRB) :: RLIMIT_LAT_1DV                ! upper sin(latitude) limit  []
REAL    (KIND=JPRB) :: RLIMIT_SD_1DV                 ! search distance limit      [m]
REAL    (KIND=JPRB) :: RCONVERGENCE                  ! convergence target         []
REAL    (KIND=JPRB) :: REPSG_MAX                     ! convergence limit          []

! TB limit (in K) beyond which instrument errors are considered
! to indicate a non-assimilated channel. 
REAL    (KIND=JPRB) :: RLIMIT_ERR ! [K]
 
REAL    (KIND=JPRB) :: RSIG_UV10                     ! Assumed 10m wind BG err std. dev.[m/s^1]
REAL    (KIND=JPRB) :: RAN_ERR                       ! AN error fraction of BG error for TCWV
INTEGER (KIND=JPIM) :: N_SATSENS                     ! Number of sensors used in 1dvar
LOGICAL :: LERAIN_ANERR, LERAIN_LINTEST, LERAIN_ADJTEST, LERAIN_LB, LERAIN_CLEARSKY

TYPE ONEDVAR_IDS
  INTEGER (KIND=JPIM) :: BUFR_ID   ! satellite buffer ID e.g., 241=F08, 249=SSMIS, etc.
  INTEGER (KIND=JPIM) :: SATSERIES ! satellite series number.  e.g., NOAA=1, DMSP=2, etc.
  INTEGER (KIND=JPIM) :: SATID     ! satellite platform ID.  e.g. NOAA-17=17, F-15=15.
  INTEGER (KIND=JPIM) :: SENSID    ! Sensor ID.  e.g., SSMI=6, TMI=9, AMSUA=3.
  INTEGER (KIND=JPIM) :: NCHANNELS ! No of channels on sensor.  E.g., SSMI=7, AMSUB=5.
  INTEGER (KIND=JPIM) :: STREAM1D  ! Which 1DVar obs stream to use for this sensor     
  REAL    (KIND=JPRB) :: ROBS_ERR  (NMAX_CHANNELS) ! 1sigma error for each channel, O+F
  REAL    (KIND=JPRB) :: RLIMIT_DEP (NMAX_CHANNELS) ! FG departure limit
  REAL    (KIND=JPRB) :: ROBS_BIAS (NMAX_CHANNELS,0:NPRED_BIAS) ! bias correction coefficients
  REAL    (KIND=JPRB) :: ZENANGLE  ! Zenith Angle (degrees) for sensor
END TYPE ONEDVAR_IDS

TYPE (ONEDVAR_IDS) :: ONEDVAR_ID (NMAX_SATSENS)  ! Sensor Information Array

! 1DVar streams: Each stream may be separately turned active or passive
! and may use a combination of different sensors and satellites

! The number of streams
INTEGER (KIND=JPIM) :: STREAM1D_NUM

! What to do with each stream?
INTEGER (KIND=JPIM) :: STREAM1D_MODE (NMAX_SATSENS)

! Actively retrieved in 1D-Var and passed to 4D-Var as good obs:
INTEGER (KIND=JPIM), PARAMETER :: STREAM1D_ACTIVE = 1
 
! Use 1D-Var for passive monitoring only:
INTEGER (KIND=JPIM), PARAMETER :: STREAM1D_PASSIVE = 0

! 1DVAR status code bitfield. 0 (no bits set) indicates a succesful retrieval. 
! Any of the following bits set indicate failure or monitoring-only observations
INTEGER (KIND=JPIM), PARAMETER :: &
 & IFAIL_NO_GRID_PT    = 0 , & ! Observation has no matching grid point (obs space only)
 & ifail_clear         = 1 , & ! Obs neither rainy nor cloudy
 & ifail_land          = 2 , & ! Land
 & ifail_fg_t_q        = 3 , & ! FG T or q profile outside bounds
 & ifail_fg_tb_depar   = 4 , & ! FG depar > 50K
 & ifail_minim_inc     = 5 , & ! Minimisation increments too big
 & ifail_minim_t       = 6 , & ! Minimisation T profile outside bounds
 & ifail_minim_q       = 7 , & ! Minimisation Q profile outside bounds
 & ifail_minim_wind    = 8 , & ! Minimisation wind increment too big
 & ifail_no_iterations = 9 , & ! No iterations on minimisation
 & ifail_cost_function = 10, & ! Cost function increased
 & ifail_tb_increment  = 11, & ! Analysed Tbs too far from observed
 & ifail_an_tb_depar   = 12, & ! Analysis Tb departures much worse than FG
 & ifail_tcwv_increment= 13, & ! TCWV increment too big
 & ifail_frozen_precip = 14, & ! Excess frozen precip in column
 & ifail_minim_failed  = 15, & ! M1QN3 minimisation failed (failure code logged in kim_dv)
 & ifail_no_convergence= 16, & ! Cost function gradient indicates minimisation did not converge
 & ifail_sensor        = 17, & ! Not a recognised sensor
 & ifail_passive       = 18, & ! Passive monitoring only
 & ifail_latitude      = 19, & ! latitude bounds
 & ifail_tsfc_ice      = 20, & ! Tsfc < 275K or sea-ice
 & ifail_obs_tb_bounds = 21    ! Obs Tb outside bounds

END MODULE YOMONEDVAR
