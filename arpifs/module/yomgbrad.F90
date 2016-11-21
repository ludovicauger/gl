MODULE YOMGBRAD
      
USE PARKIND1, ONLY: JPIM, JPRB

IMPLICIT NONE

SAVE

REAL (KIND=JPRB) :: RLIMIT_SD  ! obs-grid search distance limit  [m]
REAL (KIND=JPRB) :: REPSLOG    ! offset in rain rate log transform
REAL (KIND=JPRB) :: RR_MIN     ! threshold minimum RR [mm/h]

LOGICAL :: LEGBRAD_ACTIVE

INTEGER (KIND=JPIM), ALLOCATABLE :: OB_FROM    (:,:)
INTEGER (KIND=JPIM), ALLOCATABLE :: OB_JOBS    (:,:)
INTEGER (KIND=JPIM), ALLOCATABLE :: OB_JROF_GP (:,:)
INTEGER (KIND=JPIM), ALLOCATABLE :: OB_INDEX   (:)
INTEGER (KIND=JPIM), ALLOCATABLE :: GP_COUNT   (:)
INTEGER (KIND=JPIM), ALLOCATABLE :: OB_COUNT   (:)

TYPE GBRAD_PHYS_TYPE
  INTEGER (KIND=JPIM) :: NLEVELS             ! number of atmospheric levels
  INTEGER (KIND=JPIM) :: NPROFILES           ! number of profiles
  REAL    (KIND=JPRB), POINTER :: P   (:)    ! full-level model pressure (hPa)
  REAL    (KIND=JPRB), POINTER :: PH  (:)    ! half-level model pressure (hPa)
  REAL    (KIND=JPRB), POINTER :: T   (:)    ! temperature (K)
  REAL    (KIND=JPRB), POINTER :: Q   (:)    ! specific humidity (kg/kg)
  REAL    (KIND=JPRB) :: PRECS               ! accumulated surface precipitation (mm/s)
  REAL    (KIND=JPRB) :: T2M                 ! 2m temperature (K)
  REAL    (KIND=JPRB) :: LSM                 ! land-sea mask ()
  REAL    (KIND=JPRB) :: SDO                 ! orography standard deviation (m)
  REAL    (KIND=JPRB) :: SLAT                ! sin (latitude) ()
  REAL    (KIND=JPRB) :: SLON                ! sin (longitude) ()
  REAL    (KIND=JPRB) :: CLON                ! cos (longitude) ()
END TYPE GBRAD_PHYS_TYPE  

TYPE GBRAD_RR_TYPE
  INTEGER (KIND=JPIM) :: SCREEN  ! screening flag
  REAL    (KIND=JPRB) :: OBS     ! observed precipitation [log(mm/h +repslog)]
  REAL    (KIND=JPRB) :: FW      ! modelled precipitation [log(mm/h +repslog)], forward
  REAL    (KIND=JPRB) :: TL      ! modelled precipitation [log(mm/h +repslog)], perturbation 
  REAL    (KIND=JPRB) :: AD      ! modelled precipitation [log(mm/h +repslog)], gradient
  REAL    (KIND=JPRB) :: OERR    ! observation error [log(mm/h +repslog)]
  REAL    (KIND=JPRB) :: BIAS    ! observation bias  [log(mm/h +repslog)]
END TYPE GBRAD_RR_TYPE  

! Status code bitfield.  
INTEGER (KIND=JPIM), PARAMETER :: &
 & GBRAD_ACTIVE        = 0 , & ! Observation active if no other bits set
 & gbrad_obs_rr        = 1 , & ! Observed TB out of bounds
 & gbrad_anaprop       = 2 , & ! Anomalous propagation in model
 & gbrad_sea           = 3 , & ! Sea or lake point in model
 & gbrad_snow          = 4 , & ! Surface snowfall probable according to model 2m temp.
 & gbrad_no_obs        = 5 , & ! No obs for this grid point (grid point space only)
 & gbrad_fg_depar      = 6 , & ! FG depar outside limit
 & gbrad_contaminated  = 7 , & ! Obs rejected because neighbour on low-res grid rejected
 & gbrad_rr_low        = 8 , & ! FG or OBS rain rate below rr_min
 & gbrad_passive       = 9     ! Passive observation

CONTAINS
 
! ---------------------------------------------------------------------

FUNCTION GBRAD_OK (KSTATUS) 

! Test status flag to see if observation is OK to process.
! Function works for scalar
     
INTEGER (KIND=JPIM), INTENT (IN) :: KSTATUS
LOGICAL                          :: GBRAD_OK

GBRAD_OK = KSTATUS == IBSET(0,GBRAD_ACTIVE)  &
   &  .OR. KSTATUS == IBSET(IBSET(0,GBRAD_ACTIVE),GBRAD_SNOW)  &
   &  .OR. KSTATUS == IBSET(IBSET(0,GBRAD_ACTIVE),GBRAD_PASSIVE)  &
   &  .OR. KSTATUS == IBSET(IBSET(IBSET(0,GBRAD_ACTIVE),GBRAD_PASSIVE),GBRAD_SNOW) 

END FUNCTION GBRAD_OK 

! ---------------------------------------------------------------------

END MODULE YOMGBRAD
