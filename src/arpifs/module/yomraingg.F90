MODULE YOMRAINGG
      
USE PARKIND1, ONLY: JPIM, JPRB

IMPLICIT NONE

SAVE

REAL (KIND=JPRB) :: RLIMIT_SD  ! obs-grid search distance limit  [m]
REAL (KIND=JPRB) :: REPSLOG    ! offset in rain rate log transform
REAL (KIND=JPRB) :: RR_MIN     ! threshold minimum RR [mm/h]

LOGICAL :: LERAINGG_ACTIVE

INTEGER (KIND=JPIM), ALLOCATABLE :: OB_FROM    (:,:)
INTEGER (KIND=JPIM), ALLOCATABLE :: OB_JOBS    (:,:)
INTEGER (KIND=JPIM), ALLOCATABLE :: OB_JROF_GP (:,:)
INTEGER (KIND=JPIM), ALLOCATABLE :: OB_INDEX   (:)
INTEGER (KIND=JPIM), ALLOCATABLE :: GP_COUNT   (:)
INTEGER (KIND=JPIM), ALLOCATABLE :: OB_COUNT   (:)

! Accumulation periods definition
INTEGER (KIND=JPIM), PARAMETER   :: NACCLX = 3, NACCTOTX = 33
INTEGER (KIND=JPIM)              :: KACCL(NACCLX), NACCP(NACCLX), KREPTYP(NACCLX)
INTEGER (KIND=JPIM)              :: NACCTOT
INTEGER (KIND=JPIM), ALLOCATABLE :: NACCST(:), NACCEND(:), KACCLT(:)

TYPE RAINGG_PHYS_TYPE
  REAL    (KIND=JPRB) :: PRECS   (NACCLX)   ! accumulated surface precipitation (mm/s)
  REAL    (KIND=JPRB) :: PRECSAD (NACCTOTX) ! accumulated surface precipitation (mm/s) (in adjoint)
  REAL    (KIND=JPRB) :: T2M                ! 2m temperature (K)
  REAL    (KIND=JPRB) :: LSM                ! land-sea mask ()
  REAL    (KIND=JPRB) :: SDO                ! orography standard deviation (m)
  REAL    (KIND=JPRB) :: SLAT               ! sin (latitude) ()
  REAL    (KIND=JPRB) :: SLON               ! sin (longitude) ()
  REAL    (KIND=JPRB) :: CLON               ! cos (longitude) ()
END TYPE RAINGG_PHYS_TYPE      

TYPE RAINGG_RR_TYPE
  INTEGER (KIND=JPIM) :: SCREEN   (NACCLX)   ! screening flag
  INTEGER (KIND=JPIM) :: SCREENAD (NACCTOTX) ! screening flag (in adjoint)
  REAL    (KIND=JPRB) :: OBS      (NACCLX)   ! observed precipitation [log(mm/h +repslog)]
  REAL    (KIND=JPRB) :: FW       (NACCLX)   ! modelled precipitation [log(mm/h +repslog)], forward
  REAL    (KIND=JPRB) :: TL       (NACCLX)   ! modelled precipitation [log(mm/h +repslog)], perturbation 
  REAL    (KIND=JPRB) :: AD       (NACCTOTX) ! modelled precipitation [log(mm/h +repslog)], gradient
  REAL    (KIND=JPRB) :: OERR     (NACCLX)   ! observation error [log(mm/h +repslog)]
  REAL    (KIND=JPRB) :: BIAS     (NACCLX)   ! observation bias  [log(mm/h +repslog)]
END TYPE RAINGG_RR_TYPE  

! Status code bitfield.  
INTEGER (KIND=JPIM), PARAMETER :: &
 & RAINGG_ACTIVE        = 0 , & ! Observation active if no other bits set
 & raingg_obs_rr        = 1 , & ! Observed rain amount out of bounds
 & raingg_oro           = 2 , & ! Rugged terrain in model
 & raingg_sea           = 3 , & ! Sea or lake point in model
 & raingg_snow          = 4 , & ! Surface snowfall probable according to model 2m temp.
 & raingg_no_obs        = 5 , & ! No obs for this grid point (grid point space only)
 & raingg_fg_depar      = 6 , & ! FG depar outside limit
 & raingg_contaminated  = 7 , & ! Obs rejected because neighbour on low-res grid rejected
 & raingg_rr_low        = 8 , & ! FG or OBS rain rate below rr_min
 & raingg_passive       = 9     ! Passive observation

! Global array for precipitation accumulations in NL 
! and associated perturbations in TL & AD.
REAL (KIND=JPRB), ALLOCATABLE :: RACCPR3 (:,:,:)

CONTAINS
 
! ---------------------------------------------------------------------

FUNCTION RAINGG_OK (KSTATUS) 

! Test status flag to see if observation is OK to process.
! Function works for scalar
     
INTEGER (KIND=JPIM), INTENT (IN) :: KSTATUS
LOGICAL                          :: RAINGG_OK

RAINGG_OK = KSTATUS == IBSET(0,RAINGG_ACTIVE)  &
   &  .OR. KSTATUS == IBSET(IBSET(0,RAINGG_ACTIVE),RAINGG_PASSIVE) 

END FUNCTION RAINGG_OK 

! ---------------------------------------------------------------------

END MODULE YOMRAINGG
