module yomgbrad
      
use parkind1, only: jpim, jprb

implicit none

save

real (kind=jprb) :: rlimit_sd  ! obs-grid search distance limit  [m]
real (kind=jprb) :: repslog    ! offset in rain rate log transform
real (kind=jprb) :: rr_min     ! threshold minimum RR [mm/h]

logical :: legbrad_active

integer (kind=jpim), allocatable :: ob_from    (:,:)
integer (kind=jpim), allocatable :: ob_jobs    (:,:)
integer (kind=jpim), allocatable :: ob_jrof_gp (:,:)
integer (kind=jpim), allocatable :: ob_index   (:)
integer (kind=jpim), allocatable :: gp_count   (:)
integer (kind=jpim), allocatable :: ob_count   (:)

type gbrad_phys_type
  integer (kind=jpim) :: nlevels             ! number of atmospheric levels
  integer (kind=jpim) :: nprofiles           ! number of profiles
  real    (kind=jprb), pointer :: p   (:)    ! full-level model pressure (hPa)
  real    (kind=jprb), pointer :: ph  (:)    ! half-level model pressure (hPa)
  real    (kind=jprb), pointer :: t   (:)    ! temperature (K)
  real    (kind=jprb), pointer :: q   (:)    ! specific humidity (kg/kg)
  real    (kind=jprb) :: precs               ! accumulated surface precipitation (mm/s)
  real    (kind=jprb) :: t2m                 ! 2m temperature (K)
  real    (kind=jprb) :: lsm                 ! land-sea mask ()
  real    (kind=jprb) :: sdo                 ! orography standard deviation (m)
  real    (kind=jprb) :: slat                ! sin (latitude) ()
  real    (kind=jprb) :: slon                ! sin (longitude) ()
  real    (kind=jprb) :: clon                ! cos (longitude) ()
end type gbrad_phys_type  

type gbrad_rr_type
  integer (kind=jpim) :: screen  ! screening flag
  real    (kind=jprb) :: obs     ! observed precipitation [log(mm/h +repslog)]
  real    (kind=jprb) :: fw      ! modelled precipitation [log(mm/h +repslog)], forward
  real    (kind=jprb) :: tl      ! modelled precipitation [log(mm/h +repslog)], perturbation 
  real    (kind=jprb) :: ad      ! modelled precipitation [log(mm/h +repslog)], gradient
  real    (kind=jprb) :: oerr    ! observation error [log(mm/h +repslog)]
  real    (kind=jprb) :: bias    ! observation bias  [log(mm/h +repslog)]
end type gbrad_rr_type  

! Status code bitfield.  
integer (kind=jpim), parameter :: &
 & gbrad_active        = 0 , & ! Observation active if no other bits set
 & gbrad_obs_rr        = 1 , & ! Observed TB out of bounds
 & gbrad_anaprop       = 2 , & ! Anomalous propagation in model
 & gbrad_sea           = 3 , & ! Sea or lake point in model
 & gbrad_snow          = 4 , & ! Surface snowfall probable according to model 2m temp.
 & gbrad_no_obs        = 5 , & ! No obs for this grid point (grid point space only)
 & gbrad_fg_depar      = 6 , & ! FG depar outside limit
 & gbrad_contaminated  = 7 , & ! Obs rejected because neighbour on low-res grid rejected
 & gbrad_rr_low        = 8 , & ! FG or OBS rain rate below rr_min
 & gbrad_passive       = 9     ! Passive observation

! Global array to transfer trajectory accumulated precipitation from TL to AD
real (kind=jprb), allocatable :: traj_gbrad_rr (:,:,:)

contains
 
! ---------------------------------------------------------------------

function gbrad_ok (kstatus) 

! Test status flag to see if observation is OK to process.
! Function works for scalar
     
integer (kind=jpim), intent (in) :: kstatus
logical                          :: gbrad_ok

gbrad_ok = kstatus == ibset(0,gbrad_active)  &
   &  .or. kstatus == ibset(ibset(0,gbrad_active),gbrad_passive) 

end function gbrad_ok 

! ---------------------------------------------------------------------

end module yomgbrad
