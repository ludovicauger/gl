module yomraingg
      
use parkind1, only: jpim, jprb

implicit none

save

real (kind=jprb) :: rlimit_sd  ! obs-grid search distance limit  [m]
real (kind=jprb) :: repslog    ! offset in rain rate log transform
real (kind=jprb) :: rr_min     ! threshold minimum RR [mm/h]

logical :: leraingg_active

integer (kind=jpim), allocatable :: ob_from    (:,:)
integer (kind=jpim), allocatable :: ob_jobs    (:,:)
integer (kind=jpim), allocatable :: ob_jrof_gp (:,:)
integer (kind=jpim), allocatable :: ob_index   (:)
integer (kind=jpim), allocatable :: gp_count   (:)
integer (kind=jpim), allocatable :: ob_count   (:)

! Accumulation periods definition
integer (kind=jpim), parameter   :: nacclx = 3, nacctotx = 33
integer (kind=jpim)              :: kaccl(nacclx), naccp(nacclx), kreptyp(nacclx)
integer (kind=jpim)              :: nacctot
integer (kind=jpim), allocatable :: naccst(:), naccend(:), kacclt(:)

type raingg_phys_type
  real    (kind=jprb) :: precs   (nacclx)   ! accumulated surface precipitation (mm/s)
  real    (kind=jprb) :: precsad (nacctotx) ! accumulated surface precipitation (mm/s) (in adjoint)
  real    (kind=jprb) :: t2m                ! 2m temperature (K)
  real    (kind=jprb) :: lsm                ! land-sea mask ()
  real    (kind=jprb) :: sdo                ! orography standard deviation (m)
  real    (kind=jprb) :: slat               ! sin (latitude) ()
  real    (kind=jprb) :: slon               ! sin (longitude) ()
  real    (kind=jprb) :: clon               ! cos (longitude) ()
end type raingg_phys_type      

type raingg_rr_type
  integer (kind=jpim) :: screen   (nacclx)   ! screening flag
  integer (kind=jpim) :: screenad (nacctotx) ! screening flag (in adjoint)
  real    (kind=jprb) :: obs      (nacclx)   ! observed precipitation [log(mm/h +repslog)]
  real    (kind=jprb) :: fw       (nacclx)   ! modelled precipitation [log(mm/h +repslog)], forward
  real    (kind=jprb) :: tl       (nacclx)   ! modelled precipitation [log(mm/h +repslog)], perturbation 
  real    (kind=jprb) :: ad       (nacctotx) ! modelled precipitation [log(mm/h +repslog)], gradient
  real    (kind=jprb) :: oerr     (nacclx)   ! observation error [log(mm/h +repslog)]
  real    (kind=jprb) :: bias     (nacclx)   ! observation bias  [log(mm/h +repslog)]
end type raingg_rr_type  

! Status code bitfield.  
integer (kind=jpim), parameter :: &
 & raingg_active        = 0 , & ! Observation active if no other bits set
 & raingg_obs_rr        = 1 , & ! Observed rain amount out of bounds
 & raingg_oro           = 2 , & ! Rugged terrain in model
 & raingg_sea           = 3 , & ! Sea or lake point in model
 & raingg_snow          = 4 , & ! Surface snowfall probable according to model 2m temp.
 & raingg_no_obs        = 5 , & ! No obs for this grid point (grid point space only)
 & raingg_fg_depar      = 6 , & ! FG depar outside limit
 & raingg_contaminated  = 7 , & ! Obs rejected because neighbour on low-res grid rejected
 & raingg_rr_low        = 8 , & ! FG or OBS rain rate below rr_min
 & raingg_passive       = 9     ! Passive observation

! Global array to transfer trajectory accumulated precipitation from TL to AD
real (kind=jprb), allocatable :: traj_raingg_rr (:,:,:)
! Global array to transfer trajectory accumulated precipitation from NL to TL & AD
real (kind=jprb), allocatable :: traj_raingg_rr2 (:,:,:,:)
! Global array for precipitation accumulations in NL 
! and associated perturbations in TL & AD.
real (kind=jprb), allocatable :: raccpr3 (:,:,:)

contains
 
! ---------------------------------------------------------------------

function raingg_ok (kstatus) 

! Test status flag to see if observation is OK to process.
! Function works for scalar
     
integer (kind=jpim), intent (in) :: kstatus
logical                          :: raingg_ok

raingg_ok = kstatus == ibset(0,raingg_active)  &
   &  .or. kstatus == ibset(ibset(0,raingg_active),raingg_passive) 

end function raingg_ok 

! ---------------------------------------------------------------------

end module yomraingg
