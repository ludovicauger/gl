module yommwave
      
use parkind1, only: jpim, jprb
use parmwave, only: nmwave_diag, nmax_chan

implicit none

save

real    (kind=jprb) :: rlimit_sd   ! obs-grid search distance limit  [m]
real    (kind=jprb) :: rlimit_lat  ! upper sin(latitude) limit       []
real    (kind=jprb) :: rlimit_ts   ! lower snow water path limit     [kg/m^2]
real    (kind=jprb) :: rlimit_tp   ! lower total precip path limit   [kg/m^2]

real    (kind=jprb) :: rlimit_obs_err ! max obs. err. for which to compute gradients [K]

logical             :: lemwave_active
logical             :: ldmwave_test
logical             :: ldmwave_sens

integer (kind=jpim), allocatable :: ob_from    (:,:,:)
integer (kind=jpim), allocatable :: ob_jobs    (:,:,:)
integer (kind=jpim), allocatable :: ob_jrof_gp (:,:,:)
integer (kind=jpim), allocatable :: ob_index   (:,:)
integer (kind=jpim), allocatable :: gp_count   (:,:)
integer (kind=jpim), allocatable :: ob_count   (:)

integer (kind=jpim) :: n_satsens = 0            ! Number of satellites being processed

type mwave_phys_type
  integer (kind=jpim) :: nlevels                ! number of atmospheric levels

  real    (kind=jprb), pointer :: p   (:)       ! full-level model pressure (hPa)
  real    (kind=jprb), pointer :: ph  (:)       ! half-level model pressure (hPa)
  real    (kind=jprb), pointer :: t   (:)       ! temperature (K)
  real    (kind=jprb), pointer :: q   (:)       ! specific humidity (kg/kg)
  real    (kind=jprb), pointer :: rfl (:)       ! rain flux (kg/(m2))
  real    (kind=jprb), pointer :: sfl (:)       ! snow flux (kg/(m2))
  real    (kind=jprb), pointer :: cwc (:)       ! cloud liquid water mixing ratio (kg/kg)
  real    (kind=jprb), pointer :: cic (:)       ! ice water mixing ratio (kg/kg)
  real    (kind=jprb), pointer :: cc  (:)       ! cloud cover

  real    (kind=jprb) :: u10                    ! 10m wind speed, u (m/s)
  real    (kind=jprb) :: v10                    ! 10m wind speed, v (m/s)
  real    (kind=jprb) :: t2m                    ! 2m temperature (K)
  real    (kind=jprb) :: q2m                    ! 2m specific humidity (kg/kg)
  real    (kind=jprb) :: tsk                    ! skin temperature (K)
  real    (kind=jprb) :: lsm                    ! land-sea mask ()
  real    (kind=jprb) :: sim                    ! sea-ice mask ()
  real    (kind=jprb) :: slat                   ! sin (latitude) ()
  real    (kind=jprb) :: slon                   ! sin (longitude) ()
  real    (kind=jprb) :: clon                   ! cos (longitude) ()
  real    (kind=jprb) :: orog                   ! surface elevation (m)
end type mwave_phys_type  

type mwave_rad_type
  integer (kind=jpim) :: screen                 ! screening flag

  real    (kind=jprb) :: diag (nmwave_diag)     ! diagnostic output     
  real    (kind=jprb) :: grad_norm              ! sensitivity from gradient norm

  real    (kind=jprb) :: zenith                 ! satellite zenith angle (degrees)

  real    (kind=jprb) :: obs  (nmax_chan)       ! observed radiances (K)
  real    (kind=jprb) :: fw   (nmax_chan)       ! modelled radiances, forward (K)
  real    (kind=jprb) :: tl   (nmax_chan)       ! modelled radiances, perturbation (K/?)
  real    (kind=jprb) :: ad   (nmax_chan)       ! modelled radiances, gradient (?)
  real    (kind=jprb) :: oerr (nmax_chan)       ! observation error (K)

end type mwave_rad_type  

type mwave_ids
  integer (kind=jpim) :: bufr_id   ! satellite buffer ID e.g., 241=F08, 249=SSMIS, etc.
  integer (kind=jpim) :: satseries ! satellite series number.  e.g., NOAA=1, DMSP=2, etc.
  integer (kind=jpim) :: satid     ! satellite platform ID.  e.g. NOAA-17=17, F-15=15.
  integer (kind=jpim) :: sensid    ! Sensor ID.  e.g., SSMI=6, TMI=9, AMSUA=3.
  integer (kind=jpim) :: nchannels ! No of channels on sensor.  E.g., SSMI=7, AMSUB=5.
  real    (kind=jprb) :: zenith    ! Fixed or default zenith angle 
  integer (kind=jpim) :: nchan_sens ! channel for sensitivity test
  real    (kind=jprb) :: robs_err_clr(nmax_chan) ! Obs error by channel (clear sky)  [K]
  real    (kind=jprb) :: robs_err_cld(nmax_chan) ! Obs error by channel (cloud/rain) [K]
  real    (kind=jprb) :: rlimit_fgc  (nmax_chan) ! FG departure limit [sigmas]
end type mwave_ids

type (mwave_ids), allocatable :: mwave_id (:)  ! Sensor Information Array

! Status code bitfield.  
integer (kind=jpim), parameter :: &
 & mwave_use           = 0 , & ! Observation active if no other bits set
 & mwave_obs_tb        = 1 , & ! Observed TB out of bounds
 & mwave_negative_q    = 2 , & ! Negative Q in model profile
 & mwave_tsfc          = 3 , & ! Surface T < 274K in model
 & mwave_land          = 4 , & ! Land in model
 & mwave_sea_ice       = 5 , & ! Sea ice in model
 & mwave_latitude      = 6 , & ! Latitude outside bounds
 & mwave_no_obs        = 7 , & ! No obs for this grid point (grid point space only)
 & mwave_fg_depar      = 8 , & ! FG depar outside limit
 & mwave_contaminated  = 9     ! Obs rejected because neighbour on low-res grid rejected

! Value of status code bitfield when observation is active
integer (kind=jpim), parameter :: mwave_active = ibset(0,mwave_use)


! Cloud and rain tests bitfield. The record is partitioned as follows:

! Bits | 32  ...         16 | 15  ...          0 |
!      |     analysis       |     first guess    |

! Each individual record (analysis or first guess) looks like this:

! Bits |  >3       | 3 to 2                    | 1 to 0                        |
!      |  spare    | rain test (37v-37h < 40K) | cloud test (LWP > 0.01 kgm-2) |

! And each two-bit test field looks like this:

!  Model    Observation   Binary    Decimal    Meaning in contingency table

!  True       True          11         3       Hit
!  True       False         10         2       False alarm
!  False      True          01         1       Miss
!  False      False         00         0       Correct negative

! Note that the observational information is the same for both analysis and FG.

integer (kind=jpim), parameter :: cldbit_shift = 16 
integer (kind=jpim), parameter :: cldbit_cloud = 0 
integer (kind=jpim), parameter :: cldbit_rain  = 2
 
end module yommwave
