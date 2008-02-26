module yommwave
      
use parkind1, only: jpim, jprb
use parmwave

implicit none

save

real    (kind=jprb) :: rlimit_sd                             ! obs-grid search distance limit  [m]
real    (kind=jprb) :: rlimit_dtb                            ! tb37v-tb37h limit for obs       [K]
real    (kind=jprb) :: rlimit_fgc                            ! FG-check factor of obs. error   []
real    (kind=jprb) :: rlimit_lat                            ! upper sin(latitude) limit       []
real    (kind=jprb) :: rlimit_sf                             ! snow fraction limit             []

integer (kind=jpim) :: nchan_active (nchan_ssmi)             ! flags for active channels
real    (kind=jprb) :: robs_err_clr (nchan_ssmi)             ! O+F, clear-sky
real    (kind=jprb) :: robs_err_cld (nchan_ssmi)             ! O+F, clouds/rain

logical             :: lemwave_active
logical             :: ldmwave_test

integer (kind=jpim), allocatable :: ob_from    (:,:)
integer (kind=jpim), allocatable :: ob_jobs    (:,:)
integer (kind=jpim), allocatable :: ob_jrof_gp (:,:)
integer (kind=jpim), allocatable :: ob_index   (:)
integer (kind=jpim), allocatable :: gp_count   (:)
integer (kind=jpim), allocatable :: ob_count   (:)

type mwave_phys_type
     integer (kind=jpim) :: nlevels                          ! number of atmospheric levels
     integer (kind=jpim) :: nprofiles                        ! number of profiles
     
     real    (kind=jprb), pointer :: p   (:)                 ! full-level model pressure (hPa)
     real    (kind=jprb), pointer :: ph  (:)                 ! half-level model pressure (hPa)
     real    (kind=jprb), pointer :: t   (:)                 ! temperature (K)
     real    (kind=jprb), pointer :: q   (:)                 ! specific humidity (kg/kg)
     real    (kind=jprb), pointer :: rfl (:)                 ! rain flux (kg/(m2))
     real    (kind=jprb), pointer :: sfl (:)                 ! snow flux (kg/(m2))
     real    (kind=jprb), pointer :: cwc (:)                 ! cloud liquid water mixing ratio (kg/kg)
     real    (kind=jprb), pointer :: cic (:)                 ! ice water mixing ratio (kg/kg)
     real    (kind=jprb), pointer :: cc  (:)                 ! cloud cover
     
     real    (kind=jprb) :: u10                              ! 10m wind speed, u (m/s)
     real    (kind=jprb) :: v10                              ! 10m wind speed, v (m/s)
     real    (kind=jprb) :: t2m                              ! 2m temperature (K)
     real    (kind=jprb) :: q2m                              ! 2m specific humidity (kg/kg)
     real    (kind=jprb) :: tsk                              ! skin temperature (K)
     real    (kind=jprb) :: lsm                              ! land-sea mask ()
     real    (kind=jprb) :: sim                              ! sea-ice mask ()
     real    (kind=jprb) :: slat                             ! sin (latitude) ()
     real    (kind=jprb) :: slon                             ! sin (longitude) ()
     real    (kind=jprb) :: clon                             ! cos (longitude) ()
     real    (kind=jprb) :: rsfc                             ! surface rain flux (kg/(m2)
     real    (kind=jprb) :: ssfc                             ! surface snow flux (kg/(m2)
                       
end type mwave_phys_type  

type mwave_rad_type
     integer (kind=jpim) :: nchannels                        ! number of channels
     integer (kind=jpim) :: satid                            ! satellite ID
     integer (kind=jpim) :: ifov                             ! IFOV number
     integer (kind=jpim) :: screen                           ! screening flag
     
     real    (kind=jprb), pointer :: obs    (:)              ! observed radiances (K)
     real    (kind=jprb), pointer :: fw     (:)              ! modelled radiances, forward (K)
     real    (kind=jprb), pointer :: tl     (:)              ! modelled radiances, perturbation (K/?)
     real    (kind=jprb), pointer :: ad     (:)              ! modelled radiances, gradient (?)
     
     real    (kind=jprb), pointer :: oerr (:)                ! observation error (K)
     real    (kind=jprb), pointer :: bias (:)                ! observation error (K)
     
end type mwave_rad_type  

end module yommwave
