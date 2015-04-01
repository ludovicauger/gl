module yomsmos
      
use parkind1, only: jpim, jprb
use pardim,   only: jpmxgl
!use parsmos,  only: npol_max, nang_max, nsmos_max
use yomcmempar, only: jpcharlen

implicit none

save

integer(kind=jpim)   :: nlenmax      ! max number of obs for allocation 

logical :: lesmos_active, lesmos_sekf

! Variables needed to assimilate SMOS data in the SEKF
integer (kind=jpim) :: npol_max              ! number of pols monitored
integer (kind=jpim) :: nang_max              ! number of angles monitored
integer (kind=jpim) :: nsmos_max             ! maximum number of assimilated observations per gp
real    (kind=jprb), allocatable :: nsmos_ang(:)  ! which angles monitored
real    (kind=jprb) :: delta_ang             ! offset for incidence angle


type smos_phys_type
 integer (kind=jpim) :: nlevelsur          ! number of surface levels
! prognostic/diagnostic meteo variables 
  real    (kind=jprb), pointer :: sm (:)   ! soil moisture 
  real    (kind=jprb), pointer :: st (:)   ! soil temperature
  real    (kind=jprb)   :: skt             ! skin temperature
  real    (kind=jprb)   :: t2m             ! 2m temperature
  real    (kind=jprb)   :: tlk             ! mixed-layer lake temperature
  real    (kind=jprb)   :: sndt            ! snow density
  real    (kind=jprb)   :: sndp            ! snow depth
! vegetation
  real    (kind=jprb)   :: laih            ! LAI high vegetation
  real    (kind=jprb)   :: lail            ! LAI low vegetation
  real    (kind=jprb)   :: fch             ! fraction cover high vegetation
  real    (kind=jprb)   :: fcl             ! fraction cover low vegetation
 integer  (kind=jpim)   :: vegth           ! high vegetation type
 integer  (kind=jpim)   :: vegtl           ! low vegetation type
! static variables
  real    (kind=jprb)   :: or              ! geopotential at surface (orography)
  real    (kind=jprb)   :: lsm             ! land-sea mask
 integer  (kind=jpim)   :: stp             ! soil type
end type smos_phys_type  

type smos_tb_type
  integer (kind=jpim), pointer :: screen (:,:) ! screening flag 
  real    (kind=jprb), pointer :: obs    (:,:) ! observed brightness temperature
  real    (kind=jprb), pointer :: fw     (:,:) ! modelled brightness temperature
  real    (kind=jprb), pointer :: ang    (:,:) ! incidence angle 
  real    (kind=jprb), pointer :: far    (:,:) ! faraday rotational angle
  real    (kind=jprb), pointer :: geo    (:,:) ! geometrical rotational angle
  real    (kind=jprb), pointer :: oerr              ! observation error 
  real    (kind=jprb), pointer :: bias              ! observation bias  
end type smos_tb_type

type smos_cmem_type
  character(len=jpcharlen) :: cidiel
  character(len=jpcharlen) :: citeff
  character(len=jpcharlen) :: cismr
  character(len=jpcharlen) :: cirghr
  character(len=jpcharlen) :: civeg
  character(len=jpcharlen) :: ciatm
  character(len=jpcharlen) :: citveg
  character(len=jpcharlen) :: cidveg 
  character(len=jpcharlen) :: citdiel 
end type smos_cmem_type 

type(smos_cmem_type)  :: yd_smos_cmem

! Status code bitfield.  
integer (kind=jpim), parameter :: &
 & smos_use            = 0 , & ! Observation active if no other bits set
 & smos_obs_tb         = 1 , & ! Observed TB out of bounds
 & smos_anaprop        = 2 , & ! Anomalous propagation in model
 & smos_sea            = 3 , & ! Sea or lake point in model
 & smos_snow           = 4 , & ! Surface snowfall probable according to model 2m temp.
 & smos_no_obs         = 5 , & ! No obs for this grid point (grid point space only)
 & smos_fg_depar       = 6 , & ! FG depar outside limit
 & smos_obs_pos        = 7     ! Position of obs in ILEN to active model 

! Value of status code bitfield when observation is active
integer (kind=jpim), parameter :: smos_active = ibset(0,smos_use)
integer (kind=jpim), parameter :: smos_active_sea = ibset(0,smos_sea)

!Variables for SMOS CDF matching 
!     ASMOS, BSMOS - parameters for linear scaling of TB 
!            derived from an offline analysis (stored in grib fields at T511 res.)
!     INROWS, ILONE, ZLAT0, ZLATI0 - define the geometry of the ASMOS, BSMOS grib fields
integer(kind=jpim)             :: inrows
integer(kind=jpim)             :: ilone(jpmxgl)
real  (kind=jprb)              :: zlat0, zlati0
real  (kind=jprb), allocatable :: asmos(:,:,:), bsmos(:,:,:)

end module yomsmos
