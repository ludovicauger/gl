subroutine gbrad_obsop (kstart, kend, kproma, klev, &  ! in    : dimensions       
                      & yd_gbrad_phys, yd_gbrad_rr)    ! in/out: 2d/3d fields, FW

!**** Observation operator for 4D-Var with radar rain observations

!     P. Lopez  ECMWF    December 2008

!     1. Call observation operator

!     GBRAD_OBSOP is called from CALLPAR (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yomgbrad, only: gbrad_phys_type, gbrad_rr_type, &
                  & gbrad_ok, gbrad_sea, gbrad_rr_low, &
                  & repslog, rr_min 
use yomvar  , only: nsim4d
use yomct0  , only: nconf, lifstraj, lscreen
use yoephy  , only: yrephy

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kstart, kend, kproma, klev

type (gbrad_phys_type), intent (inout) :: yd_gbrad_phys (kproma)
type (gbrad_rr_type)  , intent (inout) :: yd_gbrad_rr   (kproma)

! Local variables
real    (kind=jprb) :: zconv, zprec_mmh, zlogrr_min
integer (kind=jpim) :: iprof, inprof, i
integer (kind=jpim), dimension (kproma) :: jprof

! adjustment variables
real (kind=jprb) :: zhook_handle
    

if (lhook) call dr_hook ('GBRAD_OBSOP',0,zhook_handle)
  
! Conversion factor from mm over accumulation period to mm/h
zconv=3600._jprb/float(yrephy%npraccl)
! Equivalent of rr_min in log-space
zlogrr_min=log(rr_min + repslog)

!* Land/sea mask screening in first high res. trajectory or at beginning of minimization
if ( (lscreen .and. lifstraj) .or. (nconf == 131 .and. nsim4d == 0) ) then
! print*,'Rejecting sea points'
  do i = kstart, kend
    !* Reject sea points (resolution dependent) 
    if (yd_gbrad_phys (i) % lsm < 0.5_JPRB) &
      & yd_gbrad_rr (i) % screen = ibset (yd_gbrad_rr (i) % screen, gbrad_sea)
  enddo
endif

!* Screening in low resolution trajectory at beginning of minimization
if ( nconf == 131 .and. nsim4d == 0 ) then
! print*,'Rejecting too low rain values'
  do i = kstart, kend
    !* Screen out low precipitation points (mean obs in log-space is used here)
    if ( yd_gbrad_phys (i) % precs * zconv < rr_min .or. &
        & yd_gbrad_rr (i) % obs < zlogrr_min ) &
        & yd_gbrad_rr (i) % screen = ibset (yd_gbrad_rr (i) % screen, gbrad_rr_low)
  enddo
endif

!* Extract active profiles
inprof    = 0
jprof (:) = 0
do i = kstart, kend
  if ( gbrad_ok(yd_gbrad_rr (i) % screen) ) then 
    inprof = inprof + 1
    jprof (inprof) = i
  endif
enddo

! Define first-guess surface precipitation (log-space)
do iprof = 1, inprof
  i = jprof (iprof) 
  zprec_mmh = yd_gbrad_phys (i) % precs * zconv
  yd_gbrad_rr (i) % fw = log(zprec_mmh + repslog)
enddo

if (lhook) call dr_hook ('GBRAD_OBSOP',1,zhook_handle) 

end subroutine gbrad_obsop
