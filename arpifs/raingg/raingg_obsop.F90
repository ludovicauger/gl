subroutine raingg_obsop (kstart, kend, kproma, klev, &  ! in    : dimensions       
                      & yd_raingg_phys, yd_raingg_rr)    ! in/out: 2d/3d fields, FW

!**** Observation operator for 4D-Var with rain gauge observations

!     P. Lopez  ECMWF    August 2012

!     1. Call observation operator

!     RAINGG_OBSOP is called from CALLPAR (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yomraingg, only: raingg_phys_type, raingg_rr_type, &
                   & raingg_ok, raingg_sea, raingg_rr_low, &
                   & repslog, rr_min, nacclx, kaccl
use yomvar  , only: nsim4d
use yomct0  , only: nconf, lifstraj, lscreen

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kstart, kend, kproma, klev

type (raingg_phys_type), intent (inout) :: yd_raingg_phys (kproma)
type (raingg_rr_type)  , intent (inout) :: yd_raingg_rr   (kproma)

! Local variables
real    (kind=jprb) :: zconv, zprec_mmh, zlogrr_min
integer (kind=jpim) :: iprof, inprof, i, iaccl
integer (kind=jpim), dimension (kproma) :: jprof

! adjustment variables
real (kind=jprb) :: zhook_handle
    

if (lhook) call dr_hook ('RAINGG_OBSOP',0,zhook_handle)
  
! Equivalent of rr_min in log-space
zlogrr_min=log(rr_min + repslog)

! Loop over possible accumulation lengths
do iaccl = 1, nacclx

  ! Conversion factor from mm over accumulation period to mm/h
  zconv=1.0_JPRB/float(kaccl(iaccl))

  !* Land/sea mask screening in first high res. trajectory or at beginning of minimization
  if ( (lscreen .and. lifstraj) .or. (nconf == 131 .and. nsim4d == 0) ) then
  !  print*,'Rejecting sea points'
    do i = kstart, kend
      !* Reject sea points (resolution dependent) 
      if (yd_raingg_phys (i) % lsm < 0.05_JPRB) &
        & yd_raingg_rr (i) % screen (iaccl) = ibset (yd_raingg_rr (i) % screen (iaccl), raingg_sea)
    enddo
  endif
  
  !* Screening in low resolution trajectory at beginning of minimization
  if ( nconf == 131 .and. nsim4d == 0 ) then
  !  print*,'Rejecting too low rain values'
    do i = kstart, kend
      !* Screen out low precipitation points (mean obs in log-space is used here)
!LLL      if ( yd_raingg_phys (i) % precs (iaccl) * zconv < rr_min .or. &
!LLL          & yd_raingg_rr (i) % obs (iaccl) < zlogrr_min ) &
!LLL          & yd_raingg_rr (i) % screen (iaccl) = ibset (yd_raingg_rr (i) % screen (iaccl), raingg_rr_low)
      if ( yd_raingg_phys (i) % precs (iaccl) * zconv < rr_min .and. &
         & yd_raingg_rr (i) % obs (iaccl) < zlogrr_min ) &
         & yd_raingg_rr (i) % screen (iaccl) = ibset (yd_raingg_rr (i) % screen (iaccl), raingg_rr_low)
    enddo
  endif
  
  !* Extract active profiles
  inprof    = 0
  jprof (:) = 0
  do i = kstart, kend
    if ( raingg_ok(yd_raingg_rr (i) % screen (iaccl)) ) then 
      inprof = inprof + 1
      jprof (inprof) = i
    endif
  enddo
  
  ! Define first-guess surface precipitation (log-space)
  do iprof = 1, inprof
    i = jprof (iprof) 
    zprec_mmh = yd_raingg_phys (i) % precs (iaccl) * zconv
    yd_raingg_rr (i) % fw (iaccl) = log(zprec_mmh + repslog)
  enddo

! Loop over possible accumulation lengths
enddo

if (lhook) call dr_hook ('RAINGG_OBSOP',1,zhook_handle) 

end subroutine raingg_obsop
