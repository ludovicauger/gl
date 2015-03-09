subroutine gbrad_obsop_ad (kstart, kend, kproma, klev, &         ! in    : dimensions       
                         & yd_gbrad_phys_fw, yd_gbrad_phys_ad, &
                         & yd_gbrad_rr)                          ! in/out: 2d/3d fields, FW, AD

!**** Observation operator for 4D-Var with radar rain observations (adjoint)

!     P. Lopez  ECMWF    December 2008

!     1. Call adjoint of observation operator

!     GBRAD_OBSOP_AD is called from CALLPARAD (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yomgbrad, only: gbrad_phys_type, gbrad_rr_type, &
                  & gbrad_ok, repslog  
use yoephy  , only: yrephy

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kstart, kend, kproma, klev

type (gbrad_phys_type), intent (inout) :: yd_gbrad_phys_fw (kproma)
type (gbrad_phys_type), intent (inout) :: yd_gbrad_phys_ad (kproma)
type (gbrad_rr_type)  , intent (inout) :: yd_gbrad_rr      (kproma)

! Local variables
real    (kind=jprb) :: zconv, zprec_mmh_fw, zprec_mmh_ad
integer (kind=jpim) :: iprof, inprof, i
integer (kind=jpim), dimension (kproma) :: jprof

! adjustment variables
real (kind=jprb) :: zhook_handle
    

if (lhook) call dr_hook ('GBRAD_OBSOP_AD',0,zhook_handle)
  
! Conversion factor from mm over accumulation period to mm/h
zconv=3600._jprb/float(yrephy%npraccl)

!* Extract active profiles
inprof    = 0
jprof (:) = 0
do i = kstart, kend
  if ( gbrad_ok(yd_gbrad_rr (i) % screen) ) then 
    inprof = inprof + 1
    jprof (inprof) = i
  endif
enddo

! Define first-guess and adjoint of surface precipitation (log-space)
do iprof = 1, inprof
  i = jprof (iprof) 

  ! Trajectory
  zprec_mmh_fw = yd_gbrad_phys_fw (i) % precs * zconv
  yd_gbrad_rr (i) % fw = log(zprec_mmh_fw + repslog)

  ! Adjoint of forward operator
  zprec_mmh_ad = yd_gbrad_rr (i) % ad / (zprec_mmh_fw + repslog)
  yd_gbrad_rr (i) % ad = 0.0_jprb

  yd_gbrad_phys_ad (i) % precs = yd_gbrad_phys_ad (i) % precs + zprec_mmh_ad * zconv
  zprec_mmh_ad = 0.0_jprb
   
enddo

if (lhook) call dr_hook ('GBRAD_OBSOP_AD',1,zhook_handle) 

end subroutine gbrad_obsop_ad
