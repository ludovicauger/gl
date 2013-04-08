subroutine raingg_obsop_tl (kstart, kend, kproma, klev, &       ! in    : dimensions       
                         & yd_raingg_phys_fw, yd_raingg_phys_tl, &
                         & yd_raingg_rr)                        ! in/out: 2d/3d fields, FW, TL

!**** Observation operator for 4D-Var with rain gauge observations (tangent-linear)

!     P. Lopez  ECMWF    August 2012

!     1. Call TL of observation operator

!     RAINGG_OBSOP_TL is called from CALLPARTL (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yomraingg, only: raingg_phys_type, raingg_rr_type, &
                  & raingg_ok, repslog, nacclx, kaccl

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kstart, kend, kproma, klev

type (raingg_phys_type), intent (inout) :: yd_raingg_phys_fw (kproma)
type (raingg_phys_type), intent (inout) :: yd_raingg_phys_tl (kproma)
type (raingg_rr_type)  , intent (inout) :: yd_raingg_rr      (kproma)

! Local variables
real    (kind=jprb) :: zconv, zprec_mmh_fw, zprec_mmh_tl
integer (kind=jpim) :: iprof, inprof, i, iaccl
integer (kind=jpim), dimension (kproma) :: jprof

! adjustment variables
real (kind=jprb) :: zhook_handle
    

if (lhook) call dr_hook ('RAINGG_OBSOP_TL',0,zhook_handle)
  
! Loop over possible accumulation lengths
do iaccl = 1, nacclx

  ! Conversion factor from mm over accumulation period to mm/h
  zconv=1.0_jprb/float(kaccl(iaccl))
  
  !* Extract active profiles
  inprof    = 0
  jprof (:) = 0
  do i = kstart, kend
    if ( raingg_ok(yd_raingg_rr (i) % screen (iaccl)) ) then 
      inprof = inprof + 1
      jprof (inprof) = i
    endif
  enddo
  
  ! Define first-guess and TL perturbation of surface precipitation (log-space)
  do iprof = 1, inprof
    i = jprof (iprof) 
  
    zprec_mmh_fw = yd_raingg_phys_fw (i) % precs (iaccl) * zconv
    zprec_mmh_tl = yd_raingg_phys_tl (i) % precs (iaccl) * zconv
  
    yd_raingg_rr (i) % fw (iaccl) = log(zprec_mmh_fw + repslog)
    yd_raingg_rr (i) % tl (iaccl) = zprec_mmh_tl / (zprec_mmh_fw + repslog)
  
  enddo

! Loop over possible accumulation lengths
enddo

if (lhook) call dr_hook ('RAINGG_OBSOP_TL',1,zhook_handle) 

end subroutine raingg_obsop_tl
