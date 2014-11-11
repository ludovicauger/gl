subroutine raingg_obsop_ad (kstart, kend, kproma, klev, &         ! in    : dimensions       
                         & yd_raingg_phys_fw, yd_raingg_phys_ad, &
                         & yd_raingg_rr)                          ! in/out: 2d/3d fields, FW, AD

!**** Observation operator for 4D-Var with rain gauge observations (adjoint)

!     P. Lopez  ECMWF    August 2012

!     1. Call adjoint of observation operator

!     RAINGG_OBSOP_AD is called from CALLPARAD (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yomraingg, only: raingg_phys_type, raingg_rr_type, raingg_ok, &
                  & repslog, nacctot, kacclt, naccst, naccend
use yomct3  , only: nstep

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kstart, kend, kproma, klev

type (raingg_phys_type), intent (inout) :: yd_raingg_phys_fw (kproma)
type (raingg_phys_type), intent (inout) :: yd_raingg_phys_ad (kproma)
type (raingg_rr_type)  , intent (inout) :: yd_raingg_rr      (kproma)

! Local variables
real    (kind=jprb) :: zconv, zprec_mmh_fw, zprec_mmh_ad
integer (kind=jpim) :: iprof, inprof, i, iacc
integer (kind=jpim), dimension (kproma) :: jprof

real (kind=jprb) :: zhook_handle
    

if (lhook) call dr_hook ('RAINGG_OBSOP_AD',0,zhook_handle)
  
! Loop over possible accumulations.
do iacc = 1, nacctot
  
  ! Conversion factor from mm over accumulation period to mm/h.
  zconv=1.0_jprb/float(kacclt(iacc))
  
  ! Check whether current time step lies within rain accumulation window.
  if (nstep >= naccst(iacc) .and. nstep <= naccend(iacc)) then

    !* Extract active profiles.
    inprof    = 0
    jprof (:) = 0
    do i = kstart, kend
      if ( raingg_ok (yd_raingg_rr (i) % screenad (iacc)) ) then 
        inprof = inprof + 1
        jprof (inprof) = i
      endif
    enddo
    
    ! Define first-guess and adjoint of surface precipitation (log-space).
    do iprof = 1, inprof
      i = jprof (iprof) 
    
      ! Trajectory
      zprec_mmh_fw = yd_raingg_phys_fw (i) % precsad (iacc) * zconv
    
      ! Adjoint of forward operator
      zprec_mmh_ad = yd_raingg_rr (i) % ad (iacc) / (zprec_mmh_fw + repslog)
      yd_raingg_rr (i) % ad (iacc) = 0.0_jprb
    
      yd_raingg_phys_ad (i) % precsad (iacc) = yd_raingg_phys_ad (i) % precsad (iacc) &
                                          & + zprec_mmh_ad * zconv
    enddo

  ! Check whether current time step lies within rain accumulation window.
  endif

! Loop over possible accumulation lengths.
enddo

if (lhook) call dr_hook ('RAINGG_OBSOP_AD',1,zhook_handle) 

end subroutine raingg_obsop_ad
