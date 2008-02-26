subroutine mwave_screen (kstart, kend, kproma, klev, kchannels, &      ! in    : dimensions        
                       & yd_mwave_phys, yd_mwave_rad)                  ! in/out: 2d/3d fields


!**** Observation screening for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Pre-screening        

!     MWAVE_SCREEN is called from CALLPAR (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Recoded to outsource phys operators to CALLPAR
!                               Use new F90 types
!

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: rlimit_dtb, rlimit_fgc, rlimit_lat, rlimit_sf, robs_err_clr, robs_err_cld, &
                  & mwave_phys_type, mwave_rad_type

implicit none
         
!* Common variables
integer (kind=jpim), intent (in)       :: kstart, kend, kproma, klev, kchannels

type (mwave_phys_type), intent (inout) :: yd_mwave_phys (kproma)
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad  (kproma)

!* Local variables
real    (kind=jprb), dimension (kchannels) :: zobs_err
real    (kind=jprb) :: zlwp, zrwp, zswp
integer (kind=jpim) :: iproma, ichan, ilev
             
! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "mwave_obsop.intfb.h"

if (lhook) call dr_hook ('MWAVE_SCREEN',0,zhook_handle)

!* Initialize screening flag
yd_mwave_rad (:) % screen = 0

!* Loop over active profiles
do iproma = kstart, kend

!* TB limits
   do ichan = 1, kchannels
      if (yd_mwave_rad (iproma) % obs (ichan) < 50.0_JPRB .or. yd_mwave_rad (iproma) % obs (ichan) > 350.0_JPRB) &
        & yd_mwave_rad (iproma) % screen = ibset (yd_mwave_rad (iproma) % screen, 1)
   enddo  
   
!* Check for negative q
   if (any (yd_mwave_phys (iproma) % q (1:klev) < 0.0_JPRB)) &
        & yd_mwave_rad (iproma) % screen = ibset (yd_mwave_rad (iproma) % screen, 2)

!* Land/sea-ice contamination latitude limits
   if (     yd_mwave_phys (iproma) % tsk < 274.0_JPRB)   yd_mwave_rad (iproma) % screen = ibset (yd_mwave_rad (iproma) % screen, 3)
   if (     yd_mwave_phys (iproma) % lsm /=  0.0_JPRB)   yd_mwave_rad (iproma) % screen = ibset (yd_mwave_rad (iproma) % screen, 4)
   if (     yd_mwave_phys (iproma) % sim /=  0.0_JPRB)   yd_mwave_rad (iproma) % screen = ibset (yd_mwave_rad (iproma) % screen, 5)
   if (abs (yd_mwave_phys (iproma) % slat) > rlimit_lat) yd_mwave_rad (iproma) % screen = ibset (yd_mwave_rad (iproma) % screen, 6)
   
!* Excessive snow
   zrwp = 0.0_jprb
   zswp = 0.0_jprb

   do ilev = 1, klev
      zrwp = zrwp + yd_mwave_phys (iproma) % rfl (ilev) &
               & * (yd_mwave_phys (iproma) % ph (ilev+1) - yd_mwave_phys (iproma) % ph (ilev))
      zswp = zswp + yd_mwave_phys (iproma) % sfl (ilev) &
               & * (yd_mwave_phys (iproma) % ph (ilev+1) - yd_mwave_phys (iproma) % ph (ilev))
   enddo
      
   if (zswp >= rlimit_sf * zrwp) yd_mwave_rad (iproma) % screen = ibset (yd_mwave_rad (iproma) % screen, 7)
      
!* Cloud/precip presence in observation
   zlwp = 0.0_JPRB
   if (yd_mwave_rad (iproma) % obs (3) < 280.0_jprb .and. yd_mwave_rad (iproma) % obs (4) < 280.0_jprb) &
   &   zlwp = 4.2993 + 0.399635 * log(280.0 - yd_mwave_rad (iproma) % obs (3)) &
                   & - 1.406920 * log(280.0 - yd_mwave_rad (iproma) % obs (4))

!* Set active flag and initial observation error   
   if (yd_mwave_rad (iproma) % screen == 0 .and. &
   &  (zlwp > 0.01_jprb .or. yd_mwave_rad (iproma) % obs (kchannels-3) &
                         & - yd_mwave_rad (iproma) % obs (kchannels-2) < rlimit_dtb)) then
       zobs_err (1:kchannels) = robs_err_cld (1:kchannels) 
   else
       zobs_err (1:kchannels) = robs_err_clr (1:kchannels)
       yd_mwave_rad (iproma) % screen = ibset (yd_mwave_rad (iproma) % screen, 6)   ! rejects clear obs like latitudes
   endif

   if (yd_mwave_rad (iproma) % screen == 0) then
       yd_mwave_rad (iproma) % screen = 1
              
!      yd_mwave_rad (iproma) % bias (1:kchannels) = 0.0_jprb         ! PB: taken out because covered by VarBC
       yd_mwave_rad (iproma) % oerr (1:kchannels) = zobs_err (1:kchannels)
   endif   
enddo  ! iproma-loop

!* Call forward operator
call mwave_obsop (kstart, kend, kproma, klev, kchannels, yd_mwave_phys, yd_mwave_rad)

!* Check if FG-departures within rlimit_fgc * observation error
do iproma = kstart, kend
   if (yd_mwave_rad (iproma) % screen == 1) then 
       do ichan = 1, kchannels    
          if (abs (yd_mwave_rad (iproma) % obs (ichan) - yd_mwave_rad (iproma) % fw (ichan)) > zobs_err (ichan) * rlimit_fgc) & 
                & yd_mwave_rad (iproma) % screen = ibset (yd_mwave_rad (iproma) % screen, 8)       
       enddo  ! ichan-loop
   endif 
enddo  ! iproma-loop

if (lhook) call dr_hook ('MWAVE_SCREEN',1,zhook_handle)

end subroutine mwave_screen 
