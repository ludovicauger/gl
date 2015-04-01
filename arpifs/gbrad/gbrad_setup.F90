subroutine gbrad_setup

!**** Set up constants for radar precipitation assimilation

!     P. Lopez   ECMWF    December 2008

!     GBRAD_SETUP is called from SUOBS

!     Modifications:
!     F. Vana   24-Oct-2013  Moving trajectory to TRAJ_PHYS_TLAD

!**** Modules

!* kind     
use parkind1, only : jprb

!* others
use yomhook , only : lhook,   dr_hook
use yomgbrad, only : rlimit_sd, rr_min, repslog
use yomphy2 , only : YRPHY2
use yoephy  , only : yrephy
use yomlun  , only : nulout

implicit none      

real (kind=jprb) :: zhook_handle

#include "abor1.intfb.h"

if (lhook) call dr_hook ('GBRAD_SETUP',0,zhook_handle)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY)

!* Set default constants
rlimit_sd = 10000.0_JPRB  !  Grid point to obs maximum distance
rr_min    = 0.001_JPRB    !  Precipitation minimum threshold for screening
repslog   = 1.0_JPRB      !  Constant offset in precip logarithmic transform

! check accumulation length
if (mod(yrephy%npraccl,nint(tsphy)) /= 0) then
  call abor1('NPRACCL should be an exact multiple of physics time step TSPHY')
endif
 
write (nulout,*) ' GBRAD set-up'
write (nulout,*) ' Grid point-Obs. max. dist. [m]     :  ', rlimit_sd                   
write (nulout,*) ' Precipitation Threshold [mm/h]     :  ', rr_min                     
write (nulout,*) ' Offset in RR log transform         :  ', repslog                   
  
END ASSOCIATE
if (lhook) call dr_hook ('GBRAD_SETUP',1,zhook_handle)

end subroutine gbrad_setup
