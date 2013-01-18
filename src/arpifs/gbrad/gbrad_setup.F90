subroutine gbrad_setup

!**** Set up constants for radar precipitation assimilation

!     P. Lopez   ECMWF    December 2008

!     GBRAD_SETUP is called from SUOBS

!     Modifications:

!**** Modules

!* kind     
use parkind1, only : jpim, jprb

!* others
use yomhook , only : lhook,   dr_hook
use yomgbrad, only : rlimit_sd, rr_min, repslog, traj_gbrad_rr
use yomphy2 , only : tsphy
use yoephy  , only : npraccl
use yomlun  , only : nulout
use yomdim  , only : nproma, ngpblks
use yomct0  , only : nstop

implicit none      

real (kind=jprb) :: zhook_handle

#include "abor1.intfb.h"

if (lhook) call dr_hook ('GBRAD_SETUP',0,zhook_handle)

!* Set default constants
rlimit_sd = 10000.0_JPRB  !  Grid point to obs maximum distance
rr_min    = 0.001_JPRB    !  Precipitation minimum threshold for screening
repslog   = 1.0_JPRB      !  Constant offset in precip logarithmic transform

! check accumulation length
if (mod(npraccl,nint(tsphy)) /= 0) then
  call abor1('NPRACCL should be an exact multiple of physics time step TSPHY')
endif
 
write (nulout,*) ' GBRAD set-up'
write (nulout,*) ' Grid point-Obs. max. dist. [m]     :  ', rlimit_sd                   
write (nulout,*) ' Precipitation Threshold [mm/h]     :  ', rr_min                     
write (nulout,*) ' Offset in RR log transform         :  ', repslog                   
  
! Allocate global array to transfer trajectory accumulated precipitation from TL to AD
if (.not.allocated(traj_gbrad_rr)) then
  allocate(traj_gbrad_rr(nproma,ngpblks,nstop))
  write (nulout,*) 'Allocated array TRAJ_GBRAD_RR ',size(traj_gbrad_rr),shape(traj_gbrad_rr)
endif
 
if (lhook) call dr_hook ('GBRAD_SETUP',1,zhook_handle)

end subroutine gbrad_setup
