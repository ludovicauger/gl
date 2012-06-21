subroutine mwave_setup (knproc, kmyproc, kerror, kfile_id)

!**** Set up coefficients, constants, namelist for
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Read RT-coeff files
!     2. Read Namelist

!     MWAVE_SETUP is called from RTSETUP

!     Modifications:
!

!**** Modules
use yomlun  , only: nulout,  nulnam

!* kind     
use parkind1, only: jpim, jprb
use yomhook , only: lhook,   dr_hook

use yommwave, only: rlimit_sd, rlimit_lat, rlimit_dtb, rlimit_fgc, rlimit_sf, &
                  & nchan_active, robs_err_clr, robs_err_cld, ldmwave_test

implicit none      

integer (kind=jpim), intent ( in) :: kmyproc
integer (kind=jpim), intent ( in) :: knproc
integer (kind=jpim), intent ( in) :: kfile_id
integer (kind=jpim), intent (out) :: kerror

real (kind=jprb)    :: zhook_handle

#include "abor1.intfb.h"  
!#include "mwave_get_rtcoeff.intfb.h"  
#include "posnam.intfb.h"  

#include "nammwave.h"

if (lhook) call dr_hook ('MWAVE_SETUP',0,zhook_handle)

!* Read RTTOV clear-sky/scattering coefficients
kerror = 0
call mwave_get_rtcoeff (knproc, kmyproc, kerror, kfile_id)
if (kerror  /= 0) call abor1 ('MWAVE_SETUP: MWAVE_GET_RTCOEFF PROBLEM')
write (nulout,*) 'MWAVE_SETUP: DONE MWAVE_GET_RTCOEFF'

!* Set default constants
rlimit_sd        = 10000.0_JPRB
rlimit_lat       = 0.866_JPRB
rlimit_dtb       = 40.0_JPRB
rlimit_fgc       = 5.0_JPRB
rlimit_sf        = 0.3_JPRB
nchan_active (:) = 0
robs_err_clr (:) = 10.0_JPRB
robs_err_cld (:) = 10.0_JPRB
ldmwave_test     = .false.

!* Read Namelist
call posnam (nulnam,'NAMMWAVE')
read (nulnam,NAMMWAVE)
 
write (nulout,*) ' Namelist entries           '
write (nulout,*) ' Gridpoint-Obs. max. dist.: ', rlimit_sd                   
write (nulout,*) ' OBS-Rain detection limit:  ', rlimit_dtb                   
write (nulout,*) ' FG-check factor for sigma: ', rlimit_fgc                   
write (nulout,*) ' SIN(Latitude) limit:       ', rlimit_lat                     
write (nulout,*) ' Snow fraction limit:       ', rlimit_sf                     
write (nulout,*) ' Active channels:           ', nchan_active
write (nulout,*) ' TB errors clear-sky:       ', robs_err_clr  
write (nulout,*) ' TB errors clouds/rain      ', robs_err_cld 
write (nulout,*) ' Linearity/adjoint test:    ', ldmwave_test
  
if (lhook) call dr_hook ('MWAVE_SETUP',1,zhook_handle)

end subroutine mwave_setup
