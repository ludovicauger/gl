subroutine onedvar_setup (knproc, kmyproc, kerror, kfile_id)

!**** Set up coefficients, constants, namelist for
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Read RT-coeff files
!     2. Read B correlations
!     3. Read Namelist

!     ONEDVAR_SETUP is called from RTSETUP

!     Modifications:
!
!     A. Geer     22-Mar-2006  Retrieve 10m wind; check Tb analysis
!                              departures

!**** Modules
use yomlun    , only: nulout, nulnam, nulerr

!* kind     
use parkind1  , only: jpim, jprb
use yomhook   , only: lhook,   dr_hook

use paronedvar, only: ns_ssmi, ne_ssmi, nchan_obs
use yomonedvar, only: rlimit_rr, rlimit_sf, rlimit_dtb, rlimit_dep, rlimit_inc, rlimit_ls, rlimit_lat, rlimit_sd, &
                   &  nobs_chan, robs_err, ran_err, robs_bias, lerain_anerr, lerain_lintest, lerain_lev, &
                   &  lerain_lb, rsig_uv10, rlimit_an_dep

implicit none      

integer (kind=jpim), intent ( in) :: kmyproc
integer (kind=jpim), intent ( in) :: knproc
integer (kind=jpim), intent ( in) :: kfile_id
integer (kind=jpim), intent (out) :: kerror

integer (kind=jpim) :: ioerr, issmi, ichan

real (kind=jprb)    :: zhook_handle

#include "abor1.intfb.h"  
!#include "onedvar_get_rtcoeff.intfb.h"  
#include "onedvar_get_bgcor.intfb.h"  
#include "posnam.intfb.h"  

#include "namonedvar.h"

if (lhook) call dr_hook ('ONEDVAR_SETUP',0,zhook_handle)

!* Read RTTOV clear-sky/scattering coefficients
kerror = 0
call onedvar_get_rtcoeff (knproc, kmyproc, kerror, kfile_id)
if (kerror  /= 0) call abor1 ('ONEDVAR_SETUP: ONEDVAR_GET_RTCOEFF PROBLEM')
write (nulout,*) 'ONEDVAR_SETUP: DONE ONEDVAR_GET_RTCOEFF'

!* Read T, q, rh' background error correlations   
kerror = 0
call onedvar_get_bgcor   (knproc, kmyproc, kerror, kfile_id)
if (kerror /= 0) call abor1 ('ONEDVAR_SETUP: ONEDVAR_GET_BGCOR PROBLEM')   
write (nulout,*) 'ONEDVAR_SETUP: DONE ONEDVAR_GET_BGCOR'

!* Set default constants
rlimit_rr         = 1.0e-06
rlimit_sf         = 0.3_jprb
rlimit_dtb        = 40.0_JPRB
rlimit_dep        = 40.0_JPRB
rlimit_an_dep     = 1.0_JPRB
rlimit_inc        = 0.2_JPRB
rlimit_ls         = 0.01_JPRB
rlimit_lat        = 0.85_JPRB
rlimit_sd         = 1.0e+05
nobs_chan (:)     = 0
robs_err  (:)     = 5.0_JPRB
ran_err           = 0.3_JPRB
robs_bias (:,:,:) = 0.0_JPRB
lerain_anerr      = .true.
lerain_lintest    = .true.
lerain_lev        = .false.
lerain_lb         = .true.
rsig_uv10         = 1.5_JPRB

!* Read namelist
call posnam (nulnam,'NAMONEDVAR')
read (nulnam,NAMONEDVAR)
 
write (nulout,*) ' Namelist entries            '
write (nulout,*) ' FG-Rain detection limit:    ', rlimit_rr                     
write (nulout,*) ' Snow fraction limit:        ', rlimit_sf                     
write (nulout,*) ' OBS-Rain detection limit:   ', rlimit_dtb                   
write (nulout,*) ' FG TB-departure limit:      ', rlimit_dep   
write (nulout,*) ' AN scaled dep. growth limit:', rlimit_an_dep                                   
write (nulout,*) ' Rel. TCWV increment limit:  ', rlimit_inc                   
write (nulout,*) ' L/S fraction limit:         ', rlimit_ls                    
write (nulout,*) ' Latitude limit:             ', rlimit_lat
write (nulout,*) ' OBS/Grid max. distance:     ', rlimit_sd  
write (nulout,*) ' Active channels:            ', nobs_chan
write (nulout,*) ' TB errors:                  ', robs_err  
write (nulout,*) ' TCWV AN/FG error fraction:  ', ran_err  
write (nulout,*) ' TCWV AN-error calculation:  ', lerain_anerr 
write (nulout,*) ' 1D-Var H linearity test:    ', lerain_lintest 
write (nulout,*) ' Level variables to ODB:     ', lerain_lev 
write (nulout,*) ' Load Balancing              ', lerain_lb 
write (nulout,*) ' 10m wind BG err. std. dev.  ', rsig_uv10 

!* Read bias correction coefficients by satellite
ioerr = 0
open (10, file = 'biascoef.ssmi', status = 'old', iostat = ioerr)

if (ioerr /= 0) then
   write (nulerr,*) ' No SSM/I bias correction file <biascoef.ssmi> found!'
if (lhook) call dr_hook ('ONEDVAR_SETUP',1,zhook_handle)
   return
endif

do issmi = ns_ssmi, ne_ssmi
   read (10,*) 
   do ichan = 1, nchan_obs
      read (10,*) robs_bias (issmi,ichan,:)
      
      write (nulout,*) 'SSM/I ID: ', issmi, '  Channel: ', ichan, '  Bias corr. coeff.: ', robs_bias (issmi,ichan,:)  
   enddo
enddo
close (10)
   
if (lhook) call dr_hook ('ONEDVAR_SETUP',1,zhook_handle)

end subroutine onedvar_setup
