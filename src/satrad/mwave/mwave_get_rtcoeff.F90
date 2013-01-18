subroutine mwave_get_rtcoeff (knproc, kmyproc, kerror, kfile_id, &
 & knsat, kmaxchan, sat_series, sat_id, sat_sensor, i19v, i19h, i37v, i37h, ff_cwn)      
      
!**** Read scattering coefficients required for RTTOVSCATT
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Check files
!     2. Read files

!     MWAVE_GETRT_COEFF is called from RTSETUP

!     Modifications:
!
!     Alan Geer      14-Apr-2008    Extension to multiple sensors
!     Alan Geer      10-Jun-2009    Locate 19 and 37 GHz channels
!     WB / AJG       10-Nov-2009    Pass back channel central wavenumber
!
!* MODULES
use parkind1   , only: jpim, jprb 
use yomhook    , only: lhook,   dr_hook
      
use yomlun     , only: nulout, nulerr
use mwave_const, only: coef_rttov, coef_scatt, cwn_19, cwn_37, cwn_range
      
use rttov_const, only: errorstatus_fatal    ,&
                           & errorstatus_success  ,&
                           & default_err_unit
use rttov_types, only: rttov_options   
use rttov_distribute_mod, ONLY: rttov_distribute
#ifdef NECSX
use rttov_options_default_mod
#endif
                       
implicit none                       
      
!* RTTOV/RTTOVSCATT 
integer (kind=jpim), intent ( in) :: kmyproc
integer (kind=jpim), intent ( in) :: knproc
integer (kind=jpim), intent ( in) :: kfile_id
integer (kind=jpim), intent (out) :: kerror
integer (kind=jpim), intent ( in) :: knsat   ! number of sensors for which rttov coefficients are desired.
integer (kind=jpim), intent ( in) :: kmaxchan  ! max number of channels expected by IFS
integer (kind=jpim), intent ( in), dimension (knsat) :: sat_series  ! array of RTTOV satellite series numbers (NOAA=1, DMSP=2,...)
integer (kind=jpim), intent ( in), dimension (knsat) :: sat_id      ! array of RTTOV satellite id numbers (F-8, F-10, F-11, etc)
integer (kind=jpim), intent ( in), dimension (knsat) :: sat_sensor  ! array of RTTOV sensor id numbers (SSMI=6, SSMIS=10, ...) 
integer (kind=jpim), intent (out), dimension (knsat) :: i19v  ! 19v channel index
integer (kind=jpim), intent (out), dimension (knsat) :: i19h  ! 19h channel index
integer (kind=jpim), intent (out), dimension (knsat) :: i37v  ! 37v channel index
integer (kind=jpim), intent (out), dimension (knsat) :: i37h  ! 37h channel index
real    (kind=jprb), intent (out), dimension (knsat,kmaxchan) :: ff_cwn  ! Central wavenumber (cm-1) of channel 
integer (kind=jpim) :: Err_Unit                                             ! Logical error unit (<0 for default)
integer (kind=jpim) :: verbosity_level                                      ! (< 0 for default)            
integer (kind=jpim) :: i_coef, errorstatus, ioproc, isat
                   
real (kind=jprb) :: zhook_handle
Integer(Kind=jpim) :: instrument(3)  ! (platform, sat_id, inst) numbers
Integer(Kind=jpim) :: i_chan

logical :: aerosol, cloudy_ir

type( rttov_coef_scatt_ir)  :: coef_scatt_ir  ! Not required here but needed for rttov_readcoefs 
type( rttov_optpar_ir)      :: optp
      
!* INTERFACES
#include "rttov_errorhandling.h"
#include "rttov_readcoeffs.h"
#include "rttov_initcoeffs.h"
#include "rttov_readscattcoeffs.h"

if (lhook) call dr_hook('MWAVE_GET_RTCOEFF',0,zhook_handle)

! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif

!* Initialiase output indices
i19v(:) = -1
i19h(:) = -1
i37v(:) = -1
i37h(:) = -1

!* Initialise RTTOV error management with default value for the error unit number and fatal error message output
Err_unit        = -1
verbosity_level =  1
kerror          =  0
errorstatus     = errorstatus_success
   
call rttov_errorhandling (Err_unit, verbosity_level)
         
!* Allocate RTTOV coefficient storage
allocate( coef_rttov(knsat) )
allocate( coef_scatt(knsat) )

ff_cwn(:,:) = -1_jpim

!* Read RTTOV coef file for gaseous absorption
do isat = 1,knsat

  instrument(1) = sat_series (isat)
  instrument(2) = sat_id     (isat) 
  instrument(3) = sat_sensor (isat)

      ioproc=1
      call rttov_readcoeffs (errorstatus, aerosol, cloudy_ir, &
    & coef_rttov(isat), coef_scatt_ir, optp, instrument, &
        & kmyproc, ioproc, file_id = kfile_id)

  call rttov_initcoeffs (errorstatus, aerosol, cloudy_ir, coef_rttov(isat), &
        & coef_scatt_ir, optp, knproc, kmyproc, ioproc)

      if (errorstatus /= errorstatus_success ) then
          kerror = errorstatus
          write (nulout,*) 'rttov_readcoeffs fatal error'
	  if (lhook) call dr_hook('MWAVE_GET_RTCOEFF',1,zhook_handle)
          return
      endif

      write (nulout,*) 'MWAVE_GET_RTCOEFF: Read absorption coefficients'


  do i_chan = 1, coef_rttov(isat) % fmv_chn
  
  !* Determine locations of useful channels 
    if ( abs(coef_rttov(isat) % ff_cwn(i_chan) - cwn_19) < cwn_range .and. &
      &  coef_rttov(isat) % fastem_polar (i_chan) == 3 ) i19v(isat) = i_chan 
    if ( abs(coef_rttov(isat) % ff_cwn(i_chan) - cwn_19) < cwn_range .and. &
      &  coef_rttov(isat) % fastem_polar (i_chan) == 4 ) i19h(isat) = i_chan 
    if ( abs(coef_rttov(isat) % ff_cwn(i_chan) - cwn_37) < cwn_range .and. &
      &  coef_rttov(isat) % fastem_polar (i_chan) == 3 ) i37v(isat) = i_chan 
    if ( abs(coef_rttov(isat) % ff_cwn(i_chan) - cwn_37) < cwn_range .and. &
      &  coef_rttov(isat) % fastem_polar (i_chan) == 4 ) i37h(isat) = i_chan 
     
    !* Store channel wavenumber for use in IFS  
    if (i_chan <= kmaxchan) ff_cwn(isat,i_chan) = coef_rttov(isat) % ff_cwn(i_chan)
    
  enddo

  !* Read RTTOV coef file for cloud/rain absorption/scattering
      ioproc=1
  call rttov_readscattcoeffs (errorstatus, coef_rttov (isat), coef_scatt (isat), &
   & kmyproc, knproc, ioproc)

      if (errorstatus /= errorstatus_success ) then
          kerror = errorstatus
          write (nulout,*) 'rttov_readscattcoeffs fatal error'
	  if (lhook) call dr_hook('MWAVE_GET_RTCOEFF',1,zhook_handle)
          return
      endif
      
      write (nulout,*) 'MWAVE_GET_RTCOEFF: Read scattering coefficients'
      
enddo

if (lhook) call dr_hook('MWAVE_GET_RTCOEFF',1,zhook_handle)

end subroutine mwave_get_rtcoeff

