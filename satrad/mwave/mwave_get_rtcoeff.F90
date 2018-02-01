subroutine mwave_get_rtcoeff (knproc, kmyproc, kerror, kfile_id, &
 & knsat, kmaxchan, sat_series, sat_id, sat_sensor, i19v, i19h, i22v, i37v, &
 & i37h, i50v, i50h, i91v, i91h, i150h, ff_cwn)      
      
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
!     T.Wilhelmsson  11-Jan-2011    Distributed file IO 
!     Alan Geer      11-Aug-2010    No longer need 19 GHz 
!     Niels Bormann  08-Mar-2011    RTTOV-10
!     Cristina Lupu  01/02/2013     RTTOV-11
!     Alan Geer      09-Aug-2013    More channels located and passed back
!     Alan Geer      02-May-2014    Issues with MHS (RTTOV mixes it up with an AMSU-B)
!     Alan Geer      15-Jan-2015    Dealing with SSMIS F-16 50v / F-17-on 50h channel.
!     Cristina Lupu  28-Feb-2017    RTTOV 12.1 updates
!
!INTF_OFF
#include "throw.h"
!* MODULES
use yomhook    , only: lhook,   dr_hook
      
use yomlun     , only: nulout, nulerr
use mwave_const, only: coef_rttov, coef_scatt, cwn_19, cwn_24, cwn_37, cwn_50, cwn_91, cwn_150, &
  & cwn_range, cwn_range_relaxed, cwn_range_very_relaxed
      
use rttov_const, only: errorstatus_fatal    ,&
                           & errorstatus_success  ,&
                           & default_err_unit
use rttov_types, only: rttov_options,  rttov_options_scatt   
use rttov_distribute_mod, ONLY: rttov_distribute
#ifdef NECSX
use rttov_options_default_mod
#endif
                       
!INTF_ON
use parkind1   , only: jpim, jprb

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
integer (kind=jpim), intent (out), dimension (knsat) :: i19v
integer (kind=jpim), intent (out), dimension (knsat) :: i19h
integer (kind=jpim), intent (out), dimension (knsat) :: i22v  
integer (kind=jpim), intent (out), dimension (knsat) :: i37v  ! 37v channel index
integer (kind=jpim), intent (out), dimension (knsat) :: i37h  ! 37h channel index
integer (kind=jpim), intent (out), dimension (knsat) :: i50v  
integer (kind=jpim), intent (out), dimension (knsat) :: i50h  
integer (kind=jpim), intent (out), dimension (knsat) :: i91v
integer (kind=jpim), intent (out), dimension (knsat) :: i91h
integer (kind=jpim), intent (out), dimension (knsat) :: i150h
 
real    (kind=jprb), intent (out), dimension (knsat,kmaxchan) :: ff_cwn  ! Central wavenumber (cm-1) of channel
!INTF_END

integer (kind=jpim) :: Err_Unit                                             ! Logical error unit (<0 for default)
integer (kind=jpim) :: verbosity_level                                      ! (< 0 for default)            
integer (kind=jpim) :: i_coef, errorstatus, ioproc, isat, err
logical             :: lpol
         
real (kind=jprb) :: zcwn     
real (kind=jprb) :: zhook_handle
Integer(Kind=jpim) :: instrument(3)  ! (platform, sat_id, inst) numbers
Integer(Kind=jpim) :: i_chan, ipol
type(rttov_options) :: opts
type(rttov_options_scatt) :: opts_scatt


!* INTERFACES
#include "rttov_errorreport.intfb.h"
#include "rttov_init_coefs.intfb.h"
#include "rttov_errorhandling.intfb.h"
#include "rttov_nullify_coefs.intfb.h"
#include "rttov_read_coefs.intfb.h"
#include "rttov_distribute_coefs.intfb.h"
#include "rttov_nullify_scattcoeffs.intfb.h"
#include "rttov_read_scattcoeffs.intfb.h"
#include "rttov_distribute_scattcoeffs.intfb.h"
      
TRY

if (lhook) call dr_hook('MWAVE_GET_RTCOEFF',0,zhook_handle)

! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif

!* Initialiase output indices
i19v(:) = -1
i19h(:) = -1
i22v(:) = -1
i37v(:) = -1
i37h(:) = -1
i50v(:) = -1
i50h(:) = -1
i91v(:) = -1
i91h(:) = -1
i150h(:) = -1

!* Initialise RTTOV error management with default value for the error unit number and fatal error message output
Err_unit        =  nulerr
verbosity_level =  -1
kerror          =  0
errorstatus     = errorstatus_success
   
call rttov_errorhandling (Err_unit)

!* Allocate RTTOV coefficient storage
allocate( coef_rttov(knsat) )
allocate( coef_scatt(knsat) )
         
ff_cwn(:,:) = -1_jpim

!* Read RTTOV coef file for gaseous absorption
do isat = 1,knsat

  call rttov_nullify_coefs(coef_rttov(isat))

  instrument(1) = sat_series (isat)
  instrument(2) = sat_id     (isat) 
  instrument(3) = sat_sensor (isat)

  opts % rt_ir % addaerosl = .false.
  opts % rt_ir % addclouds = .false.

      ioproc=1

  if(kmyproc == ioproc) Then
    call rttov_read_coefs (errorstatus,       &
      &                    coef_rttov(isat),  &
      &                    opts,              &
      &                    instrument = instrument)
  endif

  if (knproc > 0) call rttov_distribute(ioproc, errorstatus)

  THROWM(errorstatus /= errorstatus_success,'rttov_read_coeffs fatal error')

  if( knproc > 0) call rttov_distribute_coefs(ioproc, coef_rttov(isat))

  If(kmyproc /= ioproc) Then

  call rttov_init_coefs (errorstatus,opts,coef_rttov(isat))
  
  THROW(errorstatus /= errorstatus_success)
  write (nulout,*) 'MWAVE_GET_RTCOEFF: Read absorption coefficients'
  
  Endif


  do i_chan = 1, coef_rttov(isat) % coef % fmv_chn
  
    !* Determine locations of useful channels. It's not possible to automatically determine the 183 GHz channels 
    zcwn = coef_rttov(isat) % coef % ff_cwn(i_chan)
    ipol = coef_rttov(isat) % coef % fastem_polar(i_chan)
    lpol = ipol ==1 .or. ipol==2

    if ( abs(zcwn - cwn_19) < cwn_range .and. ipol == 3 ) i19v(isat) = i_chan 
    if ( abs(zcwn - cwn_19) < cwn_range .and. ipol == 4 ) i19h(isat) = i_chan 

    if ( abs(zcwn - cwn_24) < cwn_range_relaxed .and. ipol == 3 ) i22v(isat) = i_chan ! 22 or 24 GHz ok here

    if ( abs(zcwn - cwn_37) < cwn_range .and. ipol == 3 ) i37v(isat) = i_chan 
    if ( abs(zcwn - cwn_37) < cwn_range .and. ipol == 4 ) i37h(isat) = i_chan 

    if ( abs(zcwn - cwn_50) < cwn_range .and. (ipol == 3 .or. lpol) ) i50v(isat) = i_chan !50v unique to SSMIS F-16
    if ( abs(zcwn - cwn_50) < cwn_range .and. (ipol == 4 .or. lpol) ) i50h(isat) = i_chan 

    if ( abs(zcwn - cwn_91) < cwn_range_very_relaxed .and. ipol == 3 ) i91v(isat) = i_chan 
    if ( abs(zcwn - cwn_91) < cwn_range_very_relaxed .and. (ipol == 4 .or. lpol)) i91h(isat) = i_chan ! 85.5 or 91 ok here

    if ( abs(zcwn - cwn_150) < cwn_range_very_relaxed .and. (ipol == 4 .or. lpol)) i150h(isat) = i_chan ! Aim to hit 150 to 165.5
     
    !* Store channel wavenumber for use in IFS  
    if (i_chan <= kmaxchan) ff_cwn(isat,i_chan) = coef_rttov(isat) % coef % ff_cwn(i_chan)
    
  enddo

  !* Read RTTOV coef file for cloud/rain absorption/scattering

  call rttov_nullify_scattcoeffs(coef_scatt(isat))

      ioproc=1
  if (kmyproc == ioproc) then
    call rttov_read_scattcoeffs(errorstatus, opts_scatt, coef_rttov(isat), coef_scatt(isat))
  endif

  if (knproc > 0) call rttov_distribute(ioproc, errorstatus)

  THROWM(errorstatus /= errorstatus_success,'rttov_readscattcoeffs fatal error')

  if( knproc > 0) call rttov_distribute_scattcoeffs(ioproc, coef_scatt(isat))
      
      write (nulout,*) 'MWAVE_GET_RTCOEFF: Read scattering coefficients'
      
enddo

if (lhook) call dr_hook('MWAVE_GET_RTCOEFF',1,zhook_handle)
CATCH
if (lhook) call dr_hook('MWAVE_GET_RTCOEFF',1,zhook_handle)

end subroutine mwave_get_rtcoeff

