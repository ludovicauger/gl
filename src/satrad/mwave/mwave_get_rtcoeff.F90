subroutine mwave_get_rtcoeff (knproc, kmyproc, kerror, kfile_id, &
 & knsat, sat_series, sat_id, sat_sensor)      
      
!**** Read scattering coefficients required for RTTOVSCATT
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Check files
!     2. Read files

!     MWAVE_GETRT_COEFF is called from RTSETUP

!     Modifications:
!
!     Alan Geer      14-Apr-2008    Extension to multiple sensors
!
!* MODULES
use parkind1   , only: jpim, jprb 
use yomhook    , only: lhook,   dr_hook
      
use yomlun     , only: nulout, nulerr
use mwave_const, only: coef_rttov, coef_scatt
      
use rttov_const, only: errorstatus_fatal    ,&
                           & errorstatus_success  ,&
                           & default_err_unit
use rttov_types, only: rttov_coef_scatt_ir  ,&
                           & rttov_optpar_ir    
                       
implicit none                       
      
!* RTTOV/RTTOVSCATT 
integer (kind=jpim), intent ( in) :: kmyproc
integer (kind=jpim), intent ( in) :: knproc
integer (kind=jpim), intent ( in) :: kfile_id
integer (kind=jpim), intent (out) :: kerror
integer (kind=jpim), intent ( in) :: knsat   ! number of sensors for which rttov coefficients are desired.
integer (kind=jpim), intent ( in), dimension (knsat) :: sat_series  ! array of RTTOV satellite series numbers (NOAA=1, DMSP=2,...)
integer (kind=jpim), intent ( in), dimension (knsat) :: sat_id      ! array of RTTOV satellite id numbers (F-8, F-10, F-11, etc)
integer (kind=jpim), intent ( in), dimension (knsat) :: sat_sensor  ! array of RTTOV sensor id numbers (SSMI=6, SSMIS=10, ...) 

integer (kind=jpim) :: Err_Unit                                             ! Logical error unit (<0 for default)
integer (kind=jpim) :: verbosity_level                                      ! (< 0 for default)            
integer (kind=jpim) :: i_coef, errorstatus, ioproc, isat
                   
real (kind=jprb) :: zhook_handle
Integer(Kind=jpim) :: instrument(3)  ! (platform, sat_id, inst) numbers

logical :: aerosol, cloudy_ir

type( rttov_coef_scatt_ir)  :: coef_scatt_ir  ! Not required here but needed for rttov_readcoefs 
type( rttov_optpar_ir)      :: optp
      
!* INTERFACES
#include "rttov_errorhandling.h"
#include "rttov_readcoeffs.h"
#include "rttov_initcoeffs.h"
#include "rttov_readscattcoeffs.h"

if (lhook) call dr_hook('MWAVE_GET_RTCOEFF',0,zhook_handle)

aerosol = .false.
cloudy_ir = .false.

!* Initialise RTTOV error management with default value for the error unit number and fatal error message output
Err_unit        = -1
verbosity_level =  1
kerror          =  0
errorstatus     = errorstatus_success
   
call rttov_errorhandling (Err_unit, verbosity_level)
         
!* Allocate RTTOV coefficient storage
allocate( coef_rttov(knsat) )
allocate( coef_scatt(knsat) )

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

