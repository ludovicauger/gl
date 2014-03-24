      subroutine onedvar_get_rtcoeff (knproc, kmyproc, kerror, kfile_id, &
                                      kact_nsat, sat_series, sat_id, sat_sensor)
      
!**** Read scattering coefficients required for RTTOVSCATT
!     1D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Check files
!     2. Read files

!     ONEDVAR_GET_RTCOEFF is called from ONEDVAR_SETUP

!     Modifications:
!     P. Bauer    02-Oct-2006  Extension to all sensors
!     C. O'Dell   25-Oct-2006  Finished extension to all sensors
!     A. Geer     21-Nov-2007  RTTOV9 compatible
!     C. Lupu     24-Jan-2013  RTTOV-11 (no more needed to call rttov_init_coefs)
!
!* MODULES
      use parkind1     , only: jpim, jprb 
      use yomhook      , only: lhook,   dr_hook
      
      use yomlun       , only: nulout, nulerr
   
      use rttov_const  , only: errorstatus_fatal    ,&
                             & errorstatus_success  ,&
                             & default_err_unit

      use rttov_types  , only: rttov_coef_scatt_ir, &
                             & rttov_optpar_ir,     &
                             & rttov_options    

      use rttov_distribute_mod, ONLY: rttov_distribute

      Use onedvar_variables, only: coef_rttov, coef_scatt  ! the coefficient arrays are stored here.
                        
#ifdef NECSX
use rttov_options_default_mod
#endif

                        
      implicit none                       
      
!* RTTOV/RTTOVSCATT 
      integer (kind=jpim), intent ( in) :: kmyproc
      integer (kind=jpim), intent ( in) :: knproc
      integer (kind=jpim), intent ( in) :: kfile_id
      integer (kind=jpim), intent ( in) :: kact_nsat   ! number of sensors for which rttov coefficients are desired.
       
      integer (kind=jpim), intent ( in), dimension (kact_nsat) :: sat_series  ! array of RTTOV satellite series numbers (NOAA=1, DMSP=2,...)
      integer (kind=jpim), intent ( in), dimension (kact_nsat) :: sat_id      ! array of RTTOV satellite id numbers (F-8, F-10, F-11, etc)
      integer (kind=jpim), intent ( in), dimension (kact_nsat) :: sat_sensor  ! array of RTTOV sensor id numbers (SSMI=6, SSMIS=10, ...) 
      integer (kind=jpim), intent (out) :: kerror

      integer (kind=jpim) :: Err_Unit                                             ! Logical error unit (<0 for default)
      integer (kind=jpim) :: verbosity_level                                      ! (< 0 for default)            
      integer (kind=jpim) :: isat, icoef, errorstatus, ioproc, instrument (3)
                   
      real (kind=jprb) :: zhook_handle
      
      type(rttov_options) :: opts

!* INTERFACES
#include "rttov_errorhandling.intfb.h"
#include "rttov_read_coefs.intfb.h"
#include "rttov_read_scattcoeffs.intfb.h"
#include "rttov_distribute_scattcoeffs.intfb.h"

      if (lhook) call dr_hook('ONEDVAR_GET_RTCOEFF',0,zhook_handle)

! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
      call rttov_options_default(opts)
#endif

!* Initialise RTTOV error management with default value for the error unit number and fatal error message output
      Err_unit        = -1
      verbosity_level = -1
      kerror          =  0
      errorstatus     = errorstatus_success
   
      call rttov_errorhandling (Err_unit)
         
!* Read RTTOV coef file for gaseous absorption
      
      do isat = 1, kact_nsat
          instrument (1) = sat_series (isat)
          instrument (2) = sat_id     (isat)
          instrument (3) = sat_sensor (isat)

          ioproc = 1

          opts % rt_ir % addaerosl = .false.
          opts % rt_ir % addclouds = .false.

          call rttov_read_coefs (errorstatus,      &
           &                    coef_rttov(isat),  &
           &                    opts,              &
           &                    instrument = instrument)


          if (errorstatus /= errorstatus_success ) then
            kerror = errorstatus
            write (nulout,*) 'rttov_readcoeffs fatal error', instrument
            if (lhook) call dr_hook('ONEDVAR_GET_RTCOEFF',1,zhook_handle)
            return
          endif

          if (any (coef_rttov(isat) % coef % ff_val_chn (1:coef_rttov(isat) % coef % fmv_chn) /= 1)) then 
          
!           This is a warning message that we would simply ignore because it does not
!           matter to 1DVAR if passively monitored channels have this flag. Therefore 
!           it should not be a warning message at all.

!           write (nulout,*) 'ONEDVAR_GET_RTCOEFF: some requested channels have bad validity parameter', instrument
!           do icoef = 1, coef_rttov (isat) % coef % fmv_chn
!             write (nulout,*) icoef, coef_rttov (isat) % coef % ff_val_chn (icoef)
!           end do

          endif

          !* Read RTTOV coef file for cloud/rain absorption/scattering
          ioproc = 1
          if (kmyproc == ioproc) then
            call rttov_read_scattcoeffs (errorstatus, coef_rttov (isat) % coef, coef_scatt (isat))
          endif

          if (errorstatus /= errorstatus_success ) then
            kerror = errorstatus
            write (nulout,*) 'rttov_read_scattcoeffs fatal error', instrument
            if (lhook) call dr_hook('ONEDVAR_GET_RTCOEFF',1,zhook_handle)
            return
          endif

          if (knproc > 0) call rttov_distribute(ioproc, errorstatus)
      
          if (errorstatus /= errorstatus_success ) then
            kerror = errorstatus
            write (nulout,*) 'rttov_distribute fatal error', instrument
            if (lhook) call dr_hook('ONEDVAR_GET_RTCOEFF',1,zhook_handle)
            return
          endif

          if( knproc > 0) call rttov_distribute_scattcoeffs(ioproc, coef_scatt (isat))
          if (errorstatus /= errorstatus_success ) then
            kerror = errorstatus
            write (nulout,*) 'rttov_distribute_scattcoeffs fatal error', instrument
            if (lhook) call dr_hook('ONEDVAR_GET_RTCOEFF',1,zhook_handle)
            return
          endif

      enddo      
      
      if (lhook) call dr_hook('ONEDVAR_GET_RTCOEFF',1,zhook_handle)
      end subroutine onedvar_get_rtcoeff
