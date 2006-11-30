      subroutine onedvar_get_rtcoeff (knproc, kmyproc, kerror, kfile_id)      
      
!**** Read scattering coefficients required for RTTOVSCATT
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Check files
!     2. Read files

!     ONEDVAR_GET_RT_COEFF is called from RTSETUP

!     Modifications:
!
!* MODULES
      use parkind1     , only: jpim, jprb 
      use yomhook      , only: lhook,   dr_hook
      
      use yomlun       , only: nulout, nulerr
      use onedvar_const, only: instrument, coef_rttov, coef_scatt
      
      use rttov_const  , only: errorstatus_fatal    ,&
                             & errorstatus_success  ,&
                             & default_err_unit
      use rttov_types  , only: rttov_coef           ,&
                             & rttov_scatt_coef    
                       
      implicit none                       
      
!* RTTOV/RTTOVSCATT 
      integer (kind=jpim), intent ( in) :: kmyproc
      integer (kind=jpim), intent ( in) :: knproc
      integer (kind=jpim), intent ( in) :: kfile_id
      integer (kind=jpim), intent (out) :: kerror

      integer (kind=jpim) :: Err_Unit                                             ! Logical error unit (<0 for default)
      integer (kind=jpim) :: verbosity_level                                      ! (< 0 for default)            
      integer (kind=jpim) :: i_coef, errorstatus, ioproc
                   
      real (kind=jprb) :: zhook_handle
      
!* INTERFACES
#include "rttov_errorhandling.h"
#include "rttov_readcoeffs.h"
#include "rttov_initcoeffs.h"
#include "rttov_readscattcoeffs.h"

      if (lhook) call dr_hook('ONEDVAR_GET_RTCOEFF',0,zhook_handle)

!* Initialise RTTOV error management with default value for the error unit number and fatal error message output
      Err_unit        = -1
      verbosity_level =  1
      kerror          =  0
      errorstatus     = errorstatus_success
   
      call rttov_errorhandling (Err_unit, verbosity_level)
         
!* Read RTTOV coef file for gaseous absorption

      ioproc=1
      call rttov_readcoeffs (errorstatus, coef_rttov, instrument, &
                  & kmyproc, ioproc,&
                  &  file_id = kfile_id)
      call rttov_initcoeffs (errorstatus, coef_rttov, &
                  & knproc, kmyproc, ioproc)

      if (errorstatus /= errorstatus_success ) then
          kerror = errorstatus
          write (nulout,*) 'rttov_readcoeffs fatal error'
          stop
      endif

      if (any (coef_rttov%ff_val_chn (1:coef_rttov%fmv_chn) /= 1)) then 
          write (nulout,*) ' some requested channels have bad validity parameter'
          do i_coef = 1, coef_rttov%fmv_chn
             write (nulout,*) i_coef, coef_rttov % ff_val_chn (i_coef)
          end do
      endif
      
      write (nulout,*) 'ONEDVAR_GET_RTCOEFF: Read absorption coefficients'

!* Read RTTOV coef file for cloud/rain absorption/scattering
      ioproc=1
      call rttov_readscattcoeffs (errorstatus, coef_rttov, coef_scatt, &
       & kmyproc, knproc, ioproc, &
       &  file_id = kfile_id)

      if (errorstatus /= errorstatus_success ) then
          kerror = errorstatus
          write (nulout,*) 'rttov_readscattcoeffs fatal error'
          stop
      endif
      
      write (nulout,*) 'ONEDVAR_GET_RTCOEFF: Read scattering coefficients'
      
      if (lhook) call dr_hook('ONEDVAR_GET_RTCOEFF',1,zhook_handle)
      end subroutine onedvar_get_rtcoeff
