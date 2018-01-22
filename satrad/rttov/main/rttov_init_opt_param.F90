! Description:
!> @file
!!   Initialise auxiliary arrays in the user optical parameter structure for
!!   aerosols or clouds.
!
!> @brief
!!   Initialise auxiliary arrays in the user optical parameter structure for
!!   aerosols or clouds.
!!
!! @details
!!   This subroutine must be called before calling RTTOV when running
!!   solar scattering simulations with explicit input optical properties.
!!   It must be called for the input aerosol and/or cloud optical parameter
!!   structures separately.
!!
!!   It precalculates some data used for interpolating the phase functions.
!!
!!   If you are making multiple calls to RTTOV this subroutine only needs
!!   to be called again if the angle grid on which the phase functions are
!!   specified changes.
!!
!! @param[out]    err            status on exit
!! @param[in]     opts           RTTOV options structure
!! @param[in,out] opt_param      optical property structure
!
! Copyright:
!    This software was developed within the context of
!    the EUMETSAT Satellite Application Facility on
!    Numerical Weather Prediction (NWP SAF), under the
!    Cooperation Agreement dated 25 November 1998, between
!    EUMETSAT and the Met Office, UK, by one or more partners
!    within the NWP SAF. The partners in the NWP SAF are
!    the Met Office, ECMWF, KNMI and MeteoFrance.
!
!    Copyright 2016, EUMETSAT, All Rights Reserved.
!
SUBROUTINE rttov_init_opt_param(err, opts, opt_param)

!INTF_OFF
#include "throw.h"
!INTF_ON
  USE rttov_types, ONLY : rttov_options, rttov_opt_param
  USE parkind1, ONLY : jpim
!INTF_OFF
  USE rttov_const, ONLY : errorstatus_fatal
!INTF_ON
  IMPLICIT NONE
  INTEGER(KIND=jpim),    INTENT(INOUT) :: err
  TYPE(rttov_options),   INTENT(IN)    :: opts
  TYPE(rttov_opt_param), INTENT(INOUT) :: opt_param
!INTF_END

#include "rttov_errorreport.intfb.h"
#include "rttov_alloc_phfn_int.intfb.h"
  TRY

  IF (opts%rt_ir%addsolar) THEN

    IF (.NOT. ASSOCIATED(opt_param%phangle)) THEN
      err = errorstatus_fatal
      THROWM(err.NE.0, "opt_param%phangle must be allocated: call rttov_alloc_opt_param first")
    ENDIF

    IF (ASSOCIATED(opt_param%phasefn_int%cosphangle)) DEALLOCATE(opt_param%phasefn_int%cosphangle, STAT = err)
    THROWM(err.NE.0, "deallocation of aux phase array cosphangle")
    IF (ASSOCIATED(opt_param%phasefn_int%iphangle)) DEALLOCATE(opt_param%phasefn_int%iphangle, STAT = err)
    THROWM(err.NE.0, "deallocation of aux phase array iphangle")

    CALL rttov_alloc_phfn_int(err, opt_param%phangle, opt_param%phasefn_int, 1_jpim)
    THROW(err.NE.0)

  ENDIF

  CATCH
END SUBROUTINE rttov_init_opt_param
