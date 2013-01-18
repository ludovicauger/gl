SUBROUTINE rttov_nullify_scattcoeffs(coef_scatt)
! Description:
!   Nullify the RTTOV_SCATT coefficient structure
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
!    Copyright 2011, EUMETSAT, All Rights Reserved.
!
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
! 2011/01 Code cleaning Tomas Wilhelmsson
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
  USE parkind1, ONLY : jpim, jprb
  USE rttov_types, ONLY : rttov_scatt_coef
  IMPLICIT NONE
  TYPE(rttov_scatt_coef), INTENT(INOUT) :: coef_scatt
!INTF_END

  coef_scatt%nhydro               = 0_JPIM
  coef_scatt%mtype                = 0_JPIM
  coef_scatt%mfreqm               = 0_JPIM
  coef_scatt%mtemp                = 0_JPIM
  coef_scatt%mwc                  = 0_JPIM
  coef_scatt%offset_temp_rain     = 0._JPRB
  coef_scatt%offset_temp_sp       = 0._JPRB
  coef_scatt%offset_temp_liq      = 0._JPRB
  coef_scatt%offset_temp_ice      = 0._JPRB
  coef_scatt%offset_temp_totalice = 0._JPRB
  coef_scatt%offset_water         = 0._JPRB
  coef_scatt%scale_water          = 0._JPRB
  coef_scatt%from_scale_water     = 0._JPRB
  coef_scatt%conv_rain            = (/0._JPRB, 0._JPRB/)
  coef_scatt%conv_sp              = (/0._JPRB, 0._JPRB/)
  coef_scatt%conv_liq             = (/0._JPRB, 0._JPRB/)
  coef_scatt%conv_ice             = (/0._JPRB, 0._JPRB/)
  coef_scatt%conv_totalice        = (/0._JPRB, 0._JPRB/)
  NULLIFY (coef_scatt%mie_freq)
  NULLIFY (coef_scatt%ext)
  NULLIFY (coef_scatt%ssa)
  NULLIFY (coef_scatt%asp)
END SUBROUTINE rttov_nullify_scattcoeffs
