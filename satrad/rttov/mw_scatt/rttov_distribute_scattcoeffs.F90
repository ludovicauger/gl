SUBROUTINE rttov_distribute_scattcoeffs(ioproc, coef_scatt)
! Description:
!   Distribute the RTTOV_SCATT coefficient structure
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
!INTF_OFF
  USE rttov_distribute_mod, ONLY: rttov_distribute, rttov_allocate_and_distribute
  USE yomhook, ONLY : LHOOK, DR_HOOK
!INTF_ON
  IMPLICIT NONE
  INTEGER(KIND=JPIM),     INTENT(IN)    :: ioproc
  TYPE(rttov_scatt_coef), INTENT(INOUT) :: coef_scatt
!INTF_END

  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_SCATTCOEFFS', 0_jpim, ZHOOK_HANDLE)

  CALL rttov_distribute(ioproc, coef_scatt%nhydro)
  CALL rttov_distribute(ioproc, coef_scatt%mtype)
  CALL rttov_distribute(ioproc, coef_scatt%mfreqm)
  CALL rttov_distribute(ioproc, coef_scatt%mtemp)
  CALL rttov_distribute(ioproc, coef_scatt%mwc)
  CALL rttov_distribute(ioproc, coef_scatt%offset_temp_rain)
  CALL rttov_distribute(ioproc, coef_scatt%offset_temp_sp)
  CALL rttov_distribute(ioproc, coef_scatt%offset_temp_liq)
  CALL rttov_distribute(ioproc, coef_scatt%offset_temp_ice)
  CALL rttov_distribute(ioproc, coef_scatt%offset_temp_totalice)
  CALL rttov_distribute(ioproc, coef_scatt%offset_water)
  CALL rttov_distribute(ioproc, coef_scatt%scale_water)
  CALL rttov_distribute(ioproc, coef_scatt%from_scale_water)
  CALL rttov_distribute(ioproc, coef_scatt%conv_rain)
  CALL rttov_distribute(ioproc, coef_scatt%conv_sp)
  CALL rttov_distribute(ioproc, coef_scatt%conv_liq)
  CALL rttov_distribute(ioproc, coef_scatt%conv_ice)
  CALL rttov_distribute(ioproc, coef_scatt%conv_totalice)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt%mie_freq)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt%ext)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt%ssa)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt%asp)

  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_SCATTCOEFFS', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_distribute_scattcoeffs
