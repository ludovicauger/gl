SUBROUTINE rttov_distribute_coef_scatt_ir(ioproc, coef_scatt_ir)
! Description:
!   Distribute the IR scattering coefficient structure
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
!    Copyright 2010, EUMETSAT, All Rights Reserved.
!
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
! 2011/01 Initial version Tomas Wilhelmsson
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
  USE parkind1, ONLY : jpim, jprb
  USE rttov_types, ONLY : rttov_coef_scatt_ir
!INTF_OFF
  USE rttov_distribute_mod, ONLY: rttov_distribute, rttov_allocate_and_distribute
  USE yomhook, ONLY : LHOOK, DR_HOOK
!INTF_ON
  IMPLICIT NONE
  INTEGER(KIND=JPIM),        INTENT(IN)    :: ioproc
  TYPE(rttov_coef_scatt_ir), INTENT(INOUT) :: coef_scatt_ir
!INTF_END

  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_COEF_SCATT_IR', 0_jpim, ZHOOK_HANDLE)

  CALL rttov_distribute(ioproc, coef_scatt_ir%dim)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_aer_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_wcl_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_aer_pha_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_wcl_pha_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_pha_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_aer_sun_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_wcl_sun_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_sun_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_aer_comp)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_wcl_comp)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_comp)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_ishp)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_aer_pha_ioff)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_wcl_pha_ioff)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_pha_ioff)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_aer_ph)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_wcl_ph)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_ph)
  CALL rttov_distribute(ioproc, coef_scatt_ir%icl_nabs)
  CALL rttov_distribute(ioproc, coef_scatt_ir%icl_nsca)
  CALL rttov_distribute(ioproc, coef_scatt_ir%icl_nbpr)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_aer_rh)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_wcl_rh)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_aer_rh_val)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_wcl_rh_val)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_wcl_ph_val_cos)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_wcl_ph_val_min)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%ifmv_wcl_ph_val)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_aer_ph_val)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_aer_ph_val_cos)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%ifmv_aer_ph_val)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_aer_ph_val_min)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_wcl_ph_val)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_icl_ph_val)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_icl_ph_val_cos)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_ph_val_min)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%ifmv_icl_ph_val)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_icl_dg)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%channels_solar)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%abs)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%sca)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%bpr)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%pha)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%confac)

  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_COEF_SCATT_IR', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE 
