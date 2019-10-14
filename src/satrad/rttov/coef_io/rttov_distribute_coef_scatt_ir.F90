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
! 2017/02 RTTOV-12.1 updates Cristina Lupu & Tomas Wilhelmsson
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

  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_aer_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_wcl_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_aer_pha_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_wcl_pha_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_pha_chn)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_aer_comp)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_wcl_comp)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_aer_maxnmom)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_wcl_maxnmom)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_maxnmom)
  CALL rttov_distribute(ioproc, coef_scatt_ir%aer_nphangle)
  CALL rttov_distribute(ioproc, coef_scatt_ir%wcl_nphangle)
  CALL rttov_distribute(ioproc, coef_scatt_ir%icl_nphangle)
  CALL rttov_distribute(ioproc, coef_scatt_ir%fmv_icl_ndeff)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_aer_comp_name)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_wcl_comp_name)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_aer_rh)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_wcl_rh)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_aer_rh_val)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_wcl_rh_val)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%fmv_icl_deff)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%aer_pha_chanlist)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%wcl_pha_chanlist)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%icl_pha_chanlist)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%aer_pha_index)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%wcl_pha_index)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%icl_pha_index)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%aer_phangle)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%wcl_phangle)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%icl_phangle)
  CALL rttov_distribute(ioproc, coef_scatt_ir%aer_phfn_int%zminphadiff)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%aer_phfn_int%iphangle)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%aer_phfn_int%cosphangle)
  CALL rttov_distribute(ioproc, coef_scatt_ir%wcl_phfn_int%zminphadiff)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%wcl_phfn_int%iphangle)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%wcl_phfn_int%cosphangle)
  CALL rttov_distribute(ioproc, coef_scatt_ir%icl_phfn_int%zminphadiff)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%icl_phfn_int%iphangle)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%icl_phfn_int%cosphangle)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%abs)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%sca)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%bpr)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%nmom)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%legcoef)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%pha)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%confac)
  CALL rttov_allocate_and_distribute(ioproc, coef_scatt_ir%aer_mmr2nd)
  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_COEF_SCATT_IR', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE 

