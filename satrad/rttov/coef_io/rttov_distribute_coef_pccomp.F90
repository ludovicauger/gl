SUBROUTINE rttov_distribute_coef_pccomp(ioproc, coef_pccomp)
! Description:
!   Distribute the PC coefficient structure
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
#include "throw.h"
  USE parkind1, ONLY : jpim, jprb
  USE rttov_types, ONLY : rttov_coef_pccomp
!INTF_OFF
  USE rttov_distribute_mod, ONLY: rttov_distribute, rttov_allocate_and_distribute
  USE yomhook, ONLY : LHOOK, DR_HOOK
!INTF_ON
  IMPLICIT NONE
  INTEGER(KIND=JPIM),      INTENT(IN)    :: ioproc
  TYPE(rttov_coef_pccomp), INTENT(INOUT) :: coef_pccomp
!INTF_END


  INTEGER(KIND=JPRB) :: n, err, m
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

  TRY

  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_COEF_PCCOMP', 0_jpim, ZHOOK_HANDLE)

  CALL rttov_distribute(ioproc, coef_pccomp%fmv_pc_comp_pc)
  CALL rttov_distribute(ioproc, coef_pccomp%fmv_pc_cld)
  CALL rttov_distribute(ioproc, coef_pccomp%fmv_pc_msets)
  CALL rttov_distribute(ioproc, coef_pccomp%fmv_pc_bands)
  CALL rttov_distribute(ioproc, coef_pccomp%fmv_pc_mnum)

  CALL rttov_distribute(ioproc, coef_pccomp%fmv_pc_mchn)
  CALL rttov_distribute(ioproc, coef_pccomp%fmv_pc_nchn)
  CALL rttov_distribute(ioproc, coef_pccomp%fmv_pc_nchn_noise)
  CALL rttov_distribute(ioproc, coef_pccomp%fmv_pc_nche)
  CALL rttov_distribute(ioproc, coef_pccomp%fmv_pc_gas)
  CALL rttov_distribute(ioproc, coef_pccomp%fmv_pc_nlev)

  CALL rttov_distribute(ioproc, coef_pccomp%lim_pc_prfl_pmin)
  CALL rttov_distribute(ioproc, coef_pccomp%lim_pc_prfl_pmax)
  CALL rttov_distribute(ioproc, coef_pccomp%lim_pc_prfl_tsmin)
  CALL rttov_distribute(ioproc, coef_pccomp%lim_pc_prfl_tsmax)
  CALL rttov_distribute(ioproc, coef_pccomp%lim_pc_prfl_skmin)
  CALL rttov_distribute(ioproc, coef_pccomp%lim_pc_prfl_skmax)
  CALL rttov_distribute(ioproc, coef_pccomp%lim_pc_prfl_wsmin)
  CALL rttov_distribute(ioproc, coef_pccomp%lim_pc_prfl_wsmax)

  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%emiss_chn)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%emiss_c1)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%emiss_c2)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%emiss_c3)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%emiss_c4)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%emiss_c5)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%emiss_c6)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%emiss_c7)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%emiss_c8)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%emiss_c9)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%ref_pc_prfl_p)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%ref_pc_prfl_mr)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%lim_pc_prfl_tmin)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%lim_pc_prfl_tmax)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%lim_pc_prfl_qmin)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%lim_pc_prfl_qmax)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%lim_pc_prfl_ozmin)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%lim_pc_prfl_ozmax)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%co2_pc_ref)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%n2o_pc_ref)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%co_pc_ref)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%ch4_pc_ref)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%noise_in)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%noise)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%ff_ori_chn_in)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%ff_cwn_in)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%ff_bco_in)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%ff_bcs_in)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%planck1_in)
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%planck2_in)

  IF (coef_pccomp%fmv_pc_bands>0) THEN
    ALLOCATE (coef_pccomp%pcreg(coef_pccomp%fmv_pc_bands, coef_pccomp%fmv_pc_msets), STAT = ERR)
    THROWM( ERR .NE. 0, "allocation of coef_pccomp %pcreg arrays")
  ELSE
    NULLIFY(coef_pccomp%pcreg)
  ENDIF

  DO m = 1, coef_pccomp%fmv_pc_bands
   DO n = 1, coef_pccomp%fmv_pc_msets
    CALL rttov_distribute(ioproc, coef_pccomp%pcreg(m, n)%fmv_pc_npred)
    CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%pcreg(m, n)%predictindex)
    CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%pcreg(m, n)%coefficients)
   ENDDO
  ENDDO


  IF (coef_pccomp%fmv_pc_mnum>0) THEN
    ALLOCATE (coef_pccomp%eigen(coef_pccomp%fmv_pc_mnum), STAT = ERR)
    THROWM( ERR .NE. 0, "allocation of coef_pccomp %eigen arrays")
  ELSE
    NULLIFY(coef_pccomp%eigen)
  ENDIF
   
  DO n = 1, coef_pccomp%fmv_pc_mnum
  CALL rttov_allocate_and_distribute(ioproc, coef_pccomp%eigen(n)%eigenvectors)
  ENDDO

  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_COEF_PCCOMP', 1_jpim, ZHOOK_HANDLE)
  CATCH
  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_COEF_PCCOMP', 1_jpim, ZHOOK_HANDLE)

END SUBROUTINE 


 
