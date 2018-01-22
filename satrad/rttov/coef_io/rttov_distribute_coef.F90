SUBROUTINE rttov_distribute_coef(ioproc, coef)
! Description:
!   Distribute the coefficient structure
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
! 2013/01 RTTOV-11 updates
! 2017/02 RTTOV-12.1 updates Cristina Lupu & Tomas Wilhelmsson
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".

#include "throw.h"

  USE parkind1, ONLY : jpim, jprb
  USE rttov_types, ONLY : rttov_coef
  USE rttov_fast_coef_utils_mod, ONLY: set_pointers

!INTF_OFF
  USE rttov_distribute_mod, ONLY: rttov_distribute, rttov_allocate_and_distribute
  USE yomhook, ONLY : LHOOK, DR_HOOK
  USE MPL_MODULE, ONLY : MPL_MYRANK
!INTF_ON
  IMPLICIT NONE
  INTEGER(KIND=JPIM), INTENT(IN)    :: ioproc
  TYPE(rttov_coef),   INTENT(INOUT) :: coef
 
!INTF_END

  REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  INTEGER(KIND=JPRB) :: ERR
  INTEGER(KIND=JPIM) :: i,j

  TRY

  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_COEF', 0_jpim, ZHOOK_HANDLE)

  CALL rttov_distribute(ioproc, coef%id_platform)
  CALL rttov_distribute(ioproc, coef%id_sat)
  CALL rttov_distribute(ioproc, coef%id_inst)
  CALL rttov_distribute(ioproc, coef%id_sensor)
  CALL rttov_distribute(ioproc, coef%id_comp_lvl)
  CALL rttov_distribute(ioproc, coef%id_comp_pc)
  CALL rttov_distribute(ioproc, coef%id_creation_date)
  CALL rttov_distribute(ioproc, coef%line_by_line)
  CALL rttov_distribute(ioproc, coef%readme_srf)
  CALL rttov_distribute(ioproc, coef%id_creation)
  CALL rttov_distribute(ioproc, coef%id_Common_name)  
  CALL rttov_distribute(ioproc, coef%fmv_model_def)
  CALL rttov_distribute(ioproc, coef%fmv_model_ver)
  CALL rttov_distribute(ioproc, coef%inczeeman)
  CALL rttov_distribute(ioproc, coef%fc_planck_c1)
  CALL rttov_distribute(ioproc, coef%fc_planck_c2)
  CALL rttov_distribute(ioproc, coef%fc_sat_height)
  CALL rttov_distribute(ioproc, coef%fmv_chn)
  CALL rttov_distribute(ioproc, coef%fmv_gas)
  CALL rttov_distribute(ioproc, coef%nmixed)
  CALL rttov_distribute(ioproc, coef%nwater)
  CALL rttov_distribute(ioproc, coef%nozone)
  CALL rttov_distribute(ioproc, coef%nwvcont)
  CALL rttov_distribute(ioproc, coef%nco2)
  CALL rttov_distribute(ioproc, coef%nn2o)
  CALL rttov_distribute(ioproc, coef%nco)
  CALL rttov_distribute(ioproc, coef%nch4)
  CALL rttov_distribute(ioproc, coef%nso2)
  CALL rttov_distribute(ioproc, coef%nlevels)
  CALL rttov_distribute(ioproc, coef%nlayers)
  CALL rttov_distribute(ioproc, coef%ncmixed)
  CALL rttov_distribute(ioproc, coef%ncwater)
  CALL rttov_distribute(ioproc, coef%ncozone)
  CALL rttov_distribute(ioproc, coef%ncwvcont)
  CALL rttov_distribute(ioproc, coef%ncco2)
  CALL rttov_distribute(ioproc, coef%ncn2o)
  CALL rttov_distribute(ioproc, coef%ncco)
  CALL rttov_distribute(ioproc, coef%ncch4)
  CALL rttov_distribute(ioproc, coef%ncso2)
  CALL rttov_distribute(ioproc, coef%ws_nomega)  
  CALL rttov_distribute(ioproc, coef%ssirem_ver)
  CALL rttov_distribute(ioproc, coef%iremis_version)
  CALL rttov_distribute(ioproc, coef%iremis_angle0)
  CALL rttov_distribute(ioproc, coef%iremis_tskin0)
  CALL rttov_distribute(ioproc, coef%iremis_ncoef)
  CALL rttov_distribute(ioproc, coef%ratoe)
  CALL rttov_distribute(ioproc, coef%mwcldtop)
  CALL rttov_distribute(ioproc, coef%nltecoef)
  CALL rttov_distribute(ioproc, coef%solarcoef)
  CALL rttov_distribute(ioproc, coef%pmc_shift)
  CALL rttov_distribute(ioproc, coef%pmc_lengthcell)  
  CALL rttov_distribute(ioproc, coef%pmc_tempcell)     
  CALL rttov_distribute(ioproc, coef%pmc_betaplus1)    
  CALL rttov_distribute(ioproc, coef%pmc_nlay)         
  CALL rttov_distribute(ioproc, coef%pmc_nvar) 
  CALL rttov_distribute(ioproc, coef%fmv_ori_nchn) 
  CALL rttov_allocate_and_distribute(ioproc, coef%fmv_gas_id)
  CALL rttov_allocate_and_distribute(ioproc, coef%fmv_gas_pos)
  CALL rttov_allocate_and_distribute(ioproc, coef%fmv_var)
  CALL rttov_allocate_and_distribute(ioproc, coef%fmv_coe)
  CALL rttov_allocate_and_distribute(ioproc, coef%fmv_lvl)
  CALL rttov_allocate_and_distribute(ioproc, coef%ff_ori_chn)
  CALL rttov_allocate_and_distribute(ioproc, coef%ff_val_chn)
  CALL rttov_allocate_and_distribute(ioproc, coef%ff_cwn)
  CALL rttov_allocate_and_distribute(ioproc, coef%ff_bco)
  CALL rttov_allocate_and_distribute(ioproc, coef%ff_bcs)
  CALL rttov_allocate_and_distribute(ioproc, coef%ff_gam)
  CALL rttov_allocate_and_distribute(ioproc, coef%tt_val_chn)
  CALL rttov_allocate_and_distribute(ioproc, coef%tt_a0)
  CALL rttov_allocate_and_distribute(ioproc, coef%tt_a1)
  CALL rttov_allocate_and_distribute(ioproc, coef%pw_val_chn)
  CALL rttov_allocate_and_distribute(ioproc, coef%ss_val_chn)
  CALL rttov_allocate_and_distribute(ioproc, coef%ss_solar_spectrum)
  CALL rttov_allocate_and_distribute(ioproc, coef%refl_visnir_ow)
  CALL rttov_allocate_and_distribute(ioproc, coef%refl_visnir_fw)
  CALL rttov_allocate_and_distribute(ioproc, coef%woc_waopc_ow)
  CALL rttov_allocate_and_distribute(ioproc, coef%woc_waopc_fw)
  CALL rttov_allocate_and_distribute(ioproc, coef%ws_npoint)
  CALL rttov_allocate_and_distribute(ioproc, coef%ws_k_omega)
  CALL rttov_allocate_and_distribute(ioproc, coef%fastem_polar)
  CALL rttov_allocate_and_distribute(ioproc, coef%ssirem_a0)
  CALL rttov_allocate_and_distribute(ioproc, coef%ssirem_a1)
  CALL rttov_allocate_and_distribute(ioproc, coef%ssirem_a2)
  CALL rttov_allocate_and_distribute(ioproc, coef%ssirem_xzn1)
  CALL rttov_allocate_and_distribute(ioproc, coef%ssirem_xzn2)
  CALL rttov_allocate_and_distribute(ioproc, coef%iremis_coef)  
  CALL rttov_allocate_and_distribute(ioproc, coef%ref_prfl_p)
  CALL rttov_allocate_and_distribute(ioproc, coef%ref_prfl_t)
  CALL rttov_allocate_and_distribute(ioproc, coef%ref_prfl_mr)
  CALL rttov_allocate_and_distribute(ioproc, coef%bkg_prfl_mr)
  CALL rttov_allocate_and_distribute(ioproc, coef%lim_prfl_p)
  CALL rttov_allocate_and_distribute(ioproc, coef%env_prfl_tmax)
  CALL rttov_allocate_and_distribute(ioproc, coef%env_prfl_tmin)
  CALL rttov_allocate_and_distribute(ioproc, coef%env_prfl_gmax)
  CALL rttov_allocate_and_distribute(ioproc, coef%env_prfl_gmin)
  CALL rttov_allocate_and_distribute(ioproc, coef%lim_prfl_tmax)
  CALL rttov_allocate_and_distribute(ioproc, coef%lim_prfl_tmin)
  CALL rttov_allocate_and_distribute(ioproc, coef%lim_prfl_gmax)
  CALL rttov_allocate_and_distribute(ioproc, coef%lim_prfl_gmin)
  CALL rttov_allocate_and_distribute(ioproc, coef%planck1)
  CALL rttov_allocate_and_distribute(ioproc, coef%planck2)
  CALL rttov_allocate_and_distribute(ioproc, coef%frequency_ghz)
  CALL rttov_allocate_and_distribute(ioproc, coef%dp)
  CALL rttov_allocate_and_distribute(ioproc, coef%dpp)
  CALL rttov_allocate_and_distribute(ioproc, coef%tstar)
  CALL rttov_allocate_and_distribute(ioproc, coef%to3star)
  CALL rttov_allocate_and_distribute(ioproc, coef%wstar)
  CALL rttov_allocate_and_distribute(ioproc, coef%ostar)
  CALL rttov_allocate_and_distribute(ioproc, coef%co2star)
  CALL rttov_allocate_and_distribute(ioproc, coef%n2ostar)
  CALL rttov_allocate_and_distribute(ioproc, coef%costar)
  CALL rttov_allocate_and_distribute(ioproc, coef%ch4star)
  CALL rttov_allocate_and_distribute(ioproc, coef%so2star)
  CALL rttov_allocate_and_distribute(ioproc, coef%pmc_pnominal)
  CALL rttov_allocate_and_distribute(ioproc, coef%pmc_coef)
  CALL rttov_allocate_and_distribute(ioproc, coef%pmc_ppmc)

 
  IF (MPL_MYRANK() /= ioproc) THEN
    ALLOCATE (coef%thermal(coef%fmv_chn), STAT = ERR)
    THROWM(ERR.NE.0, "allocation of thermal fast coefs")
    ALLOCATE (coef%solar(coef%fmv_chn), STAT = ERR)
    THROWM(ERR.NE.0, "allocation of solar fast coefs")

    DO i = 1, coef%fmv_chn
      ALLOCATE (coef%thermal(i)%gasarray(coef%fmv_gas), STAT = ERR)
      THROWM(ERR.NE.0, "allocation of thermal gasarray")
      ALLOCATE (coef%solar(i)%gasarray(coef%fmv_gas), STAT = ERR)
      THROWM(ERR.NE.0, "allocation of solar gasarray")
    ENDDO
  ENDIF

  DO i = 1, coef%fmv_chn
    DO j = 1, coef%fmv_gas
      CALL rttov_allocate_and_distribute(ioproc, coef%thermal(i)%gasarray(j)%coef)
      CALL rttov_allocate_and_distribute(ioproc, coef%solar(i)%gasarray(j)%coef)
    ENDDO
  ENDDO

  IF (MPL_MYRANK() /= ioproc) THEN
    DO i = 1, coef%fmv_chn
      DO j = 1, coef%fmv_gas
        CALL set_pointers(coef%thermal(i), j, coef%fmv_gas_id(j))
        CALL set_pointers(coef%solar(i), j, coef%fmv_gas_id(j))
      ENDDO
    ENDDO
  ENDIF

  IF (MPL_MYRANK() /= ioproc) THEN
    ALLOCATE (coef%nlte_coef, STAT = ERR)
    THROWM( ERR .NE. 0, "allocation of coef %nlte_coef arrays")
    NULLIFY (coef%nlte_coef%coef)
    NULLIFY (coef%nlte_coef%sol_zen_angle)
    NULLIFY (coef%nlte_coef%cos_sol)
    NULLIFY (coef%nlte_coef%sat_zen_angle)
    NULLIFY (coef%nlte_coef%sec_sat)
  ENDIF


  IF (coef%nltecoef)then
    CALL rttov_distribute(ioproc, coef%nlte_coef%ncoef)
    CALL rttov_distribute(ioproc, coef%nlte_coef%nsol)
    CALL rttov_distribute(ioproc, coef%nlte_coef%nsat)
    CALL rttov_distribute(ioproc, coef%nlte_coef%nchan)
    CALL rttov_distribute(ioproc, coef%nlte_coef%start_chan)
    CALL rttov_allocate_and_distribute(ioproc, coef%nlte_coef%coef)
    CALL rttov_allocate_and_distribute(ioproc, coef%nlte_coef%sol_zen_angle) 
    CALL rttov_allocate_and_distribute(ioproc, coef%nlte_coef%cos_sol)
    CALL rttov_allocate_and_distribute(ioproc, coef%nlte_coef%sat_zen_angle)
    CALL rttov_allocate_and_distribute(ioproc, coef%nlte_coef%sec_sat)
  ENDIF


  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_COEF', 1_jpim, ZHOOK_HANDLE)
   
  CATCH

  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_COEF', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE 


 






