! Description:
!> @file
!!   Runs RTTOV Jacobian (K) model
!
!> @brief
!!   Runs RTTOV Jacobian (K) model
!!
!! @details
!!   Given an input profile, calculates the Jacobian of the direct
!!   model with the outputs being the derivatives of the channel
!!   radiances or BTs with respect to each profile variable.
!!
!!   All K variables should be initialised to zero before calling.
!!   An input radiance or BT perturbation should be specified. This is
!!   usually 1.0: the value linearly scales the corresponding output
!!   Jacobians.
!!
!!   The input perturbations should then be written to the radiance_k
!!   structure. If opts\%rt_all\%switchrad is false the perturbations are
!!   in radiance in radiance_k%total, otherwise they are in BT in
!!   radiance_k\%bt. For visible/near-IR channels (at wavelengths less
!!   than 3 microns) the input perturbations are always in
!!   radiance_k\%total.
!!
!!   The output Jacobians are contained in profiles_k.
!!
!!   For PC-RTTOV the input perturbations are specified in pccomp_k instead.
!!   If opts\%rt_ir\%addpc\%addradrec is false the perturbations are in PC
!!   scores in pccomp_k\%pcscores. Otherwise they are in
!!   pccomp_k\%total_pccomp or pccomp_k\%bt_pccomp according to the
!!   setting of opts\%rt_all\%switchrad (false/true respectively).
!!
!!   For PC-RTTOV profiles_k contains the Jacobians of the PC predictor
!!   channels. The Jacobians of PC scores wrt profile variables are in
!!   profiles_k_pc while the Jacobians of reconstructed radiances or BTs
!!   are contained in profiles_k_rec.
!!
!! @param[out]    errorstatus     status on exit
!! @param[in]     chanprof        specifies channels and profiles to simulate
!! @param[in]     opts            options to configure the simulations
!! @param[in]     profiles        input atmospheric profiles and surface variables
!! @param[in,out] profiles_k      output Jacobians wrt atmospheric profile and surface variables
!! @param[in]     coefs           coefficients structure for instrument to simulate
!! @param[in,out] transmission    output transmittances
!! @param[in,out] transmission_k  input perturbations wrt transmittances (usually zero)
!! @param[in,out] radiance        output radiances and corresponding BTs and BRFs
!! @param[in,out] radiance_k      input perturbations wrt radiances or BTs
!! @param[in]     calcemis        flags for internal RTTOV surface emissivity calculation, optional
!! @param[in,out] emissivity      input/output surface emissivities, optional
!! @param[in,out] emissivity_k    output Jacobians wrt surface emissivities, optional
!! @param[in]     calcrefl        flags for internal RTTOV surface BRDF calculation, optional
!! @param[in,out] reflectance     input/output surface BRDFs, input cloud top BRDF for simple cloud, optional
!! @param[in,out] reflectance_k   output Jacobians wrt surface BRDFs, optional
!! @param[in]     aer_opt_param   input aerosol optical parameters, optional
!! @param[in]     cld_opt_param   input cloud optical parameters, optional
!! @param[in,out] traj            RTTOV direct internal state, can be initialised outside RTTOV, optional
!! @param[in,out] traj_k          RTTOV K internal state, can be initialised outside RTTOV, optional
!! @param[in,out] pccomp          output PC scores and radiances from PC-RTTOV, optional
!! @param[in,out] pccomp_k        input gradient in PC scores, radiances or BTs for PC-RTTOV, optional
!! @param[in,out] profiles_k_pc   output PC score Jacobians wrt atmospheric profile and surface variables, optional
!! @param[in,out] profiles_k_rec  output reconstructed radiance/BT Jacobians wrt atmospheric profile and surface
!!                                  variables, optional
!! @param[in]     channels_rec    list of channels for which to calculate reconstructed radiances, optional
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
!    Copyright 2015, EUMETSAT, All Rights Reserved.
!
SUBROUTINE rttov_k( &
              errorstatus,      &
              chanprof,         &
              opts,             &
              profiles,         &
              profiles_k,       &
              coefs,            &
              transmission,     &
              transmission_k,   &
              radiance,         &
              radiance_k,       &
              calcemis,         &
              emissivity,       &
              emissivity_k,     &
              calcrefl,         &
              reflectance,      &
              reflectance_k,    &
              aer_opt_param,    &
              cld_opt_param,    &
              traj,             &
              traj_k,           &
              pccomp,           &
              pccomp_k,         &
              profiles_k_pc,    &
              profiles_k_rec,   &
              channels_rec)
!INTF_OFF
#include "throw.h"
!INTF_ON
  USE rttov_types, ONLY :  &
         rttov_options,      &
         rttov_coefs,        &
         rttov_pccomp,       &
         rttov_transmission, &
         rttov_profile,      &
         rttov_radiance,     &
         rttov_chanprof,     &
         rttov_emissivity,   &
         rttov_reflectance,  &
         rttov_opt_param,    &
         rttov_traj
  USE parkind1, ONLY : jpim, jplm
!INTF_OFF
  USE parkind1, ONLY : jprb
  USE rttov_const, ONLY :  &
         sensor_id_mw, &
         sensor_id_po, &
         sensor_id_hi, &
         vis_scatt_dom,&
         ir_scatt_dom
  USE yomhook, ONLY : LHOOK, DR_HOOK
  USE rttov_types, ONLY : &
         rttov_traj_sta,  &
         rttov_traj_dyn
  USE rttov_interface_mod, ONLY : rttov_interface_out
!INTF_ON
  IMPLICIT NONE

  INTEGER(KIND=jpim),       INTENT(OUT)                     :: errorstatus
  TYPE(rttov_profile),      INTENT(IN)                      :: profiles(:)
  TYPE(rttov_chanprof),     INTENT(IN)                      :: chanprof(:)
  TYPE(rttov_options),      INTENT(IN)                      :: opts
  TYPE(rttov_profile),      INTENT(INOUT)                   :: profiles_k(SIZE(chanprof))
  TYPE(rttov_coefs),        INTENT(IN)   , TARGET           :: coefs
  TYPE(rttov_transmission), INTENT(INOUT)                   :: transmission
  TYPE(rttov_transmission), INTENT(INOUT)                   :: transmission_k
  TYPE(rttov_radiance),     INTENT(INOUT)                   :: radiance
  TYPE(rttov_radiance),     INTENT(INOUT)                   :: radiance_k
  LOGICAL(KIND=jplm),       INTENT(IN)   , OPTIONAL         :: calcemis(SIZE(chanprof))
  TYPE(rttov_emissivity),   INTENT(INOUT), OPTIONAL         :: emissivity(SIZE(chanprof))
  TYPE(rttov_emissivity),   INTENT(INOUT), OPTIONAL         :: emissivity_k(SIZE(chanprof))
  LOGICAL(KIND=jplm),       INTENT(IN)   , OPTIONAL         :: calcrefl(SIZE(chanprof))
  TYPE(rttov_reflectance),  INTENT(INOUT), OPTIONAL         :: reflectance(SIZE(chanprof))
  TYPE(rttov_reflectance),  INTENT(INOUT), OPTIONAL         :: reflectance_k(SIZE(chanprof))
  TYPE(rttov_opt_param),    INTENT(IN)   , OPTIONAL         :: aer_opt_param
  TYPE(rttov_opt_param),    INTENT(IN)   , OPTIONAL         :: cld_opt_param
  TYPE(rttov_traj),         INTENT(INOUT), OPTIONAL, TARGET :: traj, traj_k        ! Target is needed here
  TYPE(rttov_pccomp),       INTENT(INOUT), OPTIONAL         :: pccomp
  TYPE(rttov_pccomp),       INTENT(INOUT), OPTIONAL         :: pccomp_k
  TYPE(rttov_profile),      INTENT(INOUT), OPTIONAL         :: profiles_k_pc(:)
  TYPE(rttov_profile),      INTENT(INOUT), OPTIONAL         :: profiles_k_rec(:)
  INTEGER(KIND=jpim),       INTENT(IN)   , OPTIONAL         :: channels_rec(:)
!INTF_END
#include "rttov_errorreport.intfb.h"
#include "rttov_convert_profile_units_k.intfb.h"
#include "rttov_apply_reg_limits_k.intfb.h"
#include "rttov_setgeometry_k.intfb.h"
#include "rttov_calcemis_ir_k.intfb.h"
#include "rttov_calcsurfrefl_k.intfb.h"
#include "rttov_profaux_k.intfb.h"
#include "rttov_setpredictors_7_k.intfb.h"
#include "rttov_setpredictors_8_k.intfb.h"
#include "rttov_setpredictors_9_k.intfb.h"
#include "rttov_opdep_k.intfb.h"
#include "rttov_opdep_9_k.intfb.h"
#include "rttov_transmit_k.intfb.h"
#include "rttov_transmit_9_solar_k.intfb.h"
#include "rttov_calcemis_mw_k.intfb.h"
#include "rttov_integrate_k.intfb.h"
#include "rttov_intavg_prof_k.intfb.h"
#include "rttov_intavg_chan_k.intfb.h"
#include "rttov_refsun_k.intfb.h"
#include "rttov_init_prof.intfb.h"
#include "rttov_init_prof_internal.intfb.h"
#include "rttov_init_predictor.intfb.h"
#include "rttov_init_raytracing.intfb.h"
#include "rttov_check_traj.intfb.h"
#include "rttov_cldstr_k.intfb.h"
#include "rttov_opdpscattir_k.intfb.h"
#include "rttov_fresnel_k.intfb.h"
#include "rttov_mult_profiles_k.intfb.h"
#include "rttov_pcscores_k.intfb.h"
#include "rttov_pcscores_rec_k.intfb.h"
#include "rttov_reconstruct_k.intfb.h"
#include "rttov_calcbt_pc_ad.intfb.h"
#include "rttov_add_raytracing.intfb.h"
#include "rttov_add_aux_prof.intfb.h"
#include "rttov_add_prof.intfb.h"
#include "rttov_init_rad.intfb.h"
#include "rttov_init_sunglint.intfb.h"
#include "rttov_init_ircld.intfb.h"
#include "rttov_init_opdp_path.intfb.h"
#include "rttov_add_opdp_path.intfb.h"
#include "rttov_init_aux_prof.intfb.h"
#include "rttov_init_auxrad_stream.intfb.h"
#include "rttov_init_trans_scatt_ir.intfb.h"
#include "rttov_init_transmission_aux.intfb.h"
#include "rttov_alloc_traj_dyn.intfb.h"
#include "rttov_alloc_traj_sta.intfb.h"
#include "rttov_direct.intfb.h"
#include "rttov_nlte_bias_correction_k.intfb.h"
#include "rttov_calcbt_ad.intfb.h"
!#include "rttov_calcsatrefl_ad.intfb.h"
#include "rttov_dom_setup_profile_k.intfb.h"
#include "rttov_dom_k.intfb.h"

  INTEGER(KIND=jpim) :: nlevels
  LOGICAL(KIND=jplm) :: addcosmic

  TYPE(rttov_traj_dyn) :: traj0_dyn
  TYPE(rttov_traj_sta) :: traj0_sta
  TYPE(rttov_traj_dyn) :: traj0_k_dyn

  LOGICAL(KIND=jplm)   :: ltraj_k_dyn_dealloc

  TYPE(rttov_traj), TARGET  :: traj1
  TYPE(rttov_traj), POINTER :: traj0
  TYPE(rttov_traj), TARGET  :: traj1_k
  TYPE(rttov_traj), POINTER :: traj0_k

  TYPE(rttov_options) :: opts_coef
  INTEGER(KIND=jpim) :: npcscores
  INTEGER(KIND=jpim) :: nprofiles
  INTEGER(KIND=jpim) :: nchanprof
  INTEGER(KIND=jpim) :: nchannels_rec
  REAL(KIND=jprb), ALLOCATABLE :: total_k_pc (:,:,:), pcscores_k(:,:,:)
  INTEGER(KIND=jpim)  :: err
  REAL   (KIND=jprb)  :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------
  TRY
  IF (LHOOK) CALL DR_HOOK('RTTOV_K', 0_jpim, ZHOOK_HANDLE)

  IF (opts%htfrtc_opts%htfrtc) THEN
    IF (PRESENT(channels_rec)) THEN
      IF (opts%htfrtc_opts%reconstruct) THEN 
        CALL rttov_interface_out(err, opts, profiles, pccomp, &
          profiles_k_rec = profiles_k_rec, channels_rec = channels_rec)
      ELSE
        CALL rttov_interface_out(err, opts, profiles, pccomp, &
          profiles_k_pc = profiles_k_pc, channels_rec = channels_rec)
      ENDIF
    ELSE
      IF (opts%htfrtc_opts%reconstruct) THEN 
        CALL rttov_interface_out(err, opts, profiles, pccomp, &
          profiles_k_rec = profiles_k_rec)
      ELSE
        CALL rttov_interface_out(err, opts, profiles, pccomp, &
          profiles_k_pc = profiles_k_pc)
      ENDIF
    ENDIF
    errorstatus = err
    THROWM(err.ne.0, "Error in HTFRTC module")
    ! Since HTFRTC isn't RTTOV, skip to the end of RTTOV direct and leave
    GOTO 998
  ENDIF

!-------------
! Initialize
!-------------
  nprofiles                 = SIZE(profiles)
  nchanprof                 = SIZE(chanprof)
  nlevels                   = profiles(1)%nlevels
  opts_coef                 = opts
  opts_coef%rt_ir%addclouds = .FALSE.
  opts_coef%rt_ir%addaerosl = .FALSE.
  errorstatus               = errorstatus_success

  ltraj_k_dyn_dealloc = .FALSE.
  traj0_dyn%from_tladk = .TRUE.

  IF (opts%rt_ir%pc%addpc) THEN
    npcscores = SIZE(pccomp%pcscores)
    IF (npcscores / nprofiles > coefs%coef_pccomp%fmv_pc_mnum) THEN
      err = errorstatus_fatal
      THROWM(err.ne.0, "npcscores is larger than maximum allowed by PC coefficient file")
    ENDIF
  ENDIF

  NULLIFY (traj0)
  NULLIFY (traj0_k)

  CALL rttov_check_traj( &
          err,               &
          nprofiles,         &
          nchanprof,         &
          opts,              &
          nlevels,           &
          coefs,             &
          1_jpim,            &
          traj0 = traj0,     &
          traj0_k = traj0_k, &
          traj1 = traj1,     &
          traj1_k = traj1_k, &
          traj2 = traj,      &
          traj2_k = traj_k)
  THROWM( err .NE. 0 , "rttov_check_traj fatal error")

!-----------------------------------------------------------------------
! Call direct model
!-----------------------------------------------------------------------
  CALL rttov_direct( &
              err,                           &
              chanprof,                      &
              opts,                          &
              profiles,                      &
              coefs,                         &
              transmission,                  &
              radiance,                      &
              calcemis      = calcemis,      &
              emissivity    = emissivity,    &
              calcrefl      = calcrefl,      &
              reflectance   = reflectance,   &
              aer_opt_param = aer_opt_param, &
              cld_opt_param = cld_opt_param, &
              traj          = traj0,         &
              traj_dyn      = traj0_dyn,     &
              traj_sta      = traj0_sta,     &
              pccomp        = pccomp,        &
              channels_rec  = channels_rec)
  THROW(err.ne.0)

  IF (traj0_sta%dothermal .AND. .NOT. PRESENT(emissivity_k)) THEN
    err = errorstatus_fatal
    THROWM(err.ne.0, "emissivity_k parameter required")
  END IF
  IF (traj0_sta%dosolar .AND. .NOT. PRESENT(reflectance_k)) THEN
    err = errorstatus_fatal
    THROWM(err.ne.0, "reflectance_k parameter required")
  END IF

  CALL rttov_alloc_traj_dyn(err, traj0_k_dyn, opts, nchanprof, profiles(1)%nlayers, &
                            traj0_dyn%nstreams, traj0_sta%dom_nstreams, &
                            traj0_sta%thermal, traj0_sta%solar, 1_jpim, traj0_dyn)
  THROW(err.ne.0)
  ltraj_k_dyn_dealloc = .TRUE.

!----------------
! K matrix
!----------------

!---------------------------------------------
! Initialize K variables
!---------------------------------------------

  CALL rttov_init_opdp_path(opts, traj0_k%opdp_path)
  CALL rttov_init_opdp_path(opts, traj0_k%opdp_path_coef)

  CALL rttov_init_ircld(traj0_k%ircld)
  IF (opts%rt_ir%addaerosl .OR. opts%rt_ir%addclouds) THEN
    CALL rttov_init_trans_scatt_ir(traj0_k%transmission_scatt_ir)
    CALL rttov_init_trans_scatt_ir(traj0_k_dyn%transmission_scatt_ir_dyn)
  ENDIF

  CALL rttov_init_auxrad_stream (traj0_k_dyn%auxrad_stream)
  CALL rttov_init_transmission_aux (opts, traj0_k_dyn%transmission_aux)

  CALL rttov_init_prof(traj0_k%profiles_coef)
  CALL rttov_init_prof_internal(traj0_k%profiles_int)

  CALL rttov_init_raytracing(traj0_sta%dosolar, traj0_k%raytracing)
  CALL rttov_init_raytracing(traj0_sta%dosolar, traj0_k%raytracing_coef)

  CALL rttov_init_aux_prof(traj0_k%aux_prof)
  CALL rttov_init_aux_prof(traj0_k%aux_prof_coef)

  traj0_k%diffuse_refl(:) = 0._jprb
  IF (traj0_sta%dosolar) THEN
    traj0_k%fresnrefl(:) = 0._jprb
    CALL rttov_init_sunglint(traj0_k%sunglint)
  ENDIF

  traj0_k%auxrad%surfair(:) = 0._jprb
  traj0_k%auxrad%skin(:)    = 0._jprb
  traj0_k%auxrad%air(:,:)   = 0._jprb

  ! Copy units from direct model profile (not strictly essential for K code)
  profiles_k(:)%gas_units = profiles(1)%gas_units
  profiles_k(:)%mmr_cldaer = profiles(1)%mmr_cldaer

!--------------------------------------------------
! Set up radiance/BT inputs
!--------------------------------------------------
  IF (opts%rt_ir%pc%addpc) THEN

    CALL rttov_init_rad(radiance_k)
    radiance_k%total = 1._jprb

  ELSE

    ! Not PC-RTTOV
    IF (opts%rt_all%switchrad) THEN
      IF (traj0_sta%dothermal) &
        CALL rttov_calcbt_ad(chanprof, coefs%coef, traj0_sta%thermal, radiance, radiance_k)
!       Input K perturbation is always in radiance for pure-solar channels, never in reflectance
!       IF (traj0_sta%dosolar) &
!         CALL rttov_calcsatrefl_ad(chanprof, profiles, traj0_sta%solar_spec_esd, &
!                                   traj0_sta%thermal, traj0_sta%solar, radiance_k)
    ELSE
      radiance_k%clear(:) = 0._jprb
    ENDIF

  ENDIF

!---------------------------------------------------------
! Do NLTE bias correction for hyperspectral instruments
!---------------------------------------------------------
  IF (coefs%coef%nltecoef) THEN
    IF (opts%rt_ir%do_nlte_correction .AND. coefs%coef%id_sensor == sensor_id_hi) THEN
      CALL rttov_nlte_bias_correction_k(coefs%coef, profiles, profiles_k, chanprof, radiance_k)
    ENDIF
  ENDIF

!---------------------------------------------------------
! Integrate the radiative transfer equation - user levs
!---------------------------------------------------------
  IF (traj0_sta%dothermal .AND. (opts%rt_ir%addclouds .OR. opts%rt_ir%addaerosl) .AND. &
      opts%rt_ir%ir_scatt_model == ir_scatt_dom) THEN
    CALL rttov_dom_k(                                     &
          err,                                            &
          chanprof,                                       &
          .FALSE._jplm,                                   &  ! FALSE => thermal source term
          traj0_sta%thermal,                              &
          traj0_sta%dom_nstreams,                         &
          profiles,                                       &
          traj0_dyn%profiles_dom_thermal,                 &
          traj0_k_dyn%profiles_dom_thermal,               &
          MAXVAL(traj0_dyn%profiles_dom_thermal%nlayers), &
          traj0%auxrad,                                   &
          traj0_k%auxrad,                                 &
          traj0%transmission_scatt_ir,                    &
          traj0_k%transmission_scatt_ir,                  &
          traj0_dyn%transmission_scatt_ir_dyn,            &
          traj0_k_dyn%transmission_scatt_ir_dyn,          &
          emissivity,                                     &
          emissivity_k,                                   &
          reflectance,                                    &
          reflectance_k,                                  &
          traj0%diffuse_refl,                             &
          traj0_k%diffuse_refl,                           &
          traj0_sta%solar_spec_esd,                       &
          traj0%raytracing,                               &
          traj0%ircld,                                    &
          traj0_k%ircld,                                  &
          radiance_k,                                     &
          traj0_dyn%dom_state_thermal)
    THROW(err.NE.0)

    CALL rttov_dom_setup_profile_k(               &
          err,                                    &
          opts,                                   &
          coefs%coef,                             &
          chanprof,                               &
          .FALSE._jplm,                           &  ! FALSE => thermal source term
          traj0_sta%thermal,                      &
          profiles(1)%nlayers,                    &
          traj0%aux_prof,                         &
          traj0_k%aux_prof,                       &
          traj0%opdp_path%atm_level,              &
          traj0_k%opdp_path%atm_level,            &
          traj0_sta%angles,                       &
          traj0%ircld,                            &
          traj0%transmission_scatt_ir,            &
          traj0_k%transmission_scatt_ir,          &
          traj0_dyn%profiles_dom_thermal,         &
          traj0_k_dyn%profiles_dom_thermal)
    THROW(err.NE.0)
  ENDIF

  IF (traj0_sta%dosolar .AND. (opts%rt_ir%addclouds .OR. opts%rt_ir%addaerosl) .AND. &
      opts%rt_ir%vis_scatt_model == vis_scatt_dom) THEN
    CALL rttov_dom_k(                                   &
          err,                                          &
          chanprof,                                     &
          .TRUE._jplm,                                  &  ! TRUE => solar source term
          traj0_sta%solar,                              &
          traj0_sta%dom_nstreams,                       &
          profiles,                                     &
          traj0_dyn%profiles_dom_solar,                 &
          traj0_k_dyn%profiles_dom_solar,               &
          MAXVAL(traj0_dyn%profiles_dom_solar%nlayers), &
          traj0%auxrad,                                 &
          traj0_k%auxrad,                               &
          traj0%transmission_scatt_ir,                  &
          traj0_k%transmission_scatt_ir,                &
          traj0_dyn%transmission_scatt_ir_dyn,          &
          traj0_k_dyn%transmission_scatt_ir_dyn,        &
          emissivity,                                   &
          emissivity_k,                                 &
          reflectance,                                  &
          reflectance_k,                                &
          traj0%diffuse_refl,                           &
          traj0_k%diffuse_refl,                         &
          traj0_sta%solar_spec_esd,                     &
          traj0%raytracing,                             &
          traj0%ircld,                                  &
          traj0_k%ircld,                                &
          radiance_k,                                   &
          traj0_dyn%dom_state_solar)
    THROW(err.NE.0)

    CALL rttov_dom_setup_profile_k(               &
          err,                                    &
          opts,                                   &
          coefs%coef,                             &
          chanprof,                               &
          .TRUE._jplm,                            &  ! TRUE => solar source term
          traj0_sta%solar,                        &
          profiles(1)%nlayers,                    &
          traj0%aux_prof,                         &
          traj0_k%aux_prof,                       &
          traj0%opdp_path%sun_level_path2,        &
          traj0_k%opdp_path%sun_level_path2,      &
          traj0_sta%angles,                       &
          traj0%ircld,                            &
          traj0%transmission_scatt_ir,            &
          traj0_k%transmission_scatt_ir,          &
          traj0_dyn%profiles_dom_solar,           &
          traj0_k_dyn%profiles_dom_solar)
    THROW(err.NE.0)
  ENDIF

  addcosmic = (coefs%coef%id_sensor == sensor_id_mw .OR. coefs%coef%id_sensor == sensor_id_po)
  CALL rttov_integrate_k( &
          addcosmic,                                &
          opts,                                     &
          traj0_dyn%nstreams,                       &
          chanprof,                                 &
          emissivity,                               &
          emissivity_k,                             &
          reflectance,                              &
          reflectance_k,                            &
          traj0_sta%refl_norm,                      &
          traj0%diffuse_refl,                       &
          traj0_k%diffuse_refl,                     &
          traj0_sta%do_lambertian,                  &
          traj0_sta%thermal,                        &
          traj0_sta%dothermal,                      &
          traj0_sta%solar,                          &
          traj0_sta%dosolar,                        &
          traj0_sta%solar_spec_esd,                 &
          traj0_dyn%transmission_aux,               &
          traj0_k_dyn%transmission_aux,             &
          traj0%transmission_scatt_ir,              &
          traj0_k%transmission_scatt_ir,            &
          profiles,                                 &
          profiles_k,                               &
          traj0%profiles_int,                       &
          traj0_k%profiles_int,                     &
          traj0%aux_prof,                           &
          traj0_k%aux_prof,                         &
          coefs%coef,                               &
          traj0%raytracing,                         &
          traj0_k%raytracing,                       &
          traj0%ircld,                              &
          traj0_k%ircld,                            &
          radiance,                                 &
          traj0%auxrad,                             &
          traj0_k%auxrad,                           &
          traj0_dyn%auxrad_stream,                  &
          traj0_k_dyn%auxrad_stream,                &
          radiance_k)


!-------------------------------------------------------
! Calculate surface reflectance
!-------------------------------------------------------
  IF (traj0_sta%dosolar) THEN

    CALL rttov_calcsurfrefl_k( &
            coefs%coef,             &
            profiles,               &
            traj0%sunglint,         &
            traj0_k%sunglint,       &
            traj0%fresnrefl,        &
            traj0_k%fresnrefl,      &
            traj0_sta%solar,        &
            chanprof,               &
            traj0_sta%refl_norm,    &
            calcrefl,               &
            emissivity_k,           &
            reflectance_k%refl_out, &
            traj0_k%diffuse_refl)

    IF (ANY(calcrefl)) THEN
      CALL rttov_fresnel_k( &
              chanprof,          &
              calcrefl,          &
              profiles,          &
              traj0_sta%solar,   &
              coefs%coef,        &
              traj0%sunglint,    &
              traj0_k%sunglint,  &
              traj0_k%fresnrefl)

      CALL rttov_refsun_k( &
              chanprof,           &
              traj0_sta%solar,    &
              calcrefl,           &
              profiles,           &
              profiles_k,         &
              coefs%coef,         &
              traj0%aux_prof,     &
              traj0%sunglint,     &
              traj0_k%sunglint,   &
              traj0%raytracing,   &
              traj0_k%raytracing)
    ENDIF

    reflectance_k%refl_in = reflectance_k%refl_in + reflectance_k%refl_out

  ENDIF


!-------------------------------------------------
! Calculate surface emissivity
!-------------------------------------------------
  IF (traj0_sta%dothermal) THEN

    IF (ANY(calcemis)) THEN
      ! Calculate surface emissivity and traj0%diffuse_refl for selected channels

      IF (coefs%coef%id_sensor == sensor_id_mw .OR. coefs%coef%id_sensor == sensor_id_po) THEN
        CALL rttov_calcemis_mw_k( &
                opts,                           &
                profiles,                       &
                profiles_k,                     &
                traj0_sta%angles,               &
                coefs%coef,                     &
                chanprof,                       &
                traj0_dyn%transmission_aux,     &
                traj0_k_dyn%transmission_aux,   &
                calcemis,                       &
                emissivity_k%emis_out,          &
                traj0_k%diffuse_refl)
      ELSE
        WHERE (calcemis)
          emissivity_k(:)%emis_out = emissivity_k(:)%emis_out - traj0_k%diffuse_refl(:)
        ENDWHERE
        CALL rttov_calcemis_ir_k( &
                err,               &
                opts,              &
                chanprof,          &
                profiles,          &
                profiles_k,        &
                coefs,             &
                traj0_sta%thermal, &
                calcemis,          &
                emissivity_k%emis_out)
        THROWM(err .NE. 0, "calcemis_ir_k")
      ENDIF

    ENDIF

    WHERE (.NOT. calcemis)
      emissivity_k%emis_out = emissivity_k%emis_out - traj0_k%diffuse_refl
    ENDWHERE

    emissivity_k%emis_in = emissivity_k%emis_in + emissivity_k%emis_out

  ENDIF


!----------------------------------------
! Calculate transmittances - user levs
!----------------------------------------
  IF (traj0_sta%dosolar) THEN
    CALL rttov_transmit_9_solar_k( &
            opts,                                     &
            profiles(1)%nlayers,                      &
            chanprof,                                 &
            traj0_sta%solar,                          &
            traj0%aux_prof,                           &
            traj0_k%aux_prof,                         &
            coefs%coef,                               &
            traj0%raytracing,                         &
            traj0_k%raytracing,                       &
            traj0%ircld,                              &
            traj0_k%opdp_path,                        &
            traj0_sta%solar_path2,                    &
            traj0_sta%solar_path1,                    &
            transmission_k,                           &
            traj0_dyn%transmission_aux,               &
            traj0_k_dyn%transmission_aux,             &
            traj0%transmission_scatt_ir,              &
            traj0_k%transmission_scatt_ir,            &
            traj0_dyn%transmission_scatt_ir_dyn,      &
            traj0_k_dyn%transmission_scatt_ir_dyn)
  ENDIF

  IF (traj0_sta%dothermal) THEN
    CALL rttov_transmit_k( &
            opts,                                       &
            traj0_sta%do_lambertian,                    &
            profiles(1)%nlayers,                        &
            chanprof,                                   &
            traj0_sta%thermal,                          &
            traj0%aux_prof,                             &
            traj0_k%aux_prof,                           &
            coefs%coef,                                 &
            traj0%ircld,                                &
            traj0_sta%angles,                           &
            traj0_k%opdp_path%atm_level,                &
            traj0_sta%thermal_path1%od_level,           &
            transmission_k%tau_levels,                  &
            transmission_k%tau_total,                   &
            traj0_dyn%transmission_aux%thermal_path1,   &
            traj0_k_dyn%transmission_aux%thermal_path1, &
            traj0_k%transmission_scatt_ir,              &
            traj0_dyn%transmission_scatt_ir_dyn,        &
            traj0_k_dyn%transmission_scatt_ir_dyn,      &
            traj0_sta%thermal_path1%tau_ref,            &
            traj0_sta%thermal_path1%tau_ref_surf,       &
            traj0_sta%thermal_path1%tau_surf,           &
            traj0_sta%thermal_path1%tau_level)
  ENDIF


!----------------------------------------------------------------------------
! Calculate optical depths of aerosols and/or clouds - user levs
!----------------------------------------------------------------------------
  IF (opts%rt_ir%addaerosl .OR. opts%rt_ir%addclouds) THEN
    CALL rttov_opdpscattir_k( &
            profiles(1)%nlayers,                    &
            chanprof,                               &
            opts,                                   &
            traj0_sta%dom_nstreams,                 &
            traj0%aux_prof,                         &
            traj0_k%aux_prof,                       &
            traj0%ircld,                            &
            profiles,                               &
            profiles_k,                             &
            traj0%profiles_int,                     &
            traj0_k%profiles_int,                   &
            aer_opt_param,                          &
            cld_opt_param,                          &
            traj0_sta%dothermal,                    &
            traj0_sta%thermal,                      &
            traj0_sta%dosolar,                      &
            traj0_sta%solar,                        &
            coefs%coef,                             &
            coefs%coef_scatt_ir,                    &
            coefs%optp,                             &
            traj0%raytracing,                       &
            traj0_k%raytracing,                     &
            traj0%transmission_scatt_ir,            &
            traj0_k%transmission_scatt_ir,          &
            traj0_dyn%transmission_scatt_ir_dyn,    &
            traj0_k_dyn%transmission_scatt_ir_dyn)
  ENDIF


!--------------------------------------------------------------------
! If clouds are present,calculate the number of streams and
! the cloud distribution in each stream - user levs
!--------------------------------------------------------------------
  IF (opts%rt_ir%addclouds) THEN
    CALL rttov_cldstr_k( &
            opts%rt_ir,         &
            chanprof,           &
            profiles,           &
            profiles_k,         &
            traj0%profiles_int, &
            traj0%ircld,        &
            traj0_k%ircld)
  ENDIF


!--------------------------------------------------------------------------
! Interpolator second  call - optical depths from coef levs to user levs
!--------------------------------------------------------------------------
  IF (opts%interpolation%spacetop) THEN
    traj0_k%opdp_path%atm_level(1,:) = 0._jprb
    IF (opts%rt_ir%addsolar) THEN
      traj0_k%opdp_path%sun_level_path2(1,:) = 0._jprb
    ENDIF
  ENDIF

  IF (opts%interpolation%addinterp) THEN
    CALL rttov_intavg_chan_k( &
            opts,                           &
            traj0_sta%thermal,              &
            traj0_sta%solar,                &
            coefs%coef%nlevels,             &
            nlevels,                        &
            chanprof,                       &
            traj0%profiles_coef,            &
            profiles,                       &
            profiles_k,                     &
            traj0%opdp_path_coef,           &
            traj0_k%opdp_path_coef,         &
            traj0_k%opdp_path)
  ELSE
    CALL rttov_add_opdp_path(opts, traj0_k%opdp_path_coef, traj0_k%opdp_path_coef, traj0_k%opdp_path)
  ENDIF

!--------------------------------------------------------------------
! Predict atmospheric (emissive) and solar optical depths - coef levs
!--------------------------------------------------------------------

! DARFIX: TEST removing init stuff - only done for rttov7 predictors so far
  IF (coefs%coef%fmv_model_ver >= 8) &
    CALL rttov_init_predictor(opts%rt_ir%addsolar, traj0_k%predictors)

  IF (coefs%coef%fmv_model_ver == 9) THEN
    IF (traj0_sta%dosolar) THEN
      ! Calculate solar path2 optical depths for solar channels
      CALL rttov_opdep_9_k( &
              coefs%coef%nlayers,                     &
              chanprof,                               &
              traj0_sta%solar,                        &
              traj0%predictors%path2,                 &
              traj0_k%predictors%path2,               &
              coefs%coef,                             &
              coefs%coef%solar,                       &
              traj0_k%opdp_path_coef%sun_level_path2, &
              traj0_sta%solar_path2%opdp_ref_coef,    &
              thermal = .FALSE._jplm)
    ENDIF
    IF (traj0_sta%dothermal) THEN
      ! Calculate thermal path1 optical depths for thermal channels
      CALL rttov_opdep_9_k( &
              coefs%coef%nlayers,                    &
              chanprof,                              &
              traj0_sta%thermal,                     &
              traj0%predictors%path1,                &
              traj0_k%predictors%path1,              &
              coefs%coef,                            &
              coefs%coef%thermal,                    &
              traj0_k%opdp_path_coef%atm_level,      &
              traj0_sta%thermal_path1%opdp_ref_coef, &
              thermal = .TRUE._jplm)
    ENDIF
  ELSE
    CALL rttov_opdep_k( &
            coefs%coef%nlayers,          &
            chanprof,                    &
            traj0%predictors,            &
            traj0%predictors%path1,      &
            traj0_k%predictors%path1,    &
            traj0%aux_prof_coef,         &
            traj0_k%aux_prof_coef,       &
            coefs%coef,                  &
            coefs%coef%thermal,          &
            traj0_k%opdp_path_coef,      &
            traj0_sta%thermal_path1%opdp_ref_coef)
  ENDIF


!---------------------------------------------------
! Calculate predictors - coef levs
!---------------------------------------------------
  IF (coefs%coef%fmv_model_ver == 7) THEN
    CALL rttov_setpredictors_7_k( &
            opts,                     &
            chanprof,                 &
            traj0%profiles_coef,      &
            traj0_k%profiles_coef,    &
            traj0_sta%angles_coef,    &
            coefs%coef,               &
            traj0%aux_prof_coef,      &
            traj0_k%aux_prof_coef,    &
            traj0%predictors%path1,   &
            traj0_k%predictors%path1, &
            traj0%raytracing_coef,    &
            traj0_k%raytracing_coef)
  ELSE IF (coefs%coef%fmv_model_ver == 8) THEN
    CALL rttov_setpredictors_8_k( &
            opts,                     &
            coefs%coef%nlayers,       &
            traj0_sta%angles_coef,    &
            chanprof,                 &
            traj0%profiles_coef,      &
            traj0_k%profiles_coef,    &
            coefs%coef,               &
            traj0%aux_prof_coef,      &
            traj0%predictors%path1,   &
            traj0_k%predictors%path1, &
            traj0%raytracing_coef,    &
            traj0_k%raytracing_coef)
  ELSE IF (coefs%coef%fmv_model_ver == 9) THEN
    IF (traj0_sta%dosolar) THEN
      CALL rttov_setpredictors_9_k(            &
              opts,                            &
              chanprof,                        &
              coefs%coef%nlayers,              &
              traj0%profiles_coef,             &
              traj0_k%profiles_coef,           &
              traj0%raytracing_coef%patheff,   &
              traj0_k%raytracing_coef%patheff, &
              coefs%coef_pccomp,               &
              coefs%coef,                      &
              traj0%aux_prof_coef,             &
              traj0%predictors%path2,          &
              traj0_k%predictors%path2)
    ENDIF
    IF (traj0_sta%dothermal) THEN
      CALL rttov_setpredictors_9_k(            &
              opts,                            &
              chanprof,                        &
              coefs%coef%nlayers,              &
              traj0%profiles_coef,             &
              traj0_k%profiles_coef,           &
              traj0%raytracing_coef%pathsat,   &
              traj0_k%raytracing_coef%pathsat, &
              coefs%coef_pccomp,               &
              coefs%coef,                      &
              traj0%aux_prof_coef,             &
              traj0%predictors%path1,          &
              traj0_k%predictors%path1)
    ENDIF
  ENDIF


!------------------------------------------------------------------------
! Set up common geometric variables for the RT integration
!------------------------------------------------------------------------
  ! On user levs
  IF (opts%interpolation%addinterp) THEN
    CALL rttov_setgeometry_k( &
        opts,                     &
        traj0_sta%dosolar,        &
        traj0_sta%plane_parallel, &
        chanprof,                 &
        profiles,                 &
        profiles_k,               &
        traj0%aux_prof,           &
        coefs%coef,               &
        traj0_sta%angles,         &
        traj0%raytracing,         &
        traj0_k%raytracing,       &
        traj0%profiles_int,       &
        traj0_k%profiles_int)
  ELSE
    CALL rttov_add_raytracing(traj0_sta%dosolar, traj0_k%raytracing_coef, &
                              traj0_k%raytracing_coef, traj0_k%raytracing)
  ENDIF

  ! On coef levs
  CALL rttov_setgeometry_k( &
          opts,                     &
          traj0_sta%dosolar,        &
          traj0_sta%plane_parallel, &
          chanprof,                 &
          traj0%profiles_coef,      &
          traj0_k%profiles_coef,    &
          traj0%aux_prof_coef,      &
          coefs%coef,               &
          traj0_sta%angles_coef,    &
          traj0%raytracing_coef,    &
          traj0_k%raytracing_coef,  &
          traj0%profiles_coef,      &
          traj0_k%profiles_coef,    &
          .TRUE._jplm)  ! do_pmc_calc on coef levels


!------------------------------------------------------------------------
! Determine cloud top, surface levels, ice cloud parameters
!------------------------------------------------------------------------
  ! On user levs
  IF (opts%interpolation%addinterp .OR. opts%rt_ir%addclouds .OR. opts%rt_ir%addaerosl) THEN
    CALL rttov_profaux_k( &
        opts,                 &
        chanprof,             &
        profiles,             &
        profiles_k,           &
        traj0%profiles_int,   &
        traj0_k%profiles_int, &
        coefs%coef,           &
        traj0%aux_prof,       &
        traj0_k%aux_prof)
  ELSE
    CALL rttov_add_aux_prof(traj0_k%aux_prof_coef, traj0_k%aux_prof_coef, traj0_k%aux_prof)
  ENDIF

  ! On coef levs
  CALL rttov_profaux_k( &
          opts_coef,             &
          chanprof,              &
          traj0%profiles_coef,   &
          traj0_k%profiles_coef, &
          traj0%profiles_coef,   &
          traj0_k%profiles_coef, &
          coefs%coef,            &
          traj0%aux_prof_coef,   &
          traj0_k%aux_prof_coef)


!------------------------------------------------------------------
! Check input data is within suitable physical limits - coef levs
!------------------------------------------------------------------
  IF (opts%config%apply_reg_limits .OR. opts%interpolation%addinterp) THEN
    CALL rttov_apply_reg_limits_k( &
            opts,                         &
            chanprof,                     &
            profiles,                     &
            traj0_sta%profiles_coef_ref,  &
            traj0_k%profiles_coef,        &
            coefs%coef,                   &
            coefs%coef_pccomp)
  ENDIF


!-----------------------------------------------------------------------
! Interpolator first call - input profiles from user levs to coef levs
!-----------------------------------------------------------------------
  IF (opts%interpolation%addinterp) THEN
    CALL rttov_intavg_prof_k( &
            opts,                           &
            chanprof,                       &
            nlevels,                        &
            coefs%coef%nlevels,             &
            profiles,                       &
            profiles_k,                     &
            traj0%profiles_int,             &
            traj0_k%profiles_int,           &
            traj0%profiles_coef,            &
            traj0_k%profiles_coef,          &
            coefs%coef,                     &
            coefs%coef_pccomp)
  ELSE
    ! If interpolator is off copy profile variables
    CALL rttov_add_prof( &
            profiles_k,             &
            profiles_k,             &
            traj0_k%profiles_coef,  &
            larray = .TRUE._jplm,   &
            lscalar = .FALSE._jplm, &
            profiles_gas = traj0_k%profiles_int)
  ENDIF

  ! Copy non-interpolated variables (e.g. surface parameters)
  CALL rttov_add_prof( &
          profiles_k,            &
          profiles_k,            &
          traj0_k%profiles_coef, &
          larray = .FALSE._jplm, &
          lscalar = .TRUE._jplm, &
          profiles_gas = traj0_k%profiles_int)


!-----------------------------------------------------------------------
! Convert input profiles to units used internally
!-----------------------------------------------------------------------
  CALL rttov_convert_profile_units_k(  &
      opts,                            &
      chanprof,                        &
      coefs,                           &
      profiles,                        &
      profiles_k,                      &
      traj0%profiles_int,              &
      traj0_k%profiles_int)


!-----------------------------------------------------------------------
! For PC-RTTOV complete the K calculation
!-----------------------------------------------------------------------
  IF (opts%rt_ir%pc%addpc) THEN
    npcscores     = SIZE(traj0_sta%chanprof_pc)

    IF (opts%rt_ir%pc%addradrec) THEN
      nchannels_rec = SIZE(traj0_sta%chanprof_in)

      ALLOCATE ( &
        pcscores_k(npcscores / nprofiles, nchannels_rec / nprofiles, nprofiles),&
        total_k_pc(nchanprof / nprofiles, nchannels_rec / nprofiles, nprofiles),&
        STAT = err)
      THROWM( err .NE. 0 , "allocation pc k arrays")

      IF (opts%rt_all%switchrad) THEN
        CALL rttov_calcbt_pc_ad( &
            traj0_sta%chanprof_in,       &
            coefs%coef_pccomp,           &
            pccomp,                      &
            pccomp_k)
      ENDIF

      CALL rttov_reconstruct_k( &
          opts,                        &
          traj0_sta%chanprof_in,       &
          traj0_sta%chanprof_pc,       &
          pccomp_k,                    &
          pcscores_k,                  &
          coefs%coef_pccomp)

      CALL rttov_pcscores_rec_k(       &
          opts,                        &
          chanprof,                    &
          pcscores_k,                  &
          coefs%coef_pccomp,           &
          total_k_pc)

! DAR: Don't need to initialise profiles if they're being overwritten immediately
!     CALL rttov_init_prof(profiles_k_rec)
      CALL rttov_mult_profiles_k(profiles_k_rec, profiles_k, total_k_pc, opts)

      ! Copy units from direct model profile (not strictly essential for K code)
      profiles_k_rec(:)%gas_units = profiles(1)%gas_units
      profiles_k_rec(:)%mmr_cldaer = profiles(1)%mmr_cldaer

      DEALLOCATE (pcscores_k, total_k_pc, STAT = err)
      THROWM( err .NE. 0 , "deallocation pc k arrays")

    ELSE
      ALLOCATE ( &
        total_k_pc(nchanprof / nprofiles, npcscores / nprofiles, nprofiles), &
        STAT = err)
      THROWM( err .NE. 0 , "allocation pc k arrays")

      CALL rttov_pcscores_k( &
              opts,                        &
              chanprof,                    &
              traj0_sta%chanprof_pc,       &
              pccomp_k,                    &
              coefs%coef_pccomp,           &
              total_k_pc)

! DAR: Don't need to initialise profiles if they're being overwritten immediately
!     CALL rttov_init_prof(profiles_k_pc)
      CALL rttov_mult_profiles_k(profiles_k_pc, profiles_k, total_k_pc, opts)

      ! Copy units from direct model profile (not strictly essential for K code)
      profiles_k_pc(:)%gas_units = profiles(1)%gas_units
      profiles_k_pc(:)%mmr_cldaer = profiles(1)%mmr_cldaer

      DEALLOCATE (total_k_pc, STAT = err)
      THROWM( err .NE. 0 , "deallocation pc k arrays")

    ENDIF
  ENDIF


!---------------------
! Deallocate memory
!---------------------
  CALL cleanup()

998 CONTINUE   ! from HTFRTC

  IF (LHOOK) CALL DR_HOOK('RTTOV_K', 1_jpim, ZHOOK_HANDLE)
  CATCH_C
  errorstatus = err
  IF (LHOOK) CALL DR_HOOK('RTTOV_K', 1_jpim, ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE cleanup()
    INTEGER(KIND=jpim) :: error

    IF (opts%htfrtc_opts%htfrtc) RETURN

    IF (ltraj_k_dyn_dealloc) THEN
      CALL rttov_alloc_traj_dyn(error, traj0_k_dyn, opts, nchanprof, profiles(1)%nlayers, &
                                traj0_dyn%nstreams, traj0_sta%dom_nstreams, &
                                traj0_sta%thermal, traj0_sta%solar, 0_jpim, traj0_dyn)
    ENDIF

    IF (traj0_dyn%nstreams >= 0) THEN
      CALL rttov_alloc_traj_dyn(error, traj0_dyn, opts, nchanprof, profiles(1)%nlayers, &
                                traj0_dyn%nstreams, traj0_sta%dom_nstreams, &
                                traj0_sta%thermal, traj0_sta%solar, 0_jpim)
    ENDIF

    IF (ASSOCIATED(traj0_sta%thermal)) THEN
      CALL rttov_alloc_traj_sta(error, traj0_sta, opts, coefs%coef, nlevels, nchanprof, nprofiles, &
                                0_jpim, npcscores, channels_rec)
    ENDIF

    IF (ASSOCIATED(traj0)) THEN
      CALL rttov_check_traj( &
              error,             &
              nprofiles,         &
              nchanprof,         &
              opts,              &
              nlevels,           &
              coefs,             &
              0_jpim,            &
              traj0 = traj0,     &
              traj0_k = traj0_k, &
              traj1 = traj1,     &
              traj1_k = traj1_k, &
              traj2 = traj,      &
              traj2_k = traj_k)
    ENDIF
  END SUBROUTINE cleanup

END SUBROUTINE rttov_k
