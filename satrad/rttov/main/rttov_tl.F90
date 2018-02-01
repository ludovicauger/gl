! Description:
!> @file
!!   Runs RTTOV tangent linear (TL) model
!
!> @brief
!!   Runs RTTOV tangent linear (TL) model
!!
!! @details
!!   Given an input profile and profile perturbation, computes
!!   the corresponding radiance perturbation from the tangent
!!   linear (TL) to the direct model evaluated at the input profile.
!!
!! @param[out]    errorstatus     status on exit
!! @param[in]     chanprof        specifies channels and profiles to simulate
!! @param[in]     opts            options to configure the simulations
!! @param[in]     profiles        input atmospheric profiles and surface variables
!! @param[in]     profiles_tl     input atmospheric profile and surface variable perturbations
!! @param[in]     coefs           coefficients structure for instrument to simulate
!! @param[in,out] transmission    output transmittances
!! @param[in,out] transmission_tl output transmittance perturbations
!! @param[in,out] radiance        output radiances and corresponding BTs and BRFs
!! @param[in,out] radiance_tl     output radiance, BT and BRF perturbations
!! @param[in]     calcemis        flags for internal RTTOV surface emissivity calculation, optional
!! @param[in,out] emissivity      input/output surface emissivities, optional
!! @param[in,out] emissivity_tl   input/output surface emissivity perturbations, optional
!! @param[in]     calcrefl        flags for internal RTTOV surface BRDF calculation, optional
!! @param[in,out] reflectance     input/output surface BRDFs, input cloud top BRDF for simple cloud, optional
!! @param[in,out] reflectance_tl  input/output surface BRDF perturbations, optional
!! @param[in]     aer_opt_param   input aerosol optical parameters, optional
!! @param[in]     cld_opt_param   input cloud optical parameters, optional
!! @param[in,out] traj            RTTOV direct internal state, can be initialised outside RTTOV, optional
!! @param[in,out] traj_tl         RTTOV TL internal state, can be initialised outside RTTOV, optional
!! @param[in,out] pccomp          output PC scores and radiances from PC-RTTOV, optional
!! @param[in,out] pccomp_tl       output PC score and radiance perturbations from PC-RTTOV, optional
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
SUBROUTINE rttov_tl( &
              errorstatus,       &
              chanprof,          &
              opts,              &
              profiles,          &
              profiles_tl,       &
              coefs,             &
              transmission,      &
              transmission_tl,   &
              radiance,          &
              radiance_tl,       &
              calcemis,          &
              emissivity,        &
              emissivity_tl,     &
              calcrefl,          &
              reflectance,       &
              reflectance_tl,    &
              aer_opt_param,     &
              cld_opt_param,     &
              traj,              &
              traj_tl,           &
              pccomp,            &
              pccomp_tl,         &
              channels_rec)
!INTF_OFF
#include "throw.h"
!INTF_ON
  USE rttov_types, ONLY :  &
         rttov_coefs,        &
         rttov_pccomp,       &
         rttov_profile,      &
         rttov_transmission, &
         rttov_radiance,     &
         rttov_options,      &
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
         rttov_traj_dyn,  &
         rttov_traj_sta
!INTF_ON
  IMPLICIT NONE

  INTEGER(KIND=jpim),       INTENT(OUT)                     :: errorstatus
  TYPE(rttov_profile),      INTENT(IN)                      :: profiles(:)
  TYPE(rttov_chanprof),     INTENT(IN)                      :: chanprof(:)
  TYPE(rttov_options),      INTENT(IN)                      :: opts
  TYPE(rttov_profile),      INTENT(IN)                      :: profiles_tl(SIZE(profiles))
  TYPE(rttov_coefs),        INTENT(IN)   , TARGET           :: coefs
  TYPE(rttov_transmission), INTENT(INOUT)                   :: transmission
  TYPE(rttov_transmission), INTENT(INOUT)                   :: transmission_tl
  TYPE(rttov_radiance),     INTENT(INOUT)                   :: radiance
  TYPE(rttov_radiance),     INTENT(INOUT)                   :: radiance_tl
  LOGICAL(KIND=jplm),       INTENT(IN)   , OPTIONAL         :: calcemis(SIZE(chanprof))
  TYPE(rttov_emissivity),   INTENT(INOUT), OPTIONAL         :: emissivity(SIZE(chanprof))
  TYPE(rttov_emissivity),   INTENT(INOUT), OPTIONAL         :: emissivity_tl(SIZE(chanprof))
  LOGICAL(KIND=jplm),       INTENT(IN)   , OPTIONAL         :: calcrefl(SIZE(chanprof))
  TYPE(rttov_reflectance),  INTENT(INOUT), OPTIONAL         :: reflectance(SIZE(chanprof))
  TYPE(rttov_reflectance),  INTENT(INOUT), OPTIONAL         :: reflectance_tl(SIZE(chanprof))
  TYPE(rttov_opt_param),    INTENT(IN)   , OPTIONAL         :: aer_opt_param
  TYPE(rttov_opt_param),    INTENT(IN)   , OPTIONAL         :: cld_opt_param
  TYPE(rttov_traj),         INTENT(INOUT), OPTIONAL, TARGET :: traj, traj_tl    ! target is needed here
  TYPE(rttov_pccomp),       INTENT(INOUT), OPTIONAL         :: pccomp
  TYPE(rttov_pccomp),       INTENT(INOUT), OPTIONAL         :: pccomp_tl
  INTEGER(KIND=jpim),       INTENT(IN)   , OPTIONAL         :: channels_rec(:)
!INTF_END
#include "rttov_errorreport.intfb.h"
#include "rttov_convert_profile_units_tl.intfb.h"
#include "rttov_apply_reg_limits_tl.intfb.h"
#include "rttov_calcemis_ir_tl.intfb.h"
#include "rttov_calcsurfrefl_tl.intfb.h"
#include "rttov_profaux_tl.intfb.h"
#include "rttov_setgeometry_tl.intfb.h"
#include "rttov_setpredictors_7_tl.intfb.h"
#include "rttov_setpredictors_8_tl.intfb.h"
#include "rttov_setpredictors_9_tl.intfb.h"
#include "rttov_opdep_tl.intfb.h"
#include "rttov_opdep_9_tl.intfb.h"
#include "rttov_transmit_tl.intfb.h"
#include "rttov_transmit_9_solar_tl.intfb.h"
#include "rttov_calcemis_mw_tl.intfb.h"
#include "rttov_integrate_tl.intfb.h"
#include "rttov_intavg_prof_tl.intfb.h"
#include "rttov_intavg_chan_tl.intfb.h"
#include "rttov_refsun_tl.intfb.h"
#include "rttov_check_traj.intfb.h"
#include "rttov_init_prof.intfb.h"
#include "rttov_cldstr_tl.intfb.h"
#include "rttov_opdpscattir_tl.intfb.h"
#include "rttov_fresnel_tl.intfb.h"
#include "rttov_init_raytracing.intfb.h"
#include "rttov_pcscores_tl.intfb.h"
#include "rttov_reconstruct_tl.intfb.h"
#include "rttov_calcbt_pc_tl.intfb.h"
#include "rttov_copy_raytracing.intfb.h"
#include "rttov_copy_prof.intfb.h"
#include "rttov_copy_aux_prof.intfb.h"
#include "rttov_copy_opdp_path.intfb.h"
#include "rttov_init_opdp_path.intfb.h"
#include "rttov_alloc_traj_dyn.intfb.h"
#include "rttov_alloc_traj_sta.intfb.h"
#include "rttov_direct.intfb.h"
#include "rttov_nlte_bias_correction_tl.intfb.h"
#include "rttov_calcbt_tl.intfb.h"
#include "rttov_calcsatrefl_tl.intfb.h"
#include "rttov_dom_setup_profile_tl.intfb.h"
#include "rttov_dom_tl.intfb.h"

  INTEGER(KIND=jpim) :: nlevels
  LOGICAL(KIND=jplm) :: addcosmic

  TYPE(rttov_traj_dyn) :: traj0_dyn
  TYPE(rttov_traj_sta) :: traj0_sta
  TYPE(rttov_traj_dyn) :: traj0_tl_dyn

  LOGICAL(KIND=jplm)   :: ltraj_tl_dyn_dealloc

  TYPE(rttov_traj), TARGET  :: traj1
  TYPE(rttov_traj), POINTER :: traj0
  TYPE(rttov_traj), TARGET  :: traj1_tl
  TYPE(rttov_traj), POINTER :: traj0_tl
  INTEGER(KIND=jpim) :: nprofiles
  INTEGER(KIND=jpim) :: nchanprof
  INTEGER(KIND=jpim)  :: npcscores
  TYPE(rttov_options) :: opts_coef
  INTEGER(KIND=jpim)  :: err
  REAL   (KIND=jprb)  :: ZHOOK_HANDLE

!- End of header --------------------------------------------------------
  TRY
  IF (LHOOK) CALL DR_HOOK('RTTOV_TL', 0_jpim, ZHOOK_HANDLE)

!-------------
! Initialize
!-------------
  IF (opts%htfrtc_opts%htfrtc) THEN
    err = errorstatus_fatal
    THROWM(err.NE.0, "HT-FRTC: TL model not available")
  ENDIF

  nprofiles                 = SIZE(profiles)
  nchanprof                 = SIZE(chanprof)
  nlevels                   = profiles(1)%nlevels
  opts_coef                 = opts
  opts_coef%rt_ir%addclouds = .FALSE.
  opts_coef%rt_ir%addaerosl = .FALSE.
  errorstatus               = errorstatus_success

  ltraj_tl_dyn_dealloc = .FALSE.
  traj0_dyn%from_tladk = .TRUE.

  IF (opts%rt_ir%pc%addpc) THEN
    npcscores = SIZE(pccomp%pcscores)
    IF (npcscores / nprofiles > coefs%coef_pccomp%fmv_pc_mnum) THEN
      err = errorstatus_fatal
      THROWM(err.ne.0, "npcscores is larger than maximum allowed by PC coefficient file")
    ENDIF
  ENDIF

  NULLIFY (traj0)
  NULLIFY (traj0_tl)

  CALL rttov_check_traj( &
          err,                 &
          nprofiles,           &
          nchanprof,           &
          opts,                &
          nlevels,             &
          coefs,               &
          1_jpim,              &
          traj0 = traj0,       &
          traj0_tl = traj0_tl, &
          traj1 = traj1,       &
          traj1_tl = traj1_tl, &
          traj2 = traj,        &
          traj2_tl = traj_tl)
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

  IF (traj0_sta%dothermal .AND. .NOT. PRESENT(emissivity_tl)) THEN
    err = errorstatus_fatal
    THROWM(err.ne.0, "emissivity_tl parameter required")
  END IF
  IF (traj0_sta%dosolar .AND. .NOT. PRESENT(reflectance_tl)) THEN
    err = errorstatus_fatal
    THROWM(err.ne.0, "reflectance_tl parameter required")
  END IF

  CALL rttov_alloc_traj_dyn(err, traj0_tl_dyn, opts, nchanprof, profiles(1)%nlayers, &
                            traj0_dyn%nstreams, traj0_sta%dom_nstreams, &
                            traj0_sta%thermal, traj0_sta%solar, 1_jpim, traj0_dyn)
  THROW(err.ne.0)
  ltraj_tl_dyn_dealloc = .TRUE.


!----------------
! Tangent Linear
!----------------

!-----------------------------------------------------------------------
! Convert input profiles to units used internally
!-----------------------------------------------------------------------
  CALL rttov_convert_profile_units_tl( &
      opts,                            &
      coefs,                           &
      profiles,                        &
      profiles_tl,                     &
      traj0%profiles_int,              &
      traj0_tl%profiles_int)


!-----------------------------------------------------------------------
! Interpolator first call - input profiles from user levs to coef levs
!-----------------------------------------------------------------------
  CALL rttov_init_prof(traj0_tl%profiles_coef)

  IF (opts%interpolation%addinterp) THEN
    CALL rttov_intavg_prof_tl( &
            opts,                           &
            nlevels,                        &
            coefs%coef%nlevels,             &
            profiles,                       &
            profiles_tl,                    &
            traj0%profiles_int,             &
            traj0_tl%profiles_int,          &
            traj0%profiles_coef,            &
            traj0_tl%profiles_coef,         &
            coefs%coef,                     &
            coefs%coef_pccomp)
  ELSE
    ! If interpolator is off copy profile variables
    CALL rttov_copy_prof( &
            traj0_tl%profiles_coef, &
            profiles_tl,            &
            larray = .TRUE._jplm,   &
            lscalar = .FALSE._jplm, &
            profiles_gas = traj0_tl%profiles_int)
  ENDIF

  ! Copy non-interpolated variables (e.g. surface parameters)
  CALL rttov_copy_prof( &
          traj0_tl%profiles_coef, &
          profiles_tl,            &
          larray = .FALSE._jplm,  &
          lscalar = .TRUE._jplm,  &
          profiles_gas = traj0_tl%profiles_int)


!------------------------------------------------------------------
! Check input data is within suitable physical limits - coef levs
!------------------------------------------------------------------
  IF (opts%config%apply_reg_limits .OR. opts%interpolation%addinterp) THEN
    CALL rttov_apply_reg_limits_tl( &
            opts,                        &
            profiles,                    &
            traj0_sta%profiles_coef_ref, &
            traj0_tl%profiles_coef,      &
            coefs%coef,                  &
            coefs%coef_pccomp)
  ENDIF

!------------------------------------------------------------------------
! Determine cloud top, surface levels, ice cloud parameters
!------------------------------------------------------------------------
  ! On coef levs
  CALL rttov_profaux_tl( &
      opts_coef,              &
      traj0%profiles_coef,    &
      traj0_tl%profiles_coef, &
      traj0%profiles_coef,    &
      traj0_tl%profiles_coef, &
      coefs%coef,             &
      traj0%aux_prof_coef,    &
      traj0_tl%aux_prof_coef)

  ! On user levs
  IF (opts%interpolation%addinterp .OR. opts%rt_ir%addclouds .OR. opts%rt_ir%addaerosl) THEN
    CALL rttov_profaux_tl( &
        opts,                  &
        profiles,              &
        profiles_tl,           &
        traj0%profiles_int,    &
        traj0_tl%profiles_int, &
        coefs%coef,            &
        traj0%aux_prof,        &
        traj0_tl%aux_prof)
  ELSE
    CALL rttov_copy_aux_prof(traj0_tl%aux_prof, traj0_tl%aux_prof_coef)
  ENDIF

!------------------------------------------------------------------------
! Set up common geometric variables for the RT integration
!------------------------------------------------------------------------
  ! On coef levs
  CALL rttov_setgeometry_tl( &
      opts,                     &
      traj0_sta%dosolar,        &
      traj0_sta%plane_parallel, &
      traj0%profiles_coef,      &
      traj0_tl%profiles_coef,   &
      traj0%aux_prof_coef,      &
      coefs%coef,               &
      traj0_sta%angles_coef,    &
      traj0%raytracing_coef,    &
      traj0_tl%raytracing_coef, &
      traj0%profiles_coef,      &
      traj0_tl%profiles_coef,   &
      .TRUE._jplm)  ! do_pmc_calc on coef levels

  ! On user levs
  CALL rttov_init_raytracing(traj0_sta%dosolar, traj0_tl%raytracing)
  IF (opts%interpolation%addinterp) THEN
    CALL rttov_setgeometry_tl(      &
          opts,                     &
          traj0_sta%dosolar,        &
          traj0_sta%plane_parallel, &
          profiles,                 &
          profiles_tl,              &
          traj0%aux_prof,           &
          coefs%coef,               &
          traj0_sta%angles,         &
          traj0%raytracing,         &
          traj0_tl%raytracing,      &
          traj0%profiles_int,       &
          traj0_tl%profiles_int)
  ELSE
    traj0_sta%angles = traj0_sta%angles_coef
    ! copy raytracing_coef *in to* raytracing_user
    CALL rttov_copy_raytracing(traj0_sta%dosolar, traj0_tl%raytracing, traj0_tl%raytracing_coef)
  ENDIF


!---------------------------------------------------
! Calculate predictors - coef levs
!---------------------------------------------------
  IF (coefs%coef%fmv_model_ver == 7) THEN
    CALL rttov_setpredictors_7_tl( &
            opts,                      &
            traj0%profiles_coef,       &
            traj0_tl%profiles_coef,    &
            traj0_sta%angles_coef,     &
            coefs%coef,                &
            traj0%aux_prof_coef,       &
            traj0_tl%aux_prof_coef,    &
            traj0%predictors%path1,    &
            traj0_tl%predictors%path1, &
            traj0%raytracing_coef,     &
            traj0_tl%raytracing_coef)
  ELSE IF (coefs%coef%fmv_model_ver == 8) THEN
    CALL rttov_setpredictors_8_tl( &
            opts,                      &
            traj0%profiles_coef,       &
            traj0_tl%profiles_coef,    &
            traj0_sta%angles_coef,     &
            coefs%coef,                &
            traj0%aux_prof_coef,       &
            traj0%predictors%path1,    &
            traj0_tl%predictors%path1, &
            traj0%raytracing_coef,     &
            traj0_tl%raytracing_coef)
  ELSE IF (coefs%coef%fmv_model_ver == 9) THEN
    IF (traj0_sta%dothermal) THEN
      CALL rttov_setpredictors_9_tl(            &
              opts,                             &
              traj0%profiles_coef,              &
              traj0_tl%profiles_coef,           &
              traj0%raytracing_coef%pathsat,    &
              traj0_tl%raytracing_coef%pathsat, &
              coefs%coef_pccomp,                &
              coefs%coef,                       &
              traj0%aux_prof_coef,              &
              traj0%predictors%path1,           &
              traj0_tl%predictors%path1)
    ENDIF
    IF (traj0_sta%dosolar) THEN
      CALL rttov_setpredictors_9_tl(            &
              opts,                             &
              traj0%profiles_coef,              &
              traj0_tl%profiles_coef,           &
              traj0%raytracing_coef%patheff,    &
              traj0_tl%raytracing_coef%patheff, &
              coefs%coef_pccomp,                &
              coefs%coef,                       &
              traj0%aux_prof_coef,              &
              traj0%predictors%path2,           &
              traj0_tl%predictors%path2)
    ENDIF
  ENDIF


!--------------------------------------------------------------------
! Predict atmospheric (emissive) and solar optical depths - coef levs
!--------------------------------------------------------------------
  CALL rttov_init_opdp_path(opts, traj0_tl%opdp_path)
  CALL rttov_init_opdp_path(opts, traj0_tl%opdp_path_coef)

  IF (coefs%coef%fmv_model_ver == 9) THEN
    IF (traj0_sta%dothermal) THEN
      ! Calculate thermal path1 optical depths for all thermal channels
      CALL rttov_opdep_9_tl( &
              coefs%coef%nlayers,                    &
              chanprof,                              &
              traj0_sta%thermal,                     &
              traj0%predictors%path1,                &
              traj0_tl%predictors%path1,             &
              coefs%coef,                            &
              coefs%coef%thermal,                    &
              traj0_tl%opdp_path_coef%atm_level,     &
              traj0_sta%thermal_path1%opdp_ref_coef, &
              thermal = .TRUE._jplm)
    ENDIF
    IF (traj0_sta%dosolar) THEN
      ! Calculate solar path2 optical depths for all solar channels
      CALL rttov_opdep_9_tl( &
              coefs%coef%nlayers,                      &
              chanprof,                                &
              traj0_sta%solar,                         &
              traj0%predictors%path2,                  &
              traj0_tl%predictors%path2,               &
              coefs%coef,                              &
              coefs%coef%solar,                        &
              traj0_tl%opdp_path_coef%sun_level_path2, &
              traj0_sta%solar_path2%opdp_ref_coef,     &
              thermal = .FALSE._jplm)
    ENDIF
  ELSE
    CALL rttov_opdep_tl( &
            coefs%coef%nlayers,           &
            chanprof,                     &
            traj0%predictors,             &
            traj0%predictors%path1,       &
            traj0_tl%predictors%path1,    &
            traj0%aux_prof_coef,          &
            traj0_tl%aux_prof_coef,       &
            coefs%coef,                   &
            coefs%coef%thermal,           &
            traj0_tl%opdp_path_coef,      &
            traj0_sta%thermal_path1%opdp_ref_coef)
  ENDIF


!--------------------------------------------------------------------------
! Interpolator second  call - optical depths from coef levs to user levs
!--------------------------------------------------------------------------
  IF (opts%interpolation%addinterp) THEN
    CALL rttov_intavg_chan_tl( &
            opts,                    &
            traj0_sta%thermal,       &
            traj0_sta%solar,         &
            coefs%coef%nlevels,      &
            nlevels,                 &
            chanprof,                &
            traj0%profiles_coef,     &
            profiles,                &
            profiles_tl,             &
            traj0%opdp_path_coef,    &
            traj0_tl%opdp_path_coef, &
            traj0_tl%opdp_path)
  ELSE
    CALL rttov_copy_opdp_path(opts, traj0_tl%opdp_path, traj0_tl%opdp_path_coef)
  ENDIF

  IF (opts%interpolation%spacetop) THEN
    traj0_tl%opdp_path%atm_level(1,:) = 0._jprb
    IF (opts%rt_ir%addsolar) THEN
      traj0_tl%opdp_path%sun_level_path2(1,:) = 0._jprb
    ENDIF
  ENDIF


!--------------------------------------------------------------------
! If clouds are present,calculate the number of streams and
! the cloud distribution in each stream - user levs
!--------------------------------------------------------------------
  IF (opts%rt_ir%addclouds) THEN
    CALL rttov_cldstr_tl( &
            opts%rt_ir,         &
            profiles,           &
            profiles_tl,        &
            traj0%profiles_int, &
            traj0%ircld,        &
            traj0_tl%ircld)
  ELSE
    traj0_tl%ircld%xstrclr = 0._jprb
  ENDIF


!----------------------------------------------------------------------------
! Calculate optical depths of aerosols and/or clouds - user levs
!----------------------------------------------------------------------------
  IF (opts%rt_ir%addaerosl .OR. opts%rt_ir%addclouds) THEN
    CALL rttov_opdpscattir_tl( &
            profiles(1)%nlayers,                     &
            chanprof,                                &
            opts,                                    &
            traj0_sta%dom_nstreams,                  &
            traj0%aux_prof,                          &
            traj0_tl%aux_prof,                       &
            traj0%ircld,                             &
            profiles,                                &
            profiles_tl,                             &
            traj0%profiles_int,                      &
            traj0_tl%profiles_int,                   &
            aer_opt_param,                           &
            cld_opt_param,                           &
            traj0_sta%dothermal,                     &
            traj0_sta%thermal,                       &
            traj0_sta%dosolar,                       &
            traj0_sta%solar,                         &
            coefs%coef,                              &
            coefs%coef_scatt_ir,                     &
            coefs%optp,                              &
            traj0%raytracing,                        &
            traj0_tl%raytracing,                     &
            traj0%transmission_scatt_ir,             &
            traj0_tl%transmission_scatt_ir,          &
            traj0_dyn%transmission_scatt_ir_dyn,     &
            traj0_tl_dyn%transmission_scatt_ir_dyn)
  ENDIF


!----------------------------------------
! Calculate transmittances - user levs
!----------------------------------------
  IF (traj0_sta%dothermal) THEN
    CALL rttov_transmit_tl( &
            opts,                                           &
            traj0_sta%do_lambertian,                        &
            profiles(1)%nlayers,                            &
            chanprof,                                       &
            traj0_sta%thermal,                              &
            traj0%aux_prof,                                 &
            traj0_tl%aux_prof,                              &
            coefs%coef,                                     &
            traj0%ircld,                                    &
            traj0_sta%angles,                               &
            traj0_tl%opdp_path%atm_level,                   &
            traj0_sta%thermal_path1%od_level,               &
            transmission_tl%tau_levels,                     &
            transmission_tl%tau_total,                      &
            traj0_dyn%transmission_aux%thermal_path1,       &
            traj0_tl_dyn%transmission_aux%thermal_path1,    &
            traj0_tl%transmission_scatt_ir,                 &
            traj0_dyn%transmission_scatt_ir_dyn,            &
            traj0_tl_dyn%transmission_scatt_ir_dyn,         &
            traj0_sta%thermal_path1%tau_ref,                &
            traj0_sta%thermal_path1%tau_ref_surf,           &
            traj0_sta%thermal_path1%tau_surf,               &
            traj0_sta%thermal_path1%tau_level)
  ENDIF

  IF (traj0_sta%dosolar) THEN
    CALL rttov_transmit_9_solar_tl( &
            opts,                                          &
            profiles(1)%nlayers,                           &
            nprofiles,                                     &
            chanprof,                                      &
            traj0_sta%solar,                               &
            traj0%aux_prof,                                &
            traj0_tl%aux_prof,                             &
            coefs%coef,                                    &
            traj0%raytracing,                              &
            traj0_tl%raytracing,                           &
            traj0%ircld,                                   &
            traj0_tl%opdp_path,                            &
            traj0_sta%solar_path2,                         &
            traj0_sta%solar_path1,                         &
            transmission_tl,                               &
            traj0_dyn%transmission_aux,                    &
            traj0_tl_dyn%transmission_aux,                 &
            traj0%transmission_scatt_ir,                   &
            traj0_tl%transmission_scatt_ir,                &
            traj0_dyn%transmission_scatt_ir_dyn,           &
            traj0_tl_dyn%transmission_scatt_ir_dyn)

  ENDIF


!-------------------------------------------------
! Calculate surface emissivity
!-------------------------------------------------
  IF (traj0_sta%dothermal) THEN

    emissivity_tl%emis_out = emissivity_tl%emis_in

    WHERE (.NOT. calcemis)
      traj0_tl%diffuse_refl =  - emissivity_tl%emis_out
    ENDWHERE

    IF (ANY(calcemis)) THEN
      ! Calculate surface emissivity and traj0%diffuse_refl for selected channels

      IF (coefs%coef%id_sensor == sensor_id_mw .OR. coefs%coef%id_sensor == sensor_id_po) THEN
        CALL rttov_calcemis_mw_tl( &
                opts,                             &
                profiles,                         &
                profiles_tl,                      &
                traj0_sta%angles,                 &
                coefs%coef,                       &
                chanprof,                         &
                traj0_dyn%transmission_aux,       &
                traj0_tl_dyn%transmission_aux,    &
                calcemis,                         &
                emissivity_tl%emis_out,           &
                traj0_tl%diffuse_refl)
      ELSE
        CALL rttov_calcemis_ir_tl( &
                err,               &
                opts,              &
                chanprof,          &
                profiles,          &
                profiles_tl,       &
                coefs,             &
                traj0_sta%thermal, &
                calcemis,          &
                emissivity_tl%emis_out)
        THROWM(err .NE. 0, "calcemis_ir_tl")

        WHERE (calcemis)
          traj0_tl%diffuse_refl =  - emissivity_tl%emis_out
        ENDWHERE
      ENDIF

    ENDIF

  ELSE IF (PRESENT(emissivity_tl)) THEN

    emissivity_tl%emis_out = 0._jprb

  ENDIF


!-------------------------------------------------------
! Calculate surface reflectance
!-------------------------------------------------------
  IF (traj0_sta%dosolar) THEN

    reflectance_tl%refl_out = reflectance_tl%refl_in

    IF (ANY(calcrefl)) THEN
      CALL rttov_refsun_tl( &
              profiles,            &
              profiles_tl,         &
              coefs%coef,          &
              traj0%aux_prof,      &
              traj0%sunglint,      &
              traj0_tl%sunglint,   &
              traj0%raytracing,    &
              traj0_tl%raytracing)

      CALL rttov_fresnel_tl( &
              chanprof,           &
              calcrefl,           &
              profiles,           &
              traj0_sta%solar,    &
              coefs%coef,         &
              traj0%sunglint,     &
              traj0_tl%sunglint,  &
              traj0_tl%fresnrefl)
    ENDIF

    CALL rttov_calcsurfrefl_tl(      &
            coefs%coef,              &
            profiles,                &
            traj0%sunglint,          &
            traj0_tl%sunglint,       &
            traj0%fresnrefl,         &
            traj0_tl%fresnrefl,      &
            traj0_sta%solar,         &
            chanprof,                &
            traj0_sta%refl_norm,     &
            calcrefl,                &
            emissivity_tl,           &
            reflectance_tl%refl_out, &
            traj0_tl%diffuse_refl)

  ELSE IF (PRESENT(reflectance_tl)) THEN

    reflectance_tl%refl_out = 0._jprb

  ENDIF

!---------------------------------------------------------
! Integrate the radiative transfer equation - user levs
!---------------------------------------------------------
  addcosmic = (coefs%coef%id_sensor == sensor_id_mw .OR. coefs%coef%id_sensor == sensor_id_po)
  CALL rttov_integrate_tl( &
          addcosmic,                                    &
          opts,                                         &
          traj0_dyn%nstreams,                           &
          chanprof,                                     &
          emissivity,                                   &
          emissivity_tl,                                &
          reflectance,                                  &
          reflectance_tl,                               &
          traj0_sta%refl_norm,                          &
          traj0%diffuse_refl,                           &
          traj0_tl%diffuse_refl,                        &
          traj0_sta%do_lambertian,                      &
          traj0_sta%thermal,                            &
          traj0_sta%dothermal,                          &
          traj0_sta%solar,                              &
          traj0_sta%dosolar,                            &
          traj0_sta%solar_spec_esd,                     &
          traj0_dyn%transmission_aux,                   &
          traj0_tl_dyn%transmission_aux,                &
          traj0%transmission_scatt_ir,                  &
          traj0_tl%transmission_scatt_ir,               &
          profiles,                                     &
          profiles_tl,                                  &
          traj0%profiles_int,                           &
          traj0_tl%profiles_int,                        &
          traj0%aux_prof,                               &
          traj0_tl%aux_prof,                            &
          coefs%coef,                                   &
          traj0%raytracing,                             &
          traj0_tl%raytracing,                          &
          traj0%ircld,                                  &
          traj0_tl%ircld,                               &
          radiance,                                     &
          traj0%auxrad,                                 &
          traj0_tl%auxrad,                              &
          traj0_dyn%auxrad_stream,                      &
          traj0_tl_dyn%auxrad_stream,                   &
          radiance_tl)


  IF (traj0_sta%dosolar .AND. (opts%rt_ir%addclouds .OR. opts%rt_ir%addaerosl) .AND. &
      opts%rt_ir%vis_scatt_model == vis_scatt_dom) THEN
    CALL rttov_dom_setup_profile_tl(              &
          err,                                    &
          opts,                                   &
          coefs%coef,                             &
          chanprof,                               &
          .TRUE._jplm,                            &  ! TRUE => solar source term
          traj0_sta%solar,                        &
          profiles(1)%nlayers,                    &
          traj0%aux_prof,                         &
          traj0_tl%aux_prof,                      &
          traj0%opdp_path%sun_level_path2,        &
          traj0_tl%opdp_path%sun_level_path2,     &
          traj0_sta%angles,                       &
          traj0%ircld,                            &
          traj0%transmission_scatt_ir,            &
          traj0_tl%transmission_scatt_ir,         &
          traj0_dyn%profiles_dom_solar,           &
          traj0_tl_dyn%profiles_dom_solar)
    THROW(err.NE.0)

    CALL rttov_dom_tl(                                  &
          err,                                          &
          chanprof,                                     &
          .TRUE._jplm,                                  &  ! TRUE => solar source term
          traj0_sta%solar,                              &
          traj0_sta%dom_nstreams,                       &
          profiles,                                     &
          traj0_dyn%profiles_dom_solar,                 &
          traj0_tl_dyn%profiles_dom_solar,              &
          MAXVAL(traj0_dyn%profiles_dom_solar%nlayers), &
          traj0%auxrad,                                 &
          traj0_tl%auxrad,                              &
          traj0%transmission_scatt_ir,                  &
          traj0_tl%transmission_scatt_ir,               &
          traj0_dyn%transmission_scatt_ir_dyn,          &
          traj0_tl_dyn%transmission_scatt_ir_dyn,       &
          emissivity,                                   &
          emissivity_tl,                                &
          reflectance,                                  &
          reflectance_tl,                               &
          traj0%diffuse_refl,                           &
          traj0_tl%diffuse_refl,                        &
          traj0_sta%solar_spec_esd,                     &
          traj0%raytracing,                             &
          traj0%ircld,                                  &
          traj0_tl%ircld,                               &
          radiance_tl,                                  &
          traj0_dyn%dom_state_solar)
    THROW(err.NE.0)
  ENDIF

  IF (traj0_sta%dothermal .AND. (opts%rt_ir%addclouds .OR. opts%rt_ir%addaerosl) .AND. &
      opts%rt_ir%ir_scatt_model == ir_scatt_dom) THEN
    CALL rttov_dom_setup_profile_tl(              &
          err,                                    &
          opts,                                   &
          coefs%coef,                             &
          chanprof,                               &
          .FALSE._jplm,                           &  ! FALSE => thermal source term
          traj0_sta%thermal,                      &
          profiles(1)%nlayers,                    &
          traj0%aux_prof,                         &
          traj0_tl%aux_prof,                      &
          traj0%opdp_path%atm_level,              &
          traj0_tl%opdp_path%atm_level,           &
          traj0_sta%angles,                       &
          traj0%ircld,                            &
          traj0%transmission_scatt_ir,            &
          traj0_tl%transmission_scatt_ir,         &
          traj0_dyn%profiles_dom_thermal,         &
          traj0_tl_dyn%profiles_dom_thermal)
    THROW(err.NE.0)

    CALL rttov_dom_tl(                                    &
          err,                                            &
          chanprof,                                       &
          .FALSE._jplm,                                   &  ! FALSE => thermal source term
          traj0_sta%thermal,                              &
          traj0_sta%dom_nstreams,                         &
          profiles,                                       &
          traj0_dyn%profiles_dom_thermal,                 &
          traj0_tl_dyn%profiles_dom_thermal,              &
          MAXVAL(traj0_dyn%profiles_dom_thermal%nlayers), &
          traj0%auxrad,                                   &
          traj0_tl%auxrad,                                &
          traj0%transmission_scatt_ir,                    &
          traj0_tl%transmission_scatt_ir,                 &
          traj0_dyn%transmission_scatt_ir_dyn,            &
          traj0_tl_dyn%transmission_scatt_ir_dyn,         &
          emissivity,                                     &
          emissivity_tl,                                  &
          reflectance,                                    &
          reflectance_tl,                                 &
          traj0%diffuse_refl,                             &
          traj0_tl%diffuse_refl,                          &
          traj0_sta%solar_spec_esd,                       &
          traj0%raytracing,                               &
          traj0%ircld,                                    &
          traj0_tl%ircld,                                 &
          radiance_tl,                                    &
          traj0_dyn%dom_state_thermal)
    THROW(err.NE.0)
  ENDIF

!---------------------------------------------------------
! Do NLTE bias correction for hyperspectral instruments
!---------------------------------------------------------
  IF (coefs%coef%nltecoef) THEN
    IF (opts%rt_ir%do_nlte_correction .AND. coefs%coef%id_sensor == sensor_id_hi) THEN
      CALL rttov_nlte_bias_correction_tl(opts, coefs%coef, profiles, profiles_tl, chanprof, radiance_tl)
    ENDIF
  ENDIF

!---------------------------------------------------------
! Calculate output BTs/reflectances/PCscores
!---------------------------------------------------------
  IF (opts%rt_ir%pc%addpc) THEN
    CALL rttov_pcscores_tl(          &
            opts,                    &
            chanprof,                &
            traj0_sta%chanprof_pc,   &
            pccomp_tl,               &
            coefs%coef_pccomp,       &
            radiance_tl)

    IF (opts%rt_ir%pc%addradrec) THEN
      CALL rttov_reconstruct_tl(     &
              opts,                  &
              traj0_sta%chanprof_in, &
              traj0_sta%chanprof_pc, &
              pccomp_tl,             &
              coefs%coef_pccomp)

      CALL rttov_calcbt_pc_tl(&
           traj0_sta%chanprof_in, &
           coefs%coef_pccomp,     &
           pccomp,                &
           pccomp_tl)
    ENDIF
  ELSE
    IF (traj0_sta%dothermal) THEN
      CALL rttov_calcbt_tl(chanprof, coefs%coef, traj0_sta%thermal, radiance, radiance_tl)
    ELSE
      radiance_tl%bt_clear(:) = 0._jprb
      radiance_tl%bt(:) = 0._jprb
    ENDIF
    IF (traj0_sta%dosolar) THEN
      CALL rttov_calcsatrefl_tl(chanprof, profiles, traj0_sta%solar_spec_esd, traj0_sta%solar, radiance_tl)
    ELSE
      radiance_tl%refl_clear(:) = 0._jprb
      radiance_tl%refl(:) = 0._jprb
    ENDIF
  ENDIF

!---------------------
! Deallocate memory
!---------------------
  CALL cleanup()

  IF (LHOOK) CALL DR_HOOK('RTTOV_TL', 1_jpim, ZHOOK_HANDLE)
  CATCH_C
  errorstatus = err
  IF (LHOOK) CALL DR_HOOK('RTTOV_TL', 1_jpim, ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE cleanup()
    INTEGER(KIND=jpim) :: error

    IF (opts%htfrtc_opts%htfrtc) RETURN

    IF (ltraj_tl_dyn_dealloc) THEN
      CALL rttov_alloc_traj_dyn(error, traj0_tl_dyn, opts, nchanprof, profiles(1)%nlayers, &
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
              error,               &
              nprofiles,           &
              nchanprof,           &
              opts,                &
              nlevels,             &
              coefs,               &
              0_jpim,              &
              traj0 = traj0,       &
              traj0_tl = traj0_tl, &
              traj1 = traj1,       &
              traj1_tl = traj1_tl, &
              traj2 = traj,        &
              traj2_tl = traj_tl)
    ENDIF
  END SUBROUTINE cleanup

END SUBROUTINE rttov_tl
