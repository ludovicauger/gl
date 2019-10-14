! Description:
!> @file
!!   Populates various static arrays.
!
!> @brief
!!   Populates various static arrays.
!!
!! @details
!!   The static structure holds various direct-only data:
!!   - thermal and solar flags for each channel indicating whether emitted
!!     and/or solar radiation should be included
!!   - overall dothermal and dosolar flags which indicate if any emission
!!     or solar calculations are required at all
!!   - an array holding the solar spectrum for each channel adjusted for the
!!     Earth-Sun distance
!!   - the plane_parallel flag which can be enabled manually in the options
!!     structure or in the lbl_check argument (intended for developers only)
!!     but is enforced when the DOM solver is being used
!!   - ensures the number of DOM streams is valid
!!   - do_lambertian array holding flags to indicate if the Lambertian option
!!     is valid for each channel (cannot be used with PC-RTTOV or with any sea
!!     surface emissivity model)
!!
!! @param[in]     opts           options to configure the simulations
!! @param[in]     chanprof       specifies channels and profiles to simulate
!! @param[in]     coefs          coefficients structure for instrument to simulate
!! @param[in]     profiles       input atmospheric profiles and surface variables
!! @param[in,out] traj_sta       RTTOV internal state, optional, not intended for general use
!! @param[in]     calcemis       flags for internal RTTOV surface emissivity calculation, optional
!! @param[in,out] lbl_check      used for coef verification, optional, not intended for general use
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
SUBROUTINE rttov_init_traj_sta(opts, chanprof, coefs, profiles, traj_sta, calcemis, lbl_check)

  USE rttov_types, ONLY : &
      rttov_options,  &
      rttov_chanprof, &
      rttov_coefs,    &
      rttov_profile,  &
      rttov_traj_sta, &
      rttov_lbl_check
  USE parkind1, ONLY : jplm
!INTF_OFF
  USE parkind1, ONLY : jpim, jprb
  USE rttov_const, ONLY : &
      max_sol_zen,   &
      sensor_id_ir,  &
      sensor_id_hi,  &
      vis_scatt_dom, &
      ir_scatt_dom,  &
      dom_min_nstr,  &
      surftype_sea
!INTF_ON
  IMPLICIT NONE

  TYPE(rttov_options),   INTENT(IN)             :: opts
  TYPE(rttov_chanprof),  INTENT(IN)             :: chanprof(:)
  TYPE(rttov_coefs),     INTENT(IN)             :: coefs
  TYPE(rttov_profile),   INTENT(IN)             :: profiles(:)
  TYPE(rttov_traj_sta),  INTENT(INOUT)          :: traj_sta
  LOGICAL(jplm),         INTENT(IN),   OPTIONAL :: calcemis(SIZE(chanprof))
  TYPE(rttov_lbl_check), INTENT(IN),   OPTIONAL :: lbl_check
!INTF_END

#include "rttov_calc_solar_spec_esd.intfb.h"

  INTEGER(jpim) :: j, prof, chan, nchanprof
  LOGICAL(jplm) :: do_dom

  nchanprof = SIZE(chanprof)

  ! ---------------------------------------------------------------------------
  ! Set thermal flag for emissive calculations
  ! ---------------------------------------------------------------------------
  traj_sta%thermal(:) = .TRUE._jplm

  ! Turn off thermal calculations for any pure-solar or invalid channels
  DO j = 1, nchanprof
    chan = chanprof(j)%chan
    traj_sta%thermal(j) = .NOT. (coefs%coef%ss_val_chn(chan) == 2_jpim) .AND. &
                          .NOT. (coefs%coef%ff_val_chn(chan) == 0_jpim)
  ENDDO

  traj_sta%dothermal = ANY(traj_sta%thermal(:))

  ! ---------------------------------------------------------------------------
  ! Set solar flag to include solar radiation
  ! ---------------------------------------------------------------------------
  traj_sta%solar(:) = .FALSE._jplm
  traj_sta%dosolar  = .FALSE._jplm
  IF (opts%rt_ir%addsolar) THEN ! If addsolar is FALSE no solar calculations will be done at all

    IF ((coefs%coef%id_sensor == sensor_id_ir .OR. coefs%coef%id_sensor == sensor_id_hi) .AND. &
         coefs%coef%fmv_model_ver == 9) THEN

      ! Turn on solar calculations for any solar-affected, valid channels
      DO j = 1, nchanprof
        prof = chanprof(j)%prof
        chan = chanprof(j)%chan

        IF (profiles(prof)%sunzenangle >= 0.0_jprb .AND. &
            profiles(prof)%sunzenangle < max_sol_zen) THEN

          ! ss_val_chn = 0 => thermal-only
          ! ss_val_chn = 1 => thermal + solar
          ! ss_val_chn = 2 => solar-only
          traj_sta%solar(j) = (coefs%coef%ss_val_chn(chan) > 0_jpim) .AND. &
                              .NOT. (coefs%coef%ff_val_chn(chan) == 0_jpim)

        ENDIF
      ENDDO

      traj_sta%dosolar = ANY(traj_sta%solar(:))

    ENDIF
  ENDIF

  ! ---------------------------------------------------------------------------
  ! Calculate TOA solar irradiance per channel
  ! ---------------------------------------------------------------------------
  IF (traj_sta%dosolar) CALL rttov_calc_solar_spec_esd(coefs%coef, chanprof, profiles, traj_sta%solar_spec_esd)


  ! Flag indicating whether DOM solver is being used
  ! NB This tests whether DOM simulations MIGHT be carried out (depending on channel
  ! selection). It does NOT check whether DOM simulations are ACTUALLY being carried
  ! out using dothermal/dosolar: if RTTOV is run through the parallel interface the
  ! latter test can cause some profiles to be run with plane_parallel and others not
  ! depending on how profiles/channels are grouped.
  do_dom = (opts%rt_ir%addaerosl .OR. opts%rt_ir%addclouds) .AND. &
           ((opts%rt_ir%vis_scatt_model == vis_scatt_dom .AND. opts%rt_ir%addsolar) .OR. &
             opts%rt_ir%ir_scatt_model == ir_scatt_dom)

  ! ---------------------------------------------------------------------------
  ! Set plane-parallel geometry switch
  ! ---------------------------------------------------------------------------
  IF (PRESENT(lbl_check)) THEN
    ! For lbl checks we may want to test in a plane geometry
    traj_sta%plane_parallel = lbl_check%plane_geometry
  ELSE
    traj_sta%plane_parallel = do_dom .OR. opts%rt_all%plane_parallel
  ENDIF

  ! ---------------------------------------------------------------------------
  ! For DOM ensure the number of streams is even and within allowed bounds
  ! ---------------------------------------------------------------------------
  IF (do_dom) THEN
    traj_sta%dom_nstreams = MAX(dom_min_nstr, opts%rt_ir%dom_nstreams)
    traj_sta%dom_nstreams = traj_sta%dom_nstreams + MOD(traj_sta%dom_nstreams, 2)
  ELSE
    traj_sta%dom_nstreams = 0
  ENDIF

  ! ---------------------------------------------------------------------------
  ! Determine whether Lambertian option should be switched on for each channel:
  ! it is not used with PC-RTTOV or with RTTOV's sea-surface emissivity models
  ! ---------------------------------------------------------------------------
  IF (PRESENT(calcemis) .AND. opts%rt_all%do_lambertian) THEN
    DO j = 1, nchanprof
      traj_sta%do_lambertian(j) = (profiles(chanprof(j)%prof)%skin%surftype /= surftype_sea) .OR. .NOT. calcemis(j)
    ENDDO
  ELSE
    traj_sta%do_lambertian(:) = opts%rt_all%do_lambertian .AND. .NOT. opts%rt_ir%pc%addpc
  ENDIF


END SUBROUTINE rttov_init_traj_sta
