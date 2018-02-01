! Description:
!> @file
!!   K of optical depth and transmittance calculations for emitted (thermal) radiation
!
!> @brief
!!   K of optical depth and transmittance calculations for emitted (thermal) radiation
!!
!!
!! @param[in]     opts                           RTTOV options structure
!! @param[in]     do_lambertian                  flag indicating whether Lambertian surface is active for each channel
!! @param[in]     nlayers                        number of layers in input profile
!! @param[in]     chanprof                       specifies channels and profiles to simulate
!! @param[in]     chanflag                       flags indicating which channels have emissive contribution
!! @param[in]     aux                            auxiliary profile variables
!! @param[in,out] aux_k                          auxiliary profile variable increments
!! @param[in]     coef                           optical depth coefficients structure
!! @param[in]     ircld                          computed cloud column data
!! @param[in]     geometry                       geometry structure
!! @param[in,out] opdp_path_k                    optical depth increments
!! @param[in]     od_level                       level-to-space optical depths
!! @param[in,out] transmission_levels_k         level-to-space transmittance increments
!! @param[in,out] transmission_total_k           surface-to-space transmittance increments
!! @param[in]     transmission_aux_path          auxiliary transmittances and optical depths for thermal radiation
!! @param[in,out] transmission_aux_path_k        auxiliary transmittance and optical depth increments for thermal radiation
!! @param[in,out] transmission_scatt_ir_k        cloud/aerosol layer optical depth increments
!! @param[in]     transmission_scatt_ir_dyn      cloud/aerosol level-to-space optical depths
!! @param[in,out] transmission_scatt_ir_dyn_k    cloud/aerosol level-to-space optical depth increments
!! @param[in]     tau_ref                        transmission_levels before any clipping is applied
!! @param[in]     tau_ref_surf                   tau_surf before any clipping is applied
!! @param[in]     tau_surf                       surface-to-space transmittances used by TL/AD/K
!! @param[in]     tau_level                      level-to-space transmittances used by TL/AD/K
!!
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
SUBROUTINE rttov_transmit_k( &
            & opts,                           &
            & do_lambertian,                  &
            & nlayers,                        &
            & chanprof,                       &
            & chanflag,                       &
            & aux,                            &
            & aux_k,                          &
            & coef,                           &
            & ircld,                          &
            & geometry,                       &
            & opdp_path_k,                    &
            & od_level,                       &
            & transmission_levels_k,          &
            & transmission_total_k,           &
            & transmission_aux_path,          &
            & transmission_aux_path_k,        &
            & transmission_scatt_ir_k,        &
            & transmission_scatt_ir_dyn,      &
            & transmission_scatt_ir_dyn_k,    &
            & tau_ref,                        &
            & tau_ref_surf,                   &
            & tau_surf,                       &
            & tau_level)

  USE rttov_types, ONLY :  &
       rttov_options,               &
       rttov_chanprof,              &
       rttov_coef,                  &
       rttov_path_transmission,     &
       rttov_transmission_scatt_ir, &
       rttov_profile_aux,           &
       rttov_ircld,                 &
       rttov_geometry
  USE parkind1, ONLY : jpim, jprb, jplm
!INTF_OFF
  USE rttov_math_mod, ONLY : exponential, exponential_ad, reciprocal_ad
  USE rttov_const, ONLY : sensor_id_hi, sec_theta_eff, ir_scatt_chou, ir_scatt_dom
  USE yomhook, ONLY : LHOOK, DR_HOOK
!INTF_ON
  IMPLICIT NONE

  TYPE(rttov_options),               INTENT(IN)    :: opts
  LOGICAL(KIND=jplm),                INTENT(IN)    :: do_lambertian(:)
  INTEGER(KIND=jpim),                INTENT(IN)    :: nlayers
  TYPE(rttov_chanprof),              INTENT(IN)    :: chanprof(:)
  LOGICAL(KIND=jplm),                INTENT(IN)    :: chanflag(SIZE(chanprof))
  TYPE(rttov_coef),                  INTENT(IN)    :: coef
  TYPE(rttov_profile_aux),           INTENT(IN)    :: aux
  TYPE(rttov_profile_aux),           INTENT(INOUT) :: aux_k
  TYPE(rttov_ircld),                 INTENT(IN)    :: ircld
  TYPE(rttov_geometry),              INTENT(in)    :: geometry(:)
  REAL(KIND=jprb),                   INTENT(INOUT) :: opdp_path_k(:,:)
  REAL(KIND=jprb),                   INTENT(INOUT) :: transmission_levels_k(:,:)
  REAL(KIND=jprb),                   INTENT(INOUT) :: transmission_total_k(:)
  TYPE(rttov_path_transmission),     INTENT(IN)    :: transmission_aux_path
  TYPE(rttov_path_transmission),     INTENT(INOUT) :: transmission_aux_path_k
  TYPE(rttov_transmission_scatt_ir), INTENT(INOUT) :: transmission_scatt_ir_k
  TYPE(rttov_transmission_scatt_ir), INTENT(IN)    :: transmission_scatt_ir_dyn
  TYPE(rttov_transmission_scatt_ir), INTENT(INOUT) :: transmission_scatt_ir_dyn_k
  REAL(KIND=jprb),                   INTENT(IN)    :: tau_ref(nlayers+1, SIZE(chanprof))
  REAL(KIND=jprb),                   INTENT(IN)    :: tau_ref_surf(SIZE(chanprof))
  REAL(KIND=jprb),                   INTENT(IN)    :: od_level(nlayers+1, SIZE(chanprof))
  REAL(KIND=jprb),                   INTENT(IN)    :: tau_surf(SIZE(chanprof))
  REAL(KIND=jprb),                   INTENT(IN)    :: tau_level(nlayers+1, SIZE(chanprof))
!INTF_END

  REAL   (KIND=jprb) :: ref_power
  REAL   (KIND=jprb) :: od_level_k(nlayers+1, SIZE(chanprof))
  REAL   (KIND=jprb) :: od_surf_k(SIZE(chanprof))
  REAL   (KIND=jprb) :: od_surf_ac_k(0:SIZE(transmission_aux_path%tau_level(1,:,1)), SIZE(chanprof))
  REAL   (KIND=jprb) :: od_frac_k(SIZE(chanprof)), od_frac_ac_k
  REAL   (KIND=jprb) :: tau_surf_k(SIZE(chanprof))
  REAL   (KIND=jprb) :: tau_level_k(nlayers+1, SIZE(chanprof))
 
  INTEGER(KIND=jpim) :: lev, lay, chan, j, levsurf, ist
  INTEGER(KIND=jpim) :: prof, nlevels
  INTEGER(KIND=jpim) :: nchanprof

! allocate automatic arrays using SIZE(transmission_aux_path%tau_level(1,:,1) to keep pgf90 compiler happy
  REAL   (KIND=jprb) :: ztemp(nlayers+1, 0:SIZE(transmission_aux_path%tau_level(1,:,1)))
  REAL   (KIND=jprb) :: ztemp_k(nlayers+1, 0:SIZE(transmission_aux_path%tau_level(1,:,1)))
  LOGICAL(KIND=jplm) :: all_tau_level_ge_zero, do_scatt, do_chou, do_dom

  REAL   (KIND=jprb) :: ZHOOK_HANDLE
!---------------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_K', 0_jpim, ZHOOK_HANDLE)
  nchanprof             = SIZE(chanprof)
  nlevels               = nlayers + 1

  do_scatt = opts%rt_ir%addclouds .OR. opts%rt_ir%addaerosl
  do_chou = do_scatt .AND. (opts%rt_ir%ir_scatt_model == ir_scatt_chou)
  do_dom = do_scatt .AND. (opts%rt_ir%ir_scatt_model == ir_scatt_dom)

!-----------------------------------------------------
!K of store transmittances for other streams
!-----------------------------------------------------
  od_level_k(:,:)       = 0._jprb
  tau_level_k(:,:)      = 0.0_jprb
  tau_surf_k(:)         = 0.0_jprb
  od_frac_k(:)          = 0.0_jprb
  od_surf_k(:)          = 0.0_jprb
  od_surf_ac_k          = 0.0_jprb
  od_frac_ac_k          = 0.0_jprb

  IF (do_chou) THEN
    DO j = 1, nchanprof
      IF (chanflag(j)) THEN
        prof = chanprof(j)%prof
        all_tau_level_ge_zero = .NOT. ANY((tau_level(:,j) < 0._jprb))

        DO ist = 0, ircld%nstream(prof)
          CALL exponential(-transmission_scatt_ir_dyn%opdpac(:, ist,j), &
            ztemp(:,ist))
        ENDDO
!start AD

        transmission_scatt_ir_k%opdpacl(:,:,j) = &
          transmission_scatt_ir_k%opdpacl(:,:,j) + &
          transmission_aux_path_k%od_singlelayer(:,:,j)

        IF (all_tau_level_ge_zero) THEN
          DO ist = 0, ircld%nstream(prof)
            tau_level_k(:,j) = tau_level_k(:,j) + &
              transmission_aux_path_k%tau_level(:, ist,j) * ztemp(:, ist)

            ztemp_k(:, ist) = &!ztemp_k(:, ist) + &
              tau_level(:,j) * transmission_aux_path_k%tau_level(:, ist,j)
          ENDDO
        ELSE
          DO lev = 1, nlevels
            IF (tau_level(lev,j) >= 0._jprb) THEN
              tau_level_k(lev,j) = tau_level_k(lev,j) + &
                SUM(transmission_aux_path_k%tau_level(lev, 0:ircld%nstream(prof),j) * &
                    ztemp(lev, 0:ircld%nstream(prof)))

              ztemp_k(lev, 0:ircld%nstream(prof)) = &!ztemp_k(lev, 0:ircld%nstream(prof)) + &
                tau_level(lev,j) * transmission_aux_path_k%tau_level(lev, 0:ircld%nstream(prof),j)
            ELSE
              tau_level_k(lev,j) = tau_level_k(lev,j) + &
                SUM(transmission_aux_path_k%tau_level(lev, 0:ircld%nstream(prof),j))
            ENDIF
          ENDDO
        ENDIF

        DO ist = 0, ircld%nstream(prof)
          CALL exponential_ad(-ztemp(:,ist), &
                             transmission_scatt_ir_dyn_k%opdpac(:, ist,j), &
                             ztemp_k(:,ist), acc = .TRUE._jplm)
        ENDDO

      ENDIF
    ENDDO
  ELSE
    DO j = 1, nchanprof
      IF (chanflag(j)) THEN
        prof = chanprof(j)%prof
        ist = 0
        DO lev = nlevels, 1,  - 1
          tau_level_k(lev,j) = tau_level_k(lev,j) + transmission_aux_path_k%tau_level(lev, ist,j)
        ENDDO

        od_frac_k(j)  = od_frac_k(j) - transmission_aux_path_k%od_sfrac(ist,j)
        tau_surf_k(j) = tau_surf_k(j) + transmission_aux_path_k%tau_surf(ist,j)

        tau_level_k(:,j) = tau_level_k(:,j) + transmission_levels_k(:,j)
        transmission_levels_k(:,j) = 0
        tau_surf_k(j) = tau_surf_k(j) + transmission_total_k(j)
        transmission_total_k(j)     = 0
      ENDIF
    ENDDO
  ENDIF

  ! Not used anymore but no need to 0
  ! DO j = 1, nchanprof
  !   IF (chanflag(j)) THEN
  !     DO ist = 0, ircld%nstream(prof)
  !       transmission_aux_path_k%tau_level(:, ist,j)      = 0.0_jprb
  !       transmission_aux_path_k%od_singlelayer(:, ist,j) = 0.0_jprb
  !     ENDDO
  !   ENDIF
  ! ENDDO

  IF (ANY(do_lambertian) .AND. .NOT. do_dom) THEN
    DO j = 1, nchanprof
      IF (chanflag(j) .AND. do_lambertian(j)) THEN
        prof = chanprof(j)%prof
        ref_power = sec_theta_eff * geometry(prof)%coszen
        DO ist = 0, ircld%nstream(prof)
          transmission_aux_path_k%tau_surf_p(ist,j) = transmission_aux_path_k%tau_surf_p(ist,j) - &
            transmission_aux_path_k%tau_surf_p_r(ist,j) * transmission_aux_path%tau_surf_p_r(ist,j) ** 2_jpim

          CALL reciprocal_ad(transmission_aux_path%tau_level_p_r(:,ist,j), &
                             transmission_aux_path_k%tau_level_p(:,ist,j), &
                             transmission_aux_path_k%tau_level_p_r(:,ist,j), acc=.TRUE._jplm)
        ENDDO
        IF (do_chou) THEN
          DO ist = 0, ircld%nstream(prof)
            od_surf_k(j) = od_surf_k(j) + &
              ref_power * transmission_aux_path%tau_surf_p(ist,j) * transmission_aux_path_k%tau_surf_p(ist,j)

            od_surf_ac_k(ist,j) = od_surf_ac_k(ist,j) - &
              ref_power * transmission_aux_path%tau_surf_p(ist,j) * transmission_aux_path_k%tau_surf_p(ist,j)

            ! must move ref_power to input because can't have it with intent inout
            CALL exponential_ad(transmission_aux_path%tau_level_p(:,ist,j) * ref_power, &
              od_level_k(:,j), &
              transmission_aux_path_k%tau_level_p(:,ist,j), acc=.TRUE._jplm)

            CALL exponential_ad(-transmission_aux_path%tau_level_p(:,ist,j) * ref_power, &
              transmission_scatt_ir_dyn_k%opdpac(:,ist,j), &
              transmission_aux_path_k%tau_level_p(:,ist,j), acc=.TRUE._jplm)

          ENDDO
        ELSE
          od_surf_k(j) = od_surf_k(j) + &
            ref_power * transmission_aux_path%tau_surf_p(0,j) * transmission_aux_path_k%tau_surf_p(0,j)

          ! must move ref_power to input because can't have it with intent inout
          CALL exponential_ad(transmission_aux_path%tau_level_p(:,0,j) * ref_power, &
            od_level_k(:,j), &
            transmission_aux_path_k%tau_level_p(:,0,j), acc=.TRUE._jplm)
        ENDIF
      ENDIF
    ENDDO
  ENDIF

!---------------------------------------------------------------------------------------
!K of compute optical depth and transmittance at surface
!---------------------------------------------------------------------------------------
  IF (do_chou) THEN
    DO j = 1, nchanprof
      IF (chanflag(j)) THEN
        prof    = chanprof(j)%prof
        chan    = chanprof(j)%chan
        levsurf = aux%s(prof)%nearestlev_surf
        DO ist = ircld%nstream(prof), 0,  - 1
          IF (tau_surf(j) >= 0._jprb) THEN
            transmission_aux_path_k%tau_surf_ac(ist,j) =     &
              & transmission_aux_path_k%tau_surf_ac(ist,j) + &
              & transmission_aux_path_k%tau_surf(ist,j) * tau_surf(j)
            tau_surf_k(j)                          =      &
              & tau_surf_k(j) + transmission_aux_path_k%tau_surf(ist,j) * &
              & transmission_aux_path%tau_surf_ac(ist,j)
          ELSE
            tau_surf_k(j) = tau_surf_k(j) + transmission_aux_path_k%tau_surf(ist,j)
          ENDIF
          od_frac_k(j) = od_frac_k(j) - transmission_aux_path_k%od_sfrac(ist,j)
          od_frac_ac_k = od_frac_ac_k + transmission_aux_path_k%od_sfrac(ist,j)
          od_surf_ac_k(ist,j) = &
            & od_surf_ac_k(ist,j) - transmission_aux_path_k%tau_surf_ac(ist,j) * &
            & transmission_aux_path%tau_surf_ac(ist,j)
          IF (aux%s(prof)%pfraction_surf >= 0._jprb) THEN
            od_surf_ac_k(ist,j) = od_surf_ac_k(ist,j) + od_frac_ac_k
            transmission_scatt_ir_dyn_k%opdpac(levsurf-1, ist,j) =     &
              & transmission_scatt_ir_dyn_k%opdpac(levsurf-1, ist,j) - &
              & od_frac_ac_k
          ELSE
            od_surf_ac_k(ist,j) = od_surf_ac_k(ist,j) + od_frac_ac_k
            transmission_scatt_ir_dyn_k%opdpac(levsurf, ist,j) =      &
              & transmission_scatt_ir_dyn_k%opdpac(levsurf, ist,j) - od_frac_ac_k
          ENDIF
          transmission_scatt_ir_dyn_k%opdpac(levsurf, ist,j)     =      &
            & transmission_scatt_ir_dyn_k%opdpac(levsurf, ist,j) +      &
            & od_surf_ac_k(ist,j) * (1._jprb - aux%s(prof)%pfraction_surf)
          transmission_scatt_ir_dyn_k%opdpac(levsurf-1, ist,j) =      &
            & transmission_scatt_ir_dyn_k%opdpac(levsurf-1, ist,j) + &
            & od_surf_ac_k(ist,j) * aux%s(prof)%pfraction_surf
          aux_k%s(j)%pfraction_surf                                  =      &
            & aux_k%s(j)%pfraction_surf + od_surf_ac_k(ist,j) * (           &
            & transmission_scatt_ir_dyn%opdpac(levsurf-1, ist,j) -    &
            & transmission_scatt_ir_dyn%opdpac(levsurf, ist,j))
!           od_surf_ac_k(ist,j) = 0._jprb
          od_frac_ac_k = 0._jprb
        ENDDO
      ENDIF
    ENDDO
  ELSEIF (do_dom) THEN
    DO j = 1, nchanprof
      IF (chanflag(j)) THEN
        tau_surf_k(j) = tau_surf_k(j) + SUM(transmission_aux_path_k%tau_surf(:,j))
      ENDIF
    ENDDO
  ENDIF

  IF (coef%id_sensor == sensor_id_hi .AND. coef%fmv_model_ver >= 9) THEN
    DO j = 1, nchanprof
      IF (chanflag(j)) THEN
        chan = chanprof(j)%chan
        IF (coef%tt_val_chn(chan) == 1) THEN
          DO lev = 1, nlevels
            IF (tau_ref(lev,j) < coef%tt_a0(chan)) THEN
              tau_level_k(lev,j) = 0._jprb
            ENDIF
          ENDDO
          IF (tau_ref_surf(j) < coef%tt_a0(chan)) THEN
            tau_surf_k(j) = 0._jprb
          ENDIF
        ENDIF
      ENDIF
    ENDDO
  ENDIF

  DO j = 1, nchanprof
    IF (chanflag(j)) THEN
      prof         = chanprof(j)%prof
      levsurf      = aux%s(prof)%nearestlev_surf
      od_surf_k(j) = od_surf_k(j) + tau_surf_k(j) * tau_ref_surf(j)
      IF (aux%s(prof)%pfraction_surf >= 0._jprb) THEN
        od_surf_k(j)            = od_surf_k(j) + od_frac_k(j)
        od_level_k(levsurf-1,j) = od_level_k(levsurf-1,j) - od_frac_k(j)
      ELSE
        od_surf_k(j)          = od_surf_k(j) + od_frac_k(j)
        od_level_k(levsurf,j) = od_level_k(levsurf,j) - od_frac_k(j)
      ENDIF
      od_level_k(levsurf,j)   = od_level_k(levsurf,j) + od_surf_k(j) * (1._jprb - aux%s(prof)%pfraction_surf)
      od_level_k(levsurf-1,j) = od_level_k(levsurf-1,j) + od_surf_k(j) * aux%s(prof)%pfraction_surf
      aux_k%s(j)%pfraction_surf  =      &
        & aux_k%s(j)%pfraction_surf + od_surf_k(j) * (od_level(levsurf-1,j) - od_level(levsurf,j))
      od_surf_k(j) = 0._jprb
    ENDIF
  ENDDO

!-------------------------------------------
!K of assemble layer optical depths
!-------------------------------------------

  DO j = 1, nchanprof
    IF (chanflag(j)) THEN
      chan = chanprof(j)%chan
      DO lev = 1, nlevels
        od_level_k(lev,j)  = od_level_k(lev,j) + tau_level_k(lev,j) * tau_ref(lev,j)
        od_level_k(lev,j)  = coef%ff_gam(chan) * od_level_k(lev,j)
        opdp_path_k(lev,j) = opdp_path_k(lev,j) + od_level_k(lev,j)
      ENDDO
      transmission_aux_path_k%od_singlelayer(:,:,j) = &
        coef%ff_gam(chan) * transmission_aux_path_k%od_singlelayer(:,:,j)
    ENDIF
  ENDDO
! ad of level to space optical depths
! opdp_path_k(:,:) = opdp_path_k(:,:) + od_level_k(:,:)
! ad of single layer optical depths
  DO j = 1, nchanprof
    IF (chanflag(j)) THEN
      DO lay = nlayers, 1,  - 1
        opdp_path_k(lay,j)   = &
          opdp_path_k(lay,j) + SUM(transmission_aux_path_k%od_singlelayer(:,lay,j))
        opdp_path_k(lay+1,j) = &
          opdp_path_k(lay+1,j) - SUM(transmission_aux_path_k%od_singlelayer(:,lay,j))
      ENDDO
    ENDIF
  ENDDO
  IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_K', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_transmit_k
