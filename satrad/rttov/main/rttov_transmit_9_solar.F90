! Description:
!> @file
!!   Calculate various optical depth and transmittance quantities for solar radiation
!
!> @brief
!!   Calculate various optical depth and transmittance quantities for solar radiation
!!
!! @details
!!   Transmittances for solar radiation are required on "path2" which is the
!!   combined sun-surface-satellite path. These are calculated using the
!!   effective path length (pathsat+pathsun). However some variables are
!!   actually calculated along the sun-surface path in particular
!!   solar_path2\%od_singlelayer and solar_path2\%od_sfrac.
!!
!!   All solar_path1 variables are along the surface-satellite path, but note
!!   that these are derived explicitly from the solar predictor calculations
!!   (on path2) so that they are consistent with the solar_path2 variables.
!!   Therefore these will always be slightly different to equivalent the
!!   thermal_path1 quantities.
!!
!!
!! @param[in]     opts                        RTTOV options structure
!! @param[in]     nlayers                     number of layers in input profile
!! @param[in]     chanprof                    specifies channels and profiles to simulate
!! @param[in]     solar                       flags indicating which channels have solar contribution
!! @param[in]     aux                         auxiliary profile variables
!! @param[in]     coef                        optical depth coefficients structure
!! @param[in]     raytracing                  raytracing structure
!! @param[in]     ircld                       computed cloud column data
!! @param[in]     opdp_path                   optical depths calculated by rttov_opdep_9
!! @param[in,out] path2                       optical depths and transmittances on "path2"
!! @param[in,out] path1                       optical depths and transmittances on "path1"
!! @param[in,out] transmission                the output transmission structure
!! @param[in,out] transmission_aux            top-level auxiliary transmission structure
!! @param[in]     transmission_scatt_ir       cloud/aerosol layer optical depths
!! @param[in]     transmission_scatt_ir_dyn   cloud/aerosol level-to-space optical depths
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
SUBROUTINE rttov_transmit_9_solar( &
            & opts,                         &
            & nlayers,                      &
            & chanprof,                     &
            & solar,                        &
            & aux,                          &
            & coef,                         &
            & raytracing,                   &
            & ircld,                        &
            & opdp_path,                    &
            & path2,                        &
            & path1,                        &
            & transmission,                 &
            & transmission_aux,             &
            & transmission_scatt_ir,        &
            & transmission_scatt_ir_dyn)

  USE rttov_types, ONLY :  &
       rttov_options,               &
       rttov_chanprof,              &
       rttov_coef,                  &
       rttov_opdp_path,             &
       rttov_path_traj_trans,       &
       rttov_transmission,          &
       rttov_transmission_aux,      &
       rttov_transmission_scatt_ir, &
       rttov_profile_aux,           &
       rttov_ircld,                 &
       rttov_raytracing
  USE parkind1, ONLY : jpim,jplm
!INTF_OFF
  USE parkind1, ONLY : jprb
  USE rttov_const, ONLY : max_optical_depth, sensor_id_hi, vis_scatt_single, min_tau
  USE yomhook, ONLY : LHOOK, DR_HOOK
!INTF_ON
  IMPLICIT NONE

  TYPE(rttov_options),               INTENT(IN)    :: opts
  INTEGER(KIND=jpim),                INTENT(IN)    :: nlayers
  TYPE(rttov_chanprof),              INTENT(IN)    :: chanprof(:)
  LOGICAL(KIND=jplm),                INTENT(IN)    :: solar(SIZE(chanprof))
  TYPE(rttov_profile_aux),           INTENT(IN)    :: aux
  TYPE(rttov_coef),                  INTENT(IN)    :: coef
  TYPE(rttov_raytracing),            INTENT(IN)    :: raytracing
  TYPE(rttov_ircld),                 INTENT(IN)    :: ircld
  TYPE(rttov_opdp_path),             INTENT(IN)    :: opdp_path
  TYPE(rttov_path_traj_trans),       INTENT(INOUT) :: path2
  TYPE(rttov_path_traj_trans),       INTENT(INOUT) :: path1
  TYPE(rttov_transmission),          INTENT(INOUT) :: transmission
  TYPE(rttov_transmission_aux),      INTENT(INOUT) :: transmission_aux
  TYPE(rttov_transmission_scatt_ir), INTENT(INOUT) :: transmission_scatt_ir
  TYPE(rttov_transmission_scatt_ir), INTENT(IN)    :: transmission_scatt_ir_dyn
!INTF_END

  REAL   (KIND=jprb) :: od_surf_ac(SIZE(chanprof))
  REAL   (KIND=jprb) :: od_surf(SIZE(chanprof))                 ! sat to surface optical depth (path2)
  REAL   (KIND=jprb) :: od_level(nlayers+1,SIZE(chanprof))      ! sat to level optical depth (path2)
  REAL   (KIND=jprb) :: od_singlelayer(nlayers,SIZE(chanprof))  ! single layer optical depth (path2)
  INTEGER(KIND=jpim) :: lev, lay, chan, j, prof, ist
  INTEGER(KIND=jpim) :: nlevels
  INTEGER(KIND=jpim) :: levsurf
  INTEGER(KIND=jpim) :: nchanprof
  LOGICAL(KIND=jplm) :: do_scatt, do_single_scatt
  REAL   (KIND=jprb) :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR', 0_jpim, ZHOOK_HANDLE)
  nchanprof = SIZE(chanprof)
  nlevels   = nlayers + 1

  do_scatt = opts%rt_ir%addclouds .OR. opts%rt_ir%addaerosl
  do_single_scatt = do_scatt .AND. opts%rt_ir%vis_scatt_model == vis_scatt_single

!--------------------------------------------------------------
!1. Assemble layer optical depths and convert to transmittances
!--------------------------------------------------------------
! - optical depths here are negative except for od_singlelayer
! - in rttov_opdep, already checked that values are sensible
  DO j = 1, nchanprof
    IF (solar(j)) THEN
      DO lay = 1, nlayers
        od_singlelayer(lay,j) = -(opdp_path%sun_level_path2(lay+1,j) - opdp_path%sun_level_path2(lay,j))
      ENDDO
    ENDIF
  ENDDO
  DO j = 1, nchanprof
    IF (solar(j)) THEN
      chan = chanprof(j)%chan
      od_level(:,j) = coef%ff_gam(chan) * opdp_path%sun_level_path2(:,j)
      od_singlelayer(:,j) = coef%ff_gam(chan) * od_singlelayer(:,j)
    ENDIF
  ENDDO
! On some computers when optical depth is too thick
! there is an underflow during the conversion in
! transmittances. In that case uncomment following line
! and the declaration statement of max_optical_depth
  DO j = 1, nchanprof
    IF (solar(j)) THEN
      DO lev = 1, nlevels
        od_level(lev,j) = MAX(od_level(lev,j), -max_optical_depth)
      ENDDO
    ENDIF
  ENDDO
  DO j = 1, nchanprof
    IF (solar(j)) THEN
      path2%tau_level(:,j) = EXP(od_level(:,j))
      path2%tau_ref(:,j)   = path2%tau_level(:,j)
      transmission%tausun_levels_path2(:,j) = path2%tau_level(:,j)
    ENDIF
  ENDDO

  ! solar_path1 transmittances: the top-level-to-space transmittance is set to 1.0
  DO j = 1, nchanprof
    IF (solar(j)) THEN
      prof = chanprof(j)%prof
      path1%tau_level(1,j) = 1.0_jprb
      transmission%tausun_levels_path1(1,j) = path1%tau_level(1,j)
      DO lev = 2, nlevels
        lay = lev - 1
        path1%tau_level(lev,j) = EXP(od_level(lev,j) * &
          & raytracing%pathsat(lay,prof) / raytracing%patheff(lay,prof))
        path1%tau_ref(lev,j)   = path1%tau_level(lev,j)
        transmission%tausun_levels_path1(lev,j) = path1%tau_level(lev,j)
      ENDDO
    ENDIF
  ENDDO

  IF (coef%id_sensor == sensor_id_hi) THEN
    DO j = 1, nchanprof
      IF (solar(j)) THEN
        chan = chanprof(j)%chan
        IF (coef%tt_val_chn(chan) == 1) THEN
          DO lev = 1, nlevels
            IF (path2%tau_level(lev,j) < coef%tt_a0(chan)) THEN
              path2%tau_level(lev,j) = coef%tt_a1(chan)
              transmission%tausun_levels_path2(lev,j) = path2%tau_level(lev,j)
            ENDIF
            IF (path1%tau_level(lev,j) < coef%tt_a0(chan)) THEN
              path1%tau_level(lev,j) = coef%tt_a1(chan)
              transmission%tausun_levels_path1(lev,j) = path1%tau_level(lev,j)
            ENDIF
          ENDDO
        ENDIF
      ENDIF
    ENDDO
  ENDIF

!---------------------------------------------------------------------------------------
!2. Compute optical depth and transmittance at surface
!---------------------------------------------------------------------------------------
  DO j = 1, nchanprof
    chan    = chanprof(j)%chan
    prof    = chanprof(j)%prof
! as defined in rttov_profaux
    levsurf = aux%s(prof)%nearestlev_surf
! layer above this
    IF (solar(j)) THEN
      od_surf(j) = od_level(levsurf,j) + &
        & aux%s(prof)%pfraction_surf * (od_level(levsurf-1,j) - od_level(levsurf,j))
      IF (aux%s(prof)%pfraction_surf >= 0._jprb) THEN
        path2%od_frac(j) = od_surf(j) - od_level(levsurf-1,j)
      ELSE
        path2%od_frac(j) = od_surf(j) - od_level(levsurf,j)
      ENDIF
      path2%tau_surf(j)     = EXP(od_surf(j))
      path2%tau_ref_surf(j) = path2%tau_surf(j)
      path1%tau_surf(j)     = EXP(od_surf(j) * &
        & raytracing%pathsat(levsurf-1,prof) / raytracing%patheff(levsurf-1,prof))
      path1%tau_ref_surf(j) = path1%tau_surf(j)

      IF (coef%id_sensor == sensor_id_hi) THEN
        IF (coef%tt_val_chn(chan) == 1) THEN
          IF (path2%tau_surf(j) < coef%tt_a0(chan)) THEN
            path2%tau_surf(j) = coef%tt_a1(chan)
          ENDIF
          IF (path1%tau_surf(j) < coef%tt_a0(chan)) THEN
            path1%tau_surf(j) = coef%tt_a1(chan)
          ENDIF
        ENDIF
      ENDIF

      IF (do_scatt) THEN
        DO ist = 0, ircld%nstream(prof)
          od_surf_ac(j) = transmission_scatt_ir_dyn%opdpacsun(levsurf, ist,j) + aux%s(prof)%pfraction_surf * &
            & (transmission_scatt_ir_dyn%opdpacsun(levsurf-1,ist,j) - &
            &  transmission_scatt_ir_dyn%opdpacsun(levsurf,ist,j))

          transmission_aux%solar_path2%tau_surf_ac(ist,j) = EXP(-od_surf_ac(j))

          transmission_aux%solar_path1%tau_surf_ac(ist,j) = &
            & EXP(-od_surf_ac(j) * (raytracing%pathsat(levsurf-1,prof) / raytracing%patheff(levsurf-1,prof)))

          IF (path2%tau_surf(j) >= 0._jprb) THEN
            transmission_aux%solar_path2%tau_surf(ist,j) = path2%tau_surf(j) * &
              & transmission_aux%solar_path2%tau_surf_ac(ist,j)
          ELSE
            transmission_aux%solar_path2%tau_surf(ist,j) = path2%tau_surf(j)
          ENDIF

          IF (path1%tau_surf(j) >= 0._jprb) THEN
            transmission_aux%solar_path1%tau_surf(ist,j) = path1%tau_surf(j) * &
              & transmission_aux%solar_path1%tau_surf_ac(ist,j)
          ELSE
            transmission_aux%solar_path1%tau_surf(ist,j) = path1%tau_surf(j)
          ENDIF

          IF (do_single_scatt) THEN
            IF (aux%s(prof)%pfraction_surf >= 0._jprb) THEN
              transmission_aux%solar_path2%od_frac_ac(ist,j) = &
                & od_surf_ac(j) - transmission_scatt_ir_dyn%opdpacsun(levsurf-1,ist,j)
            ELSE
              transmission_aux%solar_path2%od_frac_ac(ist,j) = &
                & od_surf_ac(j) - transmission_scatt_ir_dyn%opdpacsun(levsurf,ist,j)
            ENDIF

            ! solar_path2%od_sfrac is actually along the sun-surface path (not "path2")
            transmission_aux%solar_path2%od_sfrac(ist,j) = &
              & (-path2%od_frac(j) + transmission_aux%solar_path2%od_frac_ac(ist,j)) * &
              & raytracing%pathsun(levsurf-1, prof) / raytracing%patheff(levsurf-1, prof)

            transmission_aux%solar_path1%od_sfrac(ist,j) = &
              & (-path2%od_frac(j) + transmission_aux%solar_path2%od_frac_ac(ist,j)) * &
              & raytracing%pathsat(levsurf-1, prof) / raytracing%patheff(levsurf-1, prof)

            IF (transmission_aux%solar_path1%tau_surf(ist,j) > min_tau) THEN
              transmission_aux%solar_path1%tau_surf_r(ist,j) = 1._jprb / transmission_aux%solar_path1%tau_surf(ist,j)
            ELSE
              transmission_aux%solar_path1%tau_surf_r(ist,j) = 0._jprb
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ENDIF
  ENDDO

!---------------------------------------------------------------------------------------
!3. Store transmittances for other streams
!---------------------------------------------------------------------------------------

! This puts aer-affected transmittances in total_path1/2 - maybe we want this instead of
! just the clear ones? But if addaerosl is false, then it's the same as the clear ones so
! don't need all the computation above. Depends on what is required on output...

  IF (do_scatt) THEN
    DO j = 1, nchanprof
      IF (solar(j)) THEN
        transmission%tausun_total_path2(j) = transmission_aux%solar_path2%tau_surf(0,j)
        transmission%tausun_total_path1(j) = transmission_aux%solar_path1%tau_surf(0,j)
      ENDIF
    ENDDO
  ELSE
    DO j = 1, nchanprof
      IF (solar(j)) THEN
        transmission%tausun_total_path2(j) = path2%tau_surf(j)
        transmission%tausun_total_path1(j) = path1%tau_surf(j)
      ENDIF
    ENDDO
  ENDIF
  DO j = 1, nchanprof
    prof = chanprof(j)%prof
    IF (solar(j)) THEN
      IF (do_scatt) THEN
        DO ist = 0, ircld%nstream(prof)
          DO lev = 1, nlevels
            IF (path2%tau_level(lev,j) >= 0._jprb) THEN
              transmission_aux%solar_path2%tau_level(lev,ist,j) = &
                & path2%tau_level(lev,j) * EXP(-transmission_scatt_ir_dyn%opdpacsun(lev,ist,j))
            ELSE
              transmission_aux%solar_path2%tau_level(lev,ist,j) = path2%tau_level(lev,j)
            ENDIF
            IF (path1%tau_level(lev,j) >= 0._jprb) THEN
              IF (lev > 1) THEN
                lay = lev - 1
                transmission_aux%solar_path1%tau_level(lev, ist,j) = &
                  & path1%tau_level(lev,j) * EXP(-transmission_scatt_ir_dyn%opdpacsun(lev,ist,j) * &
                  & raytracing%pathsat(lay,prof) / raytracing%patheff(lay,prof))
              ELSE
                ! for lev == 1, opdpacsun(lev, ist,j) == 0.
                transmission_aux%solar_path1%tau_level(lev,ist,j) = path1%tau_level(lev,j)
              ENDIF
            ELSE
              transmission_aux%solar_path1%tau_level(lev,ist,j) = path1%tau_level(lev,j)
            ENDIF
            IF (do_single_scatt) THEN
              IF (transmission_aux%solar_path1%tau_level(lev,ist,j) > min_tau) THEN
                transmission_aux%solar_path1%tau_level_r(lev,ist,j) = &
                  & 1._jprb / transmission_aux%solar_path1%tau_level(lev,ist,j)
              ELSE
                transmission_aux%solar_path1%tau_level_r(lev,ist,j) = 0._jprb
              ENDIF
            ENDIF
          ENDDO
        ENDDO

        IF (do_single_scatt) THEN
          DO lay = 1, nlayers
            ! solar_path2%od_singlelayer is actually along the sun-surface path (not "path2")
            transmission_aux%solar_path2%od_singlelayer(:,lay,j) = &
              & (od_singlelayer(lay,j) + transmission_scatt_ir%opdpaclsun(:,lay,j)) * &
              & raytracing%pathsun(lay,prof) / raytracing%patheff(lay,prof)

            transmission_aux%solar_path1%od_singlelayer(:,lay,j) = &
              & (od_singlelayer(lay,j) + transmission_scatt_ir%opdpaclsun(:,lay,j)) * &
              & raytracing%pathsat(lay,prof) / raytracing%patheff(lay,prof)
          ENDDO
        ENDIF

        path2%od_level(:,j)       = od_level(:,j)
        path2%od_singlelayer(:,j) = od_singlelayer(:,j)
      ELSE
        ist = 0
        transmission_aux%solar_path2%tau_level(:,ist,j) = path2%tau_level(:,j)
        transmission_aux%solar_path2%tau_surf(ist,j)    = path2%tau_surf(j)
        path2%od_level(:,j)                             = od_level(:,j)
        path2%od_singlelayer(:,j)                       = od_singlelayer(:,j)
        transmission_aux%solar_path1%tau_level(:,ist,j) = path1%tau_level(:,j)
        transmission_aux%solar_path1%tau_surf(ist,j)    = path1%tau_surf(j)
      ENDIF

      IF (do_single_scatt) THEN
        DO lay = 1, nlayers
          transmission_scatt_ir%opdpext(:,lay,j) = &
            & od_singlelayer(lay,j) + raytracing%patheff(lay,prof) * &
            & (transmission_scatt_ir%opdpabs(:,lay,j) + transmission_scatt_ir%opdpsca(:,lay,j))
          WHERE (transmission_scatt_ir%opdpext(:,lay,j) /= 0._jprb)
            transmission_scatt_ir%ssa_solar(:,lay,j) = raytracing%patheff(lay,prof) * &
              & transmission_scatt_ir%opdpsca(:,lay,j) / transmission_scatt_ir%opdpext(:,lay,j)
          ENDWHERE
        ENDDO
      ENDIF
    ENDIF ! solar channel
  ENDDO

! See notes in rttov_transmit.F90 regarding fac2
  IF (do_single_scatt) THEN
    DO j = 1, nchanprof
      IF (solar(j)) THEN
        prof = chanprof(j)%prof
        DO ist = 0, ircld%nstream(prof)
          DO lay = 1, nlayers
#ifdef RTTOV_XLF
! IBM codepath uses fsel intrinsic that doesn't generated branched code
            transmission_aux%solar_path1%fac2(lay,ist,j) = &
              fsel(transmission_aux%solar_path1%tau_level(lay,ist,j) - min_tau, 1.0_jprb, 0.0_jprb)
#else
! Non-IBM codepath
            lev = lay + 1
            IF (transmission_aux%solar_path1%tau_level(lay,ist,j) < min_tau) THEN
              transmission_aux%solar_path1%fac2(lay,ist,j) = 0.0_jprb
            ELSE
              transmission_aux%solar_path1%fac2(lay,ist,j) = 1.0_jprb
            ENDIF
#endif
          ENDDO
          IF (transmission_aux%solar_path1%tau_level(nlevels,ist,j) < min_tau) THEN
              transmission_aux%solar_path1%fac2(nlevels,ist,j) = 0.0_jprb
          ELSE
              transmission_aux%solar_path1%fac2(nlevels,ist,j) = 1.0_jprb
          ENDIF
        ENDDO
      ENDIF
    ENDDO
  ENDIF

  IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_transmit_9_solar
