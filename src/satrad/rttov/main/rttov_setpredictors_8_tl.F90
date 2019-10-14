! Description:
!> @file
!!   TL of v8 predictor calculation.
!!
!> @brief
!!   TL of v8 predictor calculation.
!!
!! @param[in]     opts            RTTOV options
!! @param[in]     prof            profiles on coefficient levels
!! @param[in]     prof_tl         profile perturbations on coefficient levels
!! @param[in]     geom            RTTOV geometry structure
!! @param[in]     coef            rttov_coef structure
!! @param[in]     aux             RTTOV profile_aux structure
!! @param[in]     predictors      predictors
!! @param[in,out] predictors_tl   calculated predictor perturbations
!! @param[in]     raytracing      RTTOV raytracing structure
!! @param[in]     raytracing_tl   raytracing structure perturbations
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
SUBROUTINE rttov_setpredictors_8_tl( &
             opts,          &
             prof,          &
             prof_tl,       &
             geom,          &
             coef,          &
             aux,           &
             predictors,    &
             predictors_tl, &
             raytracing,    &
             raytracing_tl)

  USE rttov_types, ONLY :  &
        rttov_coef,        &
        rttov_options,     &
        rttov_profile,     &
        rttov_geometry,    &
        rttov_profile_aux, &
        rttov_path_pred,   &
        rttov_raytracing
!INTF_OFF
  USE rttov_const, ONLY : gravity, sensor_id_mw
  USE yomhook, ONLY : LHOOK, DR_HOOK
  USE parkind1, ONLY : jpim, jprb
!INTF_ON
  IMPLICIT NONE

  TYPE(rttov_options)     , INTENT(IN)    :: opts
  TYPE(rttov_profile)     , INTENT(IN)    :: prof(:)
  TYPE(rttov_profile)     , INTENT(IN)    :: prof_tl(SIZE(prof))
  TYPE(rttov_geometry)    , INTENT(IN)    :: geom(SIZE(prof))
  TYPE(rttov_coef)        , INTENT(IN)    :: coef
  TYPE(rttov_profile_aux) , INTENT(IN)    :: aux
  TYPE(rttov_path_pred)   , INTENT(IN)    :: predictors(:)
  TYPE(rttov_path_pred)   , INTENT(INOUT) :: predictors_tl(:)
  TYPE(rttov_raytracing)  , INTENT(IN)    :: raytracing
  TYPE(rttov_raytracing)  , INTENT(IN)    :: raytracing_tl
!INTF_END

  INTEGER(KIND=jpim) :: level, layer, iprof, iv2lev, iv3lev, iv2lay
! user profile
  REAL   (KIND=jprb) :: t(prof(1)%nlayers)
  REAL   (KIND=jprb) :: w(prof(1)%nlayers)
  REAL   (KIND=jprb) :: o(prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2(prof(1)%nlayers)
! reference profile
  REAL   (KIND=jprb) :: tr   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: wr   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: or   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2r (prof(1)%nlayers)
  REAL   (KIND=jprb) :: wwr  (prof(1)%nlayers)
  REAL   (KIND=jprb) :: twr  (prof(1)%nlayers)
! user - reference
  REAL   (KIND=jprb) :: dt   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: dtabs(prof(1)%nlayers)
! pressure weighted
  REAL   (KIND=jprb) :: tw   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: ww   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: ow   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2w (prof(1)%nlayers)
! intermediate variables
  REAL   (KIND=jprb) :: sum1, sum2
  REAL   (KIND=jprb) :: deltac     (prof(1)%nlayers)
  REAL   (KIND=jprb) :: tr_sq      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: tr_sqrt    (prof(1)%nlayers)
  REAL   (KIND=jprb) :: tr_4       (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wr     (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wrwr   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_or     (prof(1)%nlayers)
! TL variables
  REAL   (KIND=jprb) :: t_tl       (prof(1)%nlayers)
  REAL   (KIND=jprb) :: w_tl       (prof(1)%nlayers)
  REAL   (KIND=jprb) :: o_tl       (prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2_tl     (prof(1)%nlayers)
  REAL   (KIND=jprb) :: tr_tl      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: wr_tl      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: wwr_tl     (prof(1)%nlayers)
  REAL   (KIND=jprb) :: or_tl      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2r_tl    (prof(1)%nlayers)
  REAL   (KIND=jprb) :: twr_tl     (prof(1)%nlayers)
  REAL   (KIND=jprb) :: dt_tl      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: dto_tl     (prof(1)%nlayers)
  REAL   (KIND=jprb) :: tw_tl      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: ww_tl      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: ow_tl      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2w_tl    (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_or_tl  (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wr_tl  (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wrwr_tl(prof(1)%nlayers)
  INTEGER(KIND=jpim) :: nprofiles

! pressure-moodulated cell (pmc) variables
  REAL   (KIND=jprb) :: Lcel_cm
!   REAL   (KIND=jprb) :: Tcel
  REAL   (KIND=jprb) :: betaplus1
  REAL   (KIND=jprb) :: acm
  REAL   (KIND=jprb) :: Pcel_Lev
  REAL   (KIND=jprb) :: Pnom_LevM1
  REAL   (KIND=jprb) :: Pcel_LevM1
  REAL   (KIND=jprb) :: Pnom_Lev
  REAL   (KIND=jprb) :: Pnom(coef%fmv_chn)
  REAL   (KIND=jprb) :: Pcel(coef%fmv_chn)
  INTEGER(KIND=jpim) :: ichan, i
  INTEGER(KIND=jpim) :: nlay
  REAL   (KIND=jprb) :: acm_TL
  REAL   (KIND=jprb) :: Pcel_Lev_TL
  REAL   (KIND=jprb) :: Pnom_LevM1_TL
  REAL   (KIND=jprb) :: Pcel_LevM1_TL
  REAL   (KIND=jprb) :: Pnom_Lev_TL

  REAL   (KIND=jprb) :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------
!-------------------------------------------------------------------------------
! Recompute direct variables
!-------------------------------------------------------------------------------
! 1) profile layer mean quantities
!------------------------------------------------------------------------------
! layer N-1 lies between levels N-1 and N
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_TL', 0_jpim, ZHOOK_HANDLE)
  nprofiles = SIZE(prof)

  DO iprof = 1, nprofiles

    DO layer = 1, prof(1)%nlayers
      level    = layer + 1
      t(layer) = (prof(iprof)%t(level - 1) + prof(iprof)%t(level)) / 2._jprb
      w(layer) = (prof(iprof)%q(level - 1) + prof(iprof)%q(level)) / 2._jprb
    ENDDO

!

    IF (opts%rt_all%use_q2m) THEN
! include surface humidity
      iv3lev = aux%s(iprof)%nearestlev_surf - 1
      iv2lev = aux%s(iprof)%nearestlev_surf

      IF (iv2lev <= coef%nlevels) THEN
        iv2lay    = iv2lev - 1
        w(iv2lay) = (prof(iprof)%s2m%q + prof(iprof)%q(iv3lev)) / 2._jprb
      ENDIF

    ENDIF

!

    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN

      DO layer = 1, prof(1)%nlayers
        level    = layer + 1
        o(layer) = (prof(iprof)%o3(level - 1) + prof(iprof)%o3(level)) / 2._jprb
      ENDDO

    ENDIF

    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN

      DO layer = 1, prof(1)%nlayers
        level      = layer + 1
        co2(layer) = (prof(iprof)%co2(level - 1) + prof(iprof)%co2(level)) / 2._jprb
      ENDDO

    ENDIF
    
!------------------------------------------------------------------------------
!2) calculate deviations from reference profile (layers)
!------------------------------------------------------------------------------
! All assignments 1:prof(1) % nlayers
    dt(:)    = t(:) - coef%tstar(:)
    dtabs(:) = Abs(dt(:))
!------------------------------------------------------------------------------
!3) calculate (profile / reference profile) ratios; tr wr or
! if no input O3 profile, set to reference value (or =1)
!------------------------------------------------------------------------------
! All assignments 1:prof(1) % nlayers
    tr(:)    = t(:) / coef%tstar(:)
    wr(:)    = w(:) / coef%wstar(:)

    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN
      or(:) = o(:) / coef%ostar(:)
    ELSE
      or(:) = 1._jprb
    ENDIF

    IF (coef%nco2 > 0 .AND. opts%rt_ir%co2_data) THEN
      co2r(:) = co2(:) / coef%co2star(:)
    ELSE
      co2r(:) = 1._jprb
    ENDIF
    
!-------------------------------------------------------------------
! 4. calculate profile / reference profile sums: tw wwr twr
!--------------------------------------------------------------------
    tw(1) = 0.

    DO layer = 2, prof(1)%nlayers
      tw(layer) = tw(layer - 1) + coef%dpp(layer - 1) * tr(layer - 1)
    ENDDO

    sum1 = 0._jprb
    sum2 = 0._jprb

    DO layer = 1, prof(1)%nlayers
      sum1       = sum1 + coef%dpp(layer - 1) * w(layer) * t(layer)
      sum2       = sum2 + coef%dpp(layer - 1) * coef%wstar(layer) * coef%tstar(layer)
      wwr(layer) = sum1 / sum2
    ENDDO

    sum1 = 0._jprb
    sum2 = 0._jprb

    DO layer = 1, prof(1)%nlayers
      sum1      = sum1 + coef%dpp(layer - 1) * w(layer)
      sum2      = sum2 + coef%dpp(layer - 1) * coef%wstar(layer)
      ww(layer) = sum1 / sum2
    ENDDO


    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN
      sum1 = 0._jprb
      sum2 = 0._jprb

      DO layer = 1, prof(1)%nlayers
        sum1      = sum1 + coef%dpp(layer - 1) * o(layer)
        sum2      = sum2 + coef%dpp(layer - 1) * coef%ostar(layer)
        ow(layer) = sum1 / sum2
      ENDDO

    ELSE
      ow(:) = 1._jprb
    ENDIF

    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN
      sum1 = 0._jprb
      sum2 = 0._jprb

      DO layer = 1, prof(1)%nlayers
        sum1        = sum1 + coef%dpp(layer - 1) * co2(layer)
        sum2        = sum2 + coef%dpp(layer - 1) * coef%co2star(layer)
        co2w(layer) = sum1 / sum2
      ENDDO

    ELSE
      co2w(:) = 1._jprb
    ENDIF

    IF (coef%nco2 > 0) THEN
      sum1   = 0._jprb
      sum2   = 0._jprb
      twr(1) = 1._jprb

      DO layer = 2, prof(1)%nlayers
        sum1       = sum1 + coef%dpp(layer - 1) * t(layer - 1)
        sum2       = sum2 + coef%dpp(layer - 1) * coef%tstar(layer - 1)
        twr(layer) = sum1 / sum2
      ENDDO
    ENDIF

!-------------------------------------------------------------------------------
! Now compute TL variables
!-------------------------------------------------------------------------------
! 1) profile layer mean quantities
!------------------------------------------------------------------------------

    DO layer = 1, prof(1)%nlayers
      level       = layer + 1
      t_tl(layer) = (prof_tl(iprof)%t(level - 1) + prof_tl(iprof)%t(level)) / 2._jprb
      w_tl(layer) = (prof_tl(iprof)%q(level - 1) + prof_tl(iprof)%q(level)) / 2._jprb
    ENDDO

! include tl surface humidity

    IF (opts%rt_all%use_q2m) THEN

      IF (iv2lev <= coef%nlevels) THEN
        w_tl(iv2lay) = (prof_tl(iprof)%s2m%q + prof_tl(iprof)%q(iv3lev)) / 2._jprb
      ENDIF

    ENDIF


    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN

      DO layer = 1, prof(1)%nlayers
        level       = layer + 1
        o_tl(layer) = (prof_tl(iprof)%o3(level - 1) + prof_tl(iprof)%o3(level)) / 2._jprb
      ENDDO

    ENDIF


    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN

      DO layer = 1, prof(1)%nlayers
        level         = layer + 1
        co2_tl(layer) = (prof_tl(iprof)%co2(level - 1) + prof_tl(iprof)%co2(level)) / 2._jprb
      ENDDO

    ENDIF


!------------------------------------------------------------------------------
!2) calculate deviations from reference profile (layers)
!------------------------------------------------------------------------------
! All assignments 1:prof(1) % nlayers
    dt_tl(:) = t_tl(:)

    IF (coef%nozone > 0) dto_tl(:) = t_tl(:)

!------------------------------------------------------------------------------
!3) calculate (profile / reference profile) ratios; tr_tl wr_tl or_tl
!------------------------------------------------------------------------------
! All assignments 1:prof(1) % nlayers
    tr_tl(:) = t_tl(:) / coef%tstar(:)
    wr_tl(:) = w_tl(:) / coef%wstar(:)

    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN
      or_tl(:) = o_tl(:) / coef%ostar(:)
    ELSE
      or_tl(:) = 0._jprb
    ENDIF


    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN
      co2r_tl(:) = co2_tl(:) / coef%co2star(:)
    ELSE
      co2r_tl(:) = 0._jprb
    ENDIF

!-------------------------------------------------------------------------
! 4. calculate profile / reference profile sums: tw_tl ww_tl ow_tl co2w_tl
!-------------------------------------------------------------------------
    tw_tl(1) = 0._jprb

    DO layer = 2, prof(1)%nlayers
      tw_tl(layer) = tw_tl(layer - 1) + coef%dpp(layer - 1) * tr_tl(layer - 1)
    ENDDO

    sum1 = 0._jprb
    sum2 = 0._jprb

    DO layer = 1, prof(1)%nlayers
      sum1         = sum1 + coef%dpp(layer - 1) * w_tl(layer)
      sum2         = sum2 + coef%dpp(layer - 1) * coef%wstar(layer)
      ww_tl(layer) = sum1 / sum2
    ENDDO

    sum1 = 0._jprb
    sum2 = 0._jprb

    DO layer = 1, prof(1)%nlayers
      sum1          = sum1 + coef%dpp(layer - 1) * (w_tl(layer) * t(layer) + w(layer) * t_tl(layer))
      sum2          = sum2 + coef%dpp(layer - 1) * coef%wstar(layer) * coef%tstar(layer)
      wwr_tl(layer) = sum1 / sum2
    ENDDO


    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN
      sum1 = 0._jprb
      sum2 = 0._jprb

      DO layer = 1, prof(1)%nlayers
        sum1         = sum1 + coef%dpp(layer - 1) * o_tl(layer)
        sum2         = sum2 + coef%dpp(layer - 1) * coef%ostar(layer)
        ow_tl(layer) = sum1 / sum2
      ENDDO

    ELSE
      ow_tl(:) = 0._jprb
    ENDIF


    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN
      sum1 = 0._jprb
      sum2 = 0._jprb

      DO layer = 1, prof(1)%nlayers
        sum1           = sum1 + coef%dpp(layer - 1) * co2_tl(layer)
        sum2           = sum2 + coef%dpp(layer - 1) * coef%co2star(layer)
        co2w_tl(layer) = sum1 / sum2
      ENDDO
    
    ELSE
      co2w_tl(:) = 0._jprb
    ENDIF

    IF (coef%nco2 > 0) THEN
      sum1      = 0._jprb
      sum2      = 0._jprb
      twr_tl(1) = 0._jprb

      DO layer = 2, prof(1)%nlayers
        sum1          = sum1 + coef%dpp(layer - 1) * t_tl(layer - 1)
        sum2          = sum2 + coef%dpp(layer - 1) * coef%tstar(layer - 1)
        twr_tl(layer) = sum1 / sum2
      ENDDO
    ENDIF
    
! End of TL profile calcs
! ATTENTION
!  w_tl(:) = prof_tl(iprof) % q(:)
!5) set predictors for RTTOV-8 options
!--
!5.1 mixed gases
!---

    DO layer = 1, prof(1)%nlayers
      level = layer + 1! NB  raytracing % pathsat(layer,i) is angle at lower boundary of layer
      predictors_tl(iprof)%mixedgas(1, layer) = raytracing_tl%pathsat(layer, iprof)
      predictors_tl(iprof)%mixedgas(2, layer) =      &
         raytracing_tl%pathsat(layer, iprof) * 2._jprb * raytracing%pathsat(layer, iprof)
      predictors_tl(iprof)%mixedgas(3, layer) =      &
         tr_tl(layer) * raytracing%pathsat(layer, iprof) + raytracing_tl%pathsat(layer, iprof) * tr(layer)
      predictors_tl(iprof)%mixedgas(4, layer) = 2._jprb * tr_tl(layer) * predictors(iprof)%mixedgas(3, layer) +      &
         raytracing_tl%pathsat(layer, iprof) * predictors(iprof)%mixedgas(5, layer) ** 2_jpim
      predictors_tl(iprof)%mixedgas(5, layer) = tr_tl(layer)
      predictors_tl(iprof)%mixedgas(6, layer) = 2._jprb * tr_tl(layer) * tr(layer)
      predictors_tl(iprof)%mixedgas(7, layer) =      &
         raytracing_tl%pathsat(layer, iprof) * tw(layer) + tw_tl(layer) * raytracing%pathsat(layer, iprof)
      predictors_tl(iprof)%mixedgas(8, layer) = raytracing_tl%pathsat(layer, iprof) * tw(layer) / tr(layer) +      &
         tw_tl(layer) * raytracing%pathsat(layer, iprof) / tr(layer) -                                            &
         tr_tl(layer) * tw(layer) * raytracing%pathsat(layer, iprof) / tr(layer) ** 2_jpim
      predictors_tl(iprof)%mixedgas(9, layer) =      &
         raytracing_tl%pathsat(layer, iprof) * 0.5_jprb / predictors(iprof)%mixedgas(9, layer)

      IF (layer == 1) THEN
        predictors_tl(iprof)%mixedgas(10, layer) = 0._jprb
      ELSE
        predictors_tl(iprof)%mixedgas(10, layer) =                                                                         &
           raytracing_tl%pathsat(layer, iprof) * 0.5_jprb * tw(layer) ** 0.25_jprb / predictors(iprof)%mixedgas(9, layer) &
            + tw_tl(layer) * 0.25_jprb * predictors(iprof)%mixedgas(9, layer) / tw(layer) ** 0.75_jprb
      ENDIF

!5.2 water vapour lines based on RTIASI
!--------------------------------------
      sec_wr(layer)                               = raytracing%pathsat(layer, iprof) * wr(layer)
      sec_wrwr(layer)                             = sec_wr(layer) * wr(layer)
      sec_wr_tl(layer)                            =      &
         raytracing%pathsat(layer, iprof) * wr_tl(layer) + raytracing_tl%pathsat(layer, iprof) * wr(layer)
      sec_wrwr_tl(layer)                          =      &
         sec_wr_tl(layer) * wr(layer) + predictors(iprof)%watervapour(7, layer) * wr_tl(layer)
      predictors_tl(iprof)%watervapour(:, layer)  = 0._jprb
      predictors_tl(iprof)%watervapour(1, layer)  = 2._jprb * predictors(iprof)%watervapour(7, layer) * sec_wr_tl(layer)
      predictors_tl(iprof)%watervapour(2, layer)  =      &
         raytracing%pathsat(layer, iprof) * ww_tl(layer) + raytracing_tl%pathsat(layer, iprof) * ww(layer)
      predictors_tl(iprof)%watervapour(3, layer)  =                                                              &
         2._jprb * predictors(iprof)%watervapour(2, layer) * raytracing%pathsat(layer, iprof) * ww_tl(layer) +  &
         2._jprb * predictors(iprof)%watervapour(2, layer) * raytracing_tl%pathsat(layer, iprof) * ww(layer)
      predictors_tl(iprof)%watervapour(4, layer)  =      &
         predictors(iprof)%watervapour(7, layer) * dt_tl(layer) + sec_wr_tl(layer) * dt(layer)
      predictors_tl(iprof)%watervapour(5, layer)  =      &
         0.5_jprb * sec_wr_tl(layer) / predictors(iprof)%watervapour(5, layer)
      predictors_tl(iprof)%watervapour(6, layer)  =      &
         0.25_jprb * sec_wr_tl(layer) / predictors(iprof)%watervapour(6, layer) ** 3_jpim
      predictors_tl(iprof)%watervapour(7, layer)  = sec_wr_tl(layer)
      predictors_tl(iprof)%watervapour(8, layer)  = 3._jprb * predictors(iprof)%watervapour(1, layer) * sec_wr_tl(layer)
! NB can we sort this next one out?
      predictors_tl(iprof)%watervapour(9, layer)  =      &
         dtabs(layer) * (sec_wr_tl(layer) * dt(layer) + 2._jprb * predictors(iprof)%watervapour(7, layer) * dt_tl(layer))
      predictors_tl(iprof)%watervapour(10, layer) = predictors(iprof)%watervapour(5, layer) * dt_tl(layer) +      &
         0.5_jprb * dt(layer) * sec_wr_tl(layer) / predictors(iprof)%watervapour(5, layer)
      predictors_tl(iprof)%watervapour(11, layer) =      &
         sec_wrwr_tl(layer) / wwr(layer) - wwr_tl(layer) * sec_wrwr(layer) / wwr(layer) ** 2_jpim
      predictors_tl(iprof)%watervapour(12, layer) =                                                      &
         0.5_jprb * raytracing_tl%pathsat(layer, iprof) / Sqrt(raytracing%pathsat(layer, iprof)) *           &
         (wr(layer) ** 1.5_jprb / wwr(layer)) +                                                         &
         sqrt(raytracing%pathsat(layer, iprof)) * 1.5_jprb * wr_tl(layer) * wr(layer) ** 0.5_jprb / wwr(layer) -  &
         sqrt(raytracing%pathsat(layer, iprof)) * wwr_tl(layer) * wr(layer) ** 1.5_jprb / wwr(layer) ** 2_jpim
!
! predictors_tl % watervapour(12,layer,iprof)  = 1.5 * sec_wr(layer)**0.5 * wr_tl(layer) / wwr(layer) - &
!                                    &  * wr * sec_wr(layer)**0.5 * wwr_tl(layer) / (wwr(layer) * wwr(layer))
!
!5.3 water vapour continuum transmittance based on RTIASI
!--------------------------------------------------------
!

      IF (coef%nwvcont > 0) THEN
        tr_sq(layer)                          = tr(layer) * tr(layer)
        tr_4(layer)                           = tr_sq(layer) * tr_sq(layer)
!predictors_tl % wvcont(:,layer,iprof)  = 0._jprb
        predictors_tl(iprof)%wvcont(1, layer) =      &
           sec_wrwr_tl(layer) / tr(layer) - predictors(iprof)%wvcont(1, layer) * tr_tl(layer) / tr(layer)
        predictors_tl(iprof)%wvcont(2, layer) =      &
           sec_wrwr_tl(layer) / tr_4(layer) - 4._jprb * predictors(iprof)%wvcont(1, layer) * tr_tl(layer) / tr_4(layer)
        predictors_tl(iprof)%wvcont(3, layer) =      &
           sec_wr_tl(layer) / tr(layer) - predictors(iprof)%watervapour(7, layer) * tr_tl(layer) / tr_sq(layer)
        predictors_tl(iprof)%wvcont(4, layer) = sec_wr_tl(layer) / tr_sq(layer) -      &
           2._jprb * predictors(iprof)%watervapour(7, layer) * tr_tl(layer) / (tr_sq(layer) * tr(layer))
      ENDIF

!
!5.4 ozone
!---------

      IF (coef%nozone > 0) THEN
        sec_or(layer)                         = raytracing%pathsat(layer, iprof) * or(layer)
        sec_or_tl(layer)                      =      &
           raytracing_tl%pathsat(layer, iprof) * or(layer) + or_tl(layer) * raytracing%pathsat(layer, iprof)
        predictors_tl(iprof)%ozone(1, layer)  = sec_or_tl(layer)
        predictors_tl(iprof)%ozone(2, layer)  = 0.5_jprb * sec_or_tl(layer) / predictors(iprof)%ozone(2, layer)
        predictors_tl(iprof)%ozone(3, layer)  =                                                         &
           sec_or_tl(layer) * predictors(iprof)%ozone(3, layer) / predictors(iprof)%ozone(1, layer) +  &
           predictors(iprof)%ozone(1, layer) * dto_tl(layer)
        predictors_tl(iprof)%ozone(4, layer)  = 2._jprb * sec_or_tl(layer) * predictors(iprof)%ozone(1, layer)
        predictors_tl(iprof)%ozone(5, layer)  = 0.5_jprb * sec_or_tl(layer) * predictors(iprof)%ozone(3, layer) /      &
           (predictors(iprof)%ozone(1, layer) * predictors(iprof)%ozone(2, layer)) +                                  &
           predictors(iprof)%ozone(2, layer) * dto_tl(layer)
        predictors_tl(iprof)%ozone(6, layer)  =                                                    &
           sec_or_tl(layer) * or(layer) * ow(layer) + or_tl(layer) * sec_or(layer) * ow(layer) +  &
           ow_tl(layer) * sec_or(layer) * or(layer)
        predictors_tl(iprof)%ozone(7, layer)  = predictors_tl(iprof)%ozone(2, layer) * or(layer) / ow(layer) +      &
           or_tl(layer) * predictors(iprof)%ozone(2, layer) / ow(layer) -                                          &
           ow_tl(layer) * predictors(iprof)%ozone(2, layer) * or(layer) / ow(layer) ** 2_jpim
        predictors_tl(iprof)%ozone(8, layer)  = sec_or_tl(layer) * ow(layer) + sec_or(layer) * ow_tl(layer)
        predictors_tl(iprof)%ozone(9, layer)  =                                                           &
           raytracing%pathsat(layer, iprof) * or_tl(layer) * Sqrt(predictors(iprof)%ozone(10, layer)) +  &
           predictors(iprof)%ozone(1, layer) * 0.5_jprb * raytracing%pathsat(layer, iprof) * ow_tl(layer) /   &
           Sqrt(predictors(iprof)%ozone(10, layer)) +                                                    &
           1.5_jprb * raytracing_tl%pathsat(layer, iprof) * or(layer) * Sqrt(predictors(iprof)%ozone(10, layer))
        predictors_tl(iprof)%ozone(10, layer) =      &
           raytracing_tl%pathsat(layer, iprof) * ow(layer) + raytracing%pathsat(layer, iprof) * ow_tl(layer)
        predictors_tl(iprof)%ozone(11, layer) =                                                         &
           2._jprb * ow_tl(layer) * raytracing%pathsat(layer, iprof) * predictors(iprof)%ozone(10, layer) +  &
           2._jprb * raytracing_tl%pathsat(layer, iprof) * ow(layer) * predictors(iprof)%ozone(10, layer)
      ENDIF

!
!5.5 cloud
!---------

      IF (coef%id_sensor == sensor_id_mw) THEN
        IF (opts%rt_mw%clw_data) THEN
          deltac(layer)                               =      &
             0.1820_jprb * 100.0_jprb * coef%dp(layer) / (4.3429_jprb * gravity)
          predictors_tl(iprof)%clw( layer)             = deltac(layer) * prof_tl(iprof)%clw(level) * geom(iprof)%seczen
          predictors_tl(iprof)%clw(2:prof(1)%nlayers) = 0.5_jprb * (predictors_tl(iprof)%clw(2:prof(1)%nlayers) +      &
             deltac(2:prof(1)%nlayers) * prof_tl(iprof)%clw(1:prof(1)%nlevels - 1) * geom(iprof)%seczen)
        ELSE
          DO i = 1, SIZE(predictors)
            predictors_tl(i)%clw = 0._jprb
          ENDDO
        ENDIF
      ENDIF
!
!5.6 carbon dioxide transmittance based on RTIASI
!-------------------------------------------------
!

      IF (coef%nco2 > 0) THEN
        tr_sqrt(layer)                      = Sqrt(tr(layer))
        predictors_tl(iprof)%co2(1, layer)  = raytracing%pathsat(layer, iprof) * co2r_tl(layer) + &
           raytracing_tl%pathsat(layer, iprof) * co2r(layer)
        predictors_tl(iprof)%co2(2, layer)  = 2._jprb * tr_tl(layer) * predictors(iprof)%co2(5, layer)
        predictors_tl(iprof)%co2(3, layer)  = raytracing%pathsat(layer, iprof) * tr_tl(layer) + &
           raytracing_tl%pathsat(layer, iprof) * tr(layer)
        predictors_tl(iprof)%co2(4, layer)  = 2._jprb * tr_tl(layer) * predictors(iprof)%co2(3, layer) + &
           raytracing_tl%pathsat(layer, iprof) * predictors(iprof)%co2(2, layer)
        predictors_tl(iprof)%co2(5, layer)  = tr_tl(layer)
        predictors_tl(iprof)%co2(6, layer)  = raytracing_tl%pathsat(layer, iprof)
        predictors_tl(iprof)%co2(7, layer)  = raytracing%pathsat(layer, iprof) * twr_tl(layer) + &
           raytracing_tl%pathsat(layer, iprof) * twr(layer)
        predictors_tl(iprof)%co2(8, layer)  =      &
           2._jprb * Sqrt(predictors(iprof)%co2(8, layer)) * &
           (raytracing%pathsat(layer, iprof) * co2w_tl(layer) + raytracing_tl%pathsat(layer, iprof) * co2w(layer))
        predictors_tl(iprof)%co2(9, layer)  = 3._jprb * twr(layer) * twr(layer) * twr_tl(layer)
        predictors_tl(iprof)%co2(10, layer) = raytracing%pathsat(layer, iprof) * tr_sqrt(layer) * twr_tl(layer) + &
           0.5_jprb * predictors(iprof)%co2(7, layer) * tr_tl(layer) / tr_sqrt(layer) + &
           raytracing_tl%pathsat(layer, iprof) * twr(layer) * tr_sqrt(layer)
      ENDIF

!5.7  pressure-modulated cell (pmc) changes
!-------------------------------------------

      IF (coef%pmc_shift) THEN
! FWD
! Constants
        Lcel_cm=coef%pmc_lengthcell
!         Tcel=coef%pmc_tempcell
        betaplus1=coef%pmc_betaplus1
        DO ichan = 1, coef%fmv_chn
          Pnom(ichan)=coef%pmc_pnominal(ichan)
          Pcel(ichan)=coef%pmc_ppmc(ichan)
        ENDDO
        nlay=coef%pmc_nlay

! This is on coef levels so pressure is not an active variable in the TL

! nlay (for pmc) may be less than prof(1)%nlayers
        IF (layer .LE. nlay) THEN
! FWD
          acm = raytracing%co2_cm(iprof)/(2._jprb*betaplus1*Lcel_cm)
! TL
          acm_TL = raytracing_TL%co2_cm(iprof)/(2._jprb*betaplus1*Lcel_cm)

          DO ichan=1, coef%fmv_chn
! FWD
            Pcel_Lev= acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim + Pcel(ichan)**2_jpim
            Pnom_LevM1=acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim + Pnom(ichan)**2_jpim
            Pcel_LevM1= acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim + Pcel(ichan)**2_jpim
            Pnom_Lev=acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim + Pnom(ichan)**2_jpim
! TL
! PMC Predictor-1
            Pcel_Lev_TL  = acm_TL*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim                    &
                       +acm*raytracing_TL%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim
            Pnom_LevM1_TL = acm_TL*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim                   &
                       +acm*raytracing_TL%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim
            Pcel_LevM1_TL  = acm_TL*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim                  &
                       +acm*raytracing_TL%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim
            Pnom_Lev_TL = acm_TL*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim                     &
                       +acm*raytracing_TL%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim
            predictors_TL(iprof)%pmc(1,layer,ichan)=                                                                 &
              Pcel_Lev_TL  * Pnom_LevM1/(Pcel_Lev*Pnom_LevM1)                                                      &
            + Pnom_LevM1_TL * Pcel_Lev/(Pcel_Lev*Pnom_LevM1)                                                       &
            - Pcel_LevM1_TL  * Pnom_Lev/(Pcel_LevM1*Pnom_Lev)                                                      &
            - Pnom_Lev_TL * Pcel_LevM1/(Pcel_LevM1*Pnom_Lev)
! PMC Predictor-2 - use layer depth as lower bound for denominator
            predictors_TL(iprof)%pmc(2,layer,ichan)=0._jprb

          ENDDO
        ENDIF

      ENDIF

    ENDDO
! layers
  ENDDO
! profiles

  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_TL', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_setpredictors_8_tl
