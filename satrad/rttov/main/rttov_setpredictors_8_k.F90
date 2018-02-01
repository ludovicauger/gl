! Description:
!> @file
!!   Jacobian of v8 predictor calculation.
!!
!> @brief
!!   Jacobian of v8 predictor calculation.
!!
!! @param[in]     opts            RTTOV options
!! @param[in]     nlayers         number of coefficient layers
!! @param[in]     geom            RTTOV geometry structure
!! @param[in]     chanprof        specifies channels and profiles to simulate
!! @param[in]     prof            profiles on coefficient levels
!! @param[in,out] prof_k          profile increments on coefficient levels
!! @param[in]     coef            rttov_coef structure
!! @param[in]     aux             RTTOV profile_aux structure
!! @param[in]     predictors      predictors
!! @param[in,out] predictors_k    predictor increments
!! @param[in]     raytracing      RTTOV raytracing structure
!! @param[in,out] raytracing_k    raytracing structure increments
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
SUBROUTINE rttov_setpredictors_8_k( &
             opts,         &
             nlayers,      &
             geom,         &
             chanprof,     &
             prof,         &
             prof_k,       &
             coef,         &
             aux,          &
             predictors,   &
             predictors_k, &
             raytracing,   &
             raytracing_k)

  USE rttov_types, ONLY :  &
        rttov_chanprof,    &
        rttov_coef,        &
        rttov_options,     &
        rttov_profile,     &
        rttov_geometry,    &
        rttov_profile_aux, &
        rttov_path_pred,   &
        rttov_raytracing
  USE parkind1, ONLY : jpim
!INTF_OFF
  USE rttov_const, ONLY : gravity, sensor_id_mw
  USE yomhook, ONLY : LHOOK, DR_HOOK
  USE parkind1, ONLY : jprb
!INTF_ON
  IMPLICIT NONE

  TYPE(rttov_options)     , INTENT(IN)    :: opts
  INTEGER(KIND=jpim)      , INTENT(IN)    :: nlayers
  TYPE(rttov_chanprof)    , INTENT(IN)    :: chanprof(:)
  TYPE(rttov_profile)     , INTENT(IN)    :: prof(:)
  TYPE(rttov_profile)     , INTENT(INOUT) :: prof_k(SIZE(chanprof))
  TYPE(rttov_geometry)    , INTENT(IN)    :: geom(SIZE(prof))
  TYPE(rttov_coef)        , INTENT(IN)    :: coef
  TYPE(rttov_profile_aux) , INTENT(IN)    :: aux
  TYPE(rttov_path_pred)   , INTENT(IN)    :: predictors(:)
  TYPE(rttov_path_pred)   , INTENT(INOUT) :: predictors_k(:)
  TYPE(rttov_raytracing)  , INTENT(IN)    :: raytracing
  TYPE(rttov_raytracing)  , INTENT(INOUT) :: raytracing_k
!INTF_END

  INTEGER(KIND=jpim) :: level, layer, i, j, k, iv2lev, iv3lev, iv2lay
! user profile
  REAL   (KIND=jprb) :: t(nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: w(nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: o(nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: co2  (nlayers, SIZE(prof))
! reference profile
  REAL   (KIND=jprb) :: tr   (nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: wr   (nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: or   (nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: co2r (nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: wwr  (nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: twr  (nlayers, SIZE(prof))
! user - reference
  REAL   (KIND=jprb) :: dt   (nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: dtabs(nlayers, SIZE(prof))
! pressure weighted
  REAL   (KIND=jprb) :: tw   (nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: ww   (nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: ow   (nlayers, SIZE(prof))
  REAL   (KIND=jprb) :: co2w (nlayers, SIZE(prof))
! intermediate variables
  REAL   (KIND=jprb) :: sum1, sum2
  REAL   (KIND=jprb) :: deltac    (nlayers                )
  REAL   (KIND=jprb) :: sum2_ww   (nlayers, SIZE(prof)    )
  REAL   (KIND=jprb) :: sum2_wwr  (nlayers, SIZE(prof)    )
  REAL   (KIND=jprb) :: sum2_ow   (nlayers, SIZE(prof)    )
  REAL   (KIND=jprb) :: sum2_twr  (nlayers, SIZE(prof)    )
  REAL   (KIND=jprb) :: sum2_co2w (nlayers, SIZE(prof)    )
  REAL   (KIND=jprb) :: tr_sq     (nlayers, SIZE(prof)    )
  REAL   (KIND=jprb) :: tr_sqrt   (nlayers, SIZE(prof)    )
  REAL   (KIND=jprb) :: tr_4      (nlayers, SIZE(prof)    )
  REAL   (KIND=jprb) :: sec_wrwr  (nlayers, SIZE(prof)    )
  REAL   (KIND=jprb) :: sec_wr    (nlayers, SIZE(prof)    )
! K variables
  REAL   (KIND=jprb) :: t_k       (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: w_k       (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: o_k       (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: co2_k     (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: tr_k      (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: wr_k      (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: or_k      (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: wwr_k     (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: co2r_k    (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: twr_k     (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: dt_k      (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: dto_k     (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: tw_k      (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: ww_k      (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: ow_k      (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: co2w_k    (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: sec_or_k  (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: sec_wr_k  (nlayers, SIZE(chanprof))
  REAL   (KIND=jprb) :: sec_wrwr_k(nlayers, SIZE(chanprof))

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
  INTEGER(KIND=jpim) :: ichan
  INTEGER(KIND=jpim) :: nlay
  REAL   (KIND=jprb) :: acm_K
  REAL   (KIND=jprb) :: Pcel_Lev_K
  REAL   (KIND=jprb) :: Pnom_LevM1_K
  REAL   (KIND=jprb) :: Pcel_LevM1_K
  REAL   (KIND=jprb) :: Pnom_Lev_K

  INTEGER(KIND=jpim) :: nprofiles, nchanprof

  REAL   (KIND=jprb) :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_K', 0_jpim, ZHOOK_HANDLE)
  nprofiles = SIZE(prof)
  nchanprof = SIZE(chanprof)
!-------------------------------------------------------------------------------
! Recompute Direct variables
!-------------------------------------------------------------------------------

  DO j = 1, nprofiles
!1) Profile layer quantities
!-------------------------------------------------------------------------------

    DO layer = 1, prof(1)%nlayers
      level       = layer + 1
      t(layer, j) = (prof(j)%t(level - 1) + prof(j)%t(level)) * 0.5_jprb
      w(layer, j) = (prof(j)%q(level - 1) + prof(j)%q(level)) * 0.5_jprb
    ENDDO

! include surface humidity

    IF (opts%rt_all%use_q2m) THEN
! include surface humidity
      iv3lev = aux%s(j)%nearestlev_surf - 1
      iv2lev = aux%s(j)%nearestlev_surf

      IF (iv2lev <= coef%nlevels) THEN
        iv2lay = iv2lev - 1
        w(iv2lay, j) = (prof(j)%s2m%q + prof(j)%q(iv3lev)) * 0.5_jprb
      ENDIF

    ENDIF

!

    DO layer = 1, prof(1)%nlayers
      level = layer + 1

      IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN
        o(layer, j) = (prof(j)%o3(level - 1) + prof(j)%o3(level)) * 0.5_jprb
      ELSE
        o(layer, j) = 0.0_jprb
      ENDIF

    ENDDO


    DO layer = 1, prof(1)%nlayers
      level = layer + 1

      IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN
        co2(layer, j) = (prof(j)%co2(level - 1) + prof(j)%co2(level)) * 0.5_jprb
      ELSE
        co2(layer, j) = 0.0_jprb
      ENDIF

    ENDDO


!------------------------------------------------------------------------------
!2) calculate deviations from reference profile (layers)
!------------------------------------------------------------------------------
! All assignments 1:prof(1) % nlayers
    dt(:, j)      = t(:, j) - coef%tstar(:)
    dtabs(:, j)   = Abs(dt(:, j))
!------------------------------------------------------------------------------
!3) calculate (profile / reference profile) ratios; tr wr or
! if no input O3 profile, set to reference value (or =1)
!------------------------------------------------------------------------------
! All assignments 1:prof(1) % nlayers
    tr(:, j)      = t(:, j) / coef%tstar(:)
    tr_sq(:, j)   = tr(:, j) * tr(:, j)
    tr_4(:, j)    = tr_sq(:, j) * tr_sq(:, j)
    tr_sqrt(:, j) = Sqrt(tr(:, j))
    wr(:, j)      = w(:, j) / coef%wstar(:)

    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN
      or(:, j) = o(:, j) / coef%ostar(:)
    ELSE
      or(:, j) = 1._jprb
    ENDIF

    IF (coef%nco2 > 0 .AND. opts%rt_ir%co2_data) THEN
      co2r(:, j) = co2(:, j) / coef%co2star(:)
    ELSE
      co2r(:, j) = 1._jprb
    ENDIF

!-------------------------------------------------------------------
! 4. calculate profile / reference profile sums: tw wwr
!--------------------------------------------------------------------
    tw(1, j) = 0._jprb

    DO layer = 2, prof(j)%nlayers
      tw(layer, j) = tw(layer - 1, j) + coef%dpp(layer - 1) * tr(layer - 1, j)
    ENDDO

    sum1 = 0._jprb
    sum2 = 0._jprb

    DO layer = 1, prof(j)%nlayers
      sum1 = sum1 + coef%dpp(layer - 1) * w(layer, j) * t(layer, j)
      sum2 = sum2 + coef%dpp(layer - 1) * coef%wstar(layer) * coef%tstar(layer)
      sum2_wwr(layer, j) = sum2
      wwr(layer, j)      = sum1 / sum2
    ENDDO

    sum1 = 0._jprb
    sum2 = 0._jprb

    DO layer = 1, prof(j)%nlayers
      sum1 = sum1 + coef%dpp(layer - 1) * w(layer, j)
      sum2 = sum2 + coef%dpp(layer - 1) * coef%wstar(layer)
      sum2_ww(layer, j) = sum2
      ww(layer, j)      = sum1 / sum2
    ENDDO


    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN
      sum1 = 0._jprb
      sum2 = 0._jprb

      DO layer = 1, prof(j)%nlayers
        sum1 = sum1 + coef%dpp(layer - 1) * o(layer, j)
        sum2 = sum2 + coef%dpp(layer - 1) * coef%ostar(layer)
        sum2_ow(layer, j) = sum2
        ow(layer, j)      = sum1 / sum2
      ENDDO

    ELSE
      sum2_ow(:, j) = 0._jprb
      ow(:, j)      = 1._jprb
    ENDIF


    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN
      sum1 = 0._jprb
      sum2 = 0._jprb

      DO layer = 1, prof(j)%nlayers
        sum1 = sum1 + coef%dpp(layer - 1) * co2(layer, j)
        sum2 = sum2 + coef%dpp(layer - 1) * coef%co2star(layer)
        sum2_co2w(layer, j) = sum2
        co2w(layer, j)      = sum1 / sum2
      ENDDO
    ELSE
      sum2_co2w(:, j) = 0._jprb
      co2w(:, j)      = 1._jprb
    ENDIF

    IF (coef%nco2 > 0) THEN
      sum1 = 0._jprb
      sum2 = 0._jprb
      sum2_twr(1, j) = 0._jprb
      twr(1, j)      = 1._jprb
      
      DO layer = 2, prof(j)%nlayers
        sum1 = sum1 + coef%dpp(layer - 1) * t(layer - 1, j)
        sum2 = sum2 + coef%dpp(layer - 1) * coef%tstar(layer - 1)
        sum2_twr(layer, j) = sum2
        twr(layer, j)      = sum1 / sum2
      ENDDO
    ENDIF

  ENDDO

!-------------------------------------------------------------------------
! K code
!-------------------------------------------------------------------------
  w_k(:,:)        = 0._jprb
  wr_k(:,:)       = 0._jprb
  ww_k(:,:)       = 0._jprb
  wwr_k(:,:)      = 0._jprb
  sec_wr_k(:,:)   = 0._jprb
  sec_wrwr_k(:,:) = 0._jprb
  dt_k(:,:)       = 0._jprb
  t_k(:,:)        = 0._jprb
  tr_k(:,:)       = 0._jprb
  tw_k(:,:)       = 0._jprb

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

! This is on coef levels so pressure is not an active variable in the K

    DO i = 1, nchanprof
       j = chanprof(i)%prof
       k = chanprof(i)%chan

      DO layer = 1, prof(1)%nlayers
        level=layer+1
! nlay (for pmc) may be less than prof(1)%nlayers
        IF (layer .LE. nlay) THEN
          acm = raytracing%co2_cm(j)/(2._jprb*betaplus1*Lcel_cm)
            Pcel_Lev= acm*raytracing%pathsat(layer,j)*prof(j)%p(level  )**2_jpim + Pcel(k)**2_jpim
            Pnom_LevM1=acm*raytracing%pathsat(layer,j)*prof(j)%p(level-1)**2_jpim + Pnom(k)**2_jpim
            Pcel_LevM1= acm*raytracing%pathsat(layer,j)*prof(j)%p(level-1)**2_jpim + Pcel(k)**2_jpim
            Pnom_Lev=acm*raytracing%pathsat(layer,j)*prof(j)%p(level  )**2_jpim + Pnom(k)**2_jpim
! AD
            Pcel_Lev_K =  0._jprb
            Pnom_LevM1_K = 0._jprb
            Pcel_LevM1_K =  0._jprb
            Pnom_Lev_K = 0._jprb
            acm_K = 0._jprb
! for PMC predictor 2
            predictors_K(i)%pmc(2,layer,k)=0._jprb
! for PMC predictor 1
            Pcel_Lev_K = Pcel_Lev_K                                                    &
            + predictors_K(i)%pmc(1,layer,k) * Pnom_LevM1/(Pcel_Lev*Pnom_LevM1)
            Pnom_LevM1_K = Pnom_LevM1_K                                                  &
            + predictors_K(i)%pmc(1,layer,k) * Pcel_Lev/(Pcel_Lev*Pnom_LevM1)
            Pcel_LevM1_K = Pcel_LevM1_K                                                    &
            - predictors_K(i)%pmc(1,layer,k) * Pnom_Lev/(Pcel_LevM1*Pnom_Lev)
            Pnom_Lev_K = Pnom_Lev_K                                                  &
            - predictors_K(i)%pmc(1,layer,k) * Pcel_LevM1/(Pcel_LevM1*Pnom_Lev)
            predictors_K(i)%pmc(1,layer,k) = 0._jprb

            acm_K = acm_K                                                              &
            + Pnom_Lev_K * raytracing%pathsat(layer,j)*prof(j)%p(level  )**2_jpim
            raytracing_K%pathsat(layer,i) = raytracing_K%pathsat(layer,i)      &
            + Pnom_Lev_K * acm * prof(j)%p(level  )**2_jpim
            prof_K(i)%p(level  ) =  0._jprb
            Pnom_Lev_K = 0._jprb

            acm_K = acm_K                                                              &
            + Pcel_LevM1_K * raytracing%pathsat(layer,j)*prof(j)%p(level-1)**2_jpim
            raytracing_K%pathsat(layer,i) = raytracing_K%pathsat(layer,i)      &
            + Pcel_LevM1_K * acm * prof(j)%p(level-1)**2_jpim
            prof_K(i)%p(level-1) =  0._jprb
            Pcel_LevM1_K = 0._jprb

            acm_K = acm_K                                                              &
            + Pnom_LevM1_K * raytracing%pathsat(layer,j)*prof(j)%p(level-1)**2_jpim
            raytracing_K%pathsat(layer,i) = raytracing_K%pathsat(layer,i)      &
            + Pnom_LevM1_K * acm * prof(j)%p(level-1)**2_jpim
            prof_K(i)%p(level-1) =  0._jprb
            Pnom_LevM1_K = 0._jprb

            acm_K = acm_K                                                              &
            + Pcel_Lev_K * raytracing%pathsat(layer,j)*prof(j)%p(level  )**2_jpim
            raytracing_K%pathsat(layer,i) = raytracing_K%pathsat(layer,i)      &
            + Pcel_Lev_K * acm * prof(j)%p(level  )**2_jpim
            prof_K(i)%p(level-1) =  0._jprb
            Pcel_Lev_K = 0._jprb

            raytracing_K%co2_cm(i) = raytracing_K%co2_cm(i)                    &
            + acm_K/(2._jprb*betaplus1*Lcel_cm)
            acm_K = 0._jprb

        ENDIF
      ENDDO
    ENDDO

  ENDIF


!5.6 CO2
!-------

  IF (coef%nco2 > 0) THEN
    co2r_k(:,:) = 0._jprb
    co2w_k(:,:) = 0._jprb
    twr_k(:,:)  = 0._jprb
    co2_k(:,:)  = 0._jprb

    DO i = 1, nchanprof
      j = chanprof(i)%prof

      DO layer = 1, prof_k(i)%nlayers
        level = layer + 1
        twr_k(layer, i)               =      &
           twr_k(layer, i) + predictors_k(i)%co2(10, layer) * raytracing%pathsat(layer, j) * tr_sqrt(layer, j)
        tr_k(layer, i)                =      &
           tr_k(layer, i) + predictors_k(i)%co2(10, layer) * 0.5_jprb * predictors(j)%co2(7, layer) / tr_sqrt(layer, j)
        raytracing_k%pathsat(layer, i) =     &
           raytracing_k%pathsat(layer, i) + predictors_k(i)%co2(10, layer) * twr(layer, j) * tr_sqrt(layer, j)
        twr_k(layer, i)               = twr_k(layer, i) +                                                     &
           predictors_k(i)%co2(9, layer) * 3._jprb * raytracing%pathsat(layer, j) * predictors(j)%co2(9, layer) /  &
           predictors(j)%co2(7, layer)
        co2w_k(layer, i)              = co2w_k(layer, i) +      &
           2._jprb * raytracing%pathsat(layer, j) * predictors_k(i)%co2(8, layer) * Sqrt(predictors(j)%co2(8, layer))
        raytracing_k%pathsat(layer, i) = raytracing_k%pathsat(layer, i) + &
           2._jprb * co2w(layer, j) * predictors_k(i)%co2(8, layer) * &
           Sqrt(predictors(j)%co2(8, layer))
        twr_k(layer, i)               = twr_k(layer, i) + predictors_k(i)%co2(7, layer) * raytracing%pathsat(layer, j)
        raytracing_k%pathsat(layer, i) =     &
           raytracing_k%pathsat(layer, i) + predictors_k(i)%co2(7, layer) * twr(layer, j)
        raytracing_k%pathsat(layer, i) =     &
           raytracing_k%pathsat(layer, i) + predictors_k(i)%co2(6, layer)
        tr_k(layer, i)                = tr_k(layer, i) + predictors_k(i)%co2(5, layer)
        tr_k(layer, i)                =      &
           tr_k(layer, i) + 2._jprb * predictors_k(i)%co2(4, layer) * predictors(j)%co2(3, layer)
        raytracing_k%pathsat(layer, i) =     &
           raytracing_k%pathsat(layer, i) + predictors_k(i)%co2(4, layer) * predictors(j)%co2(2, layer)
        tr_k(layer, i)                = tr_k(layer, i) + predictors_k(i)%co2(3, layer) * raytracing%pathsat(layer, j)
        raytracing_k%pathsat(layer, i) =     &
           raytracing_k%pathsat(layer, i) + predictors_k(i)%co2(3, layer) * tr(layer, j)
        tr_k(layer, i)                =      &
           tr_k(layer, i) + 2._jprb * predictors_k(i)%co2(2, layer) * predictors(j)%co2(5, layer)
        co2r_k(layer, i)              =      &
           co2r_k(layer, i) + predictors_k(i)%co2(1, layer) * raytracing%pathsat(layer, j)
        raytracing_k%pathsat(layer, i) =     &
           raytracing_k%pathsat(layer, i) + predictors_k(i)%co2(1, layer) * co2r(layer, j)
      ENDDO
! layers
    ENDDO
! channels
  ENDIF
! coefs CO2
!5.5 cloud
!---------

  IF (coef%id_sensor == sensor_id_mw) THEN

    DO layer = 1, prof(1)%nlayers
      deltac(layer) = 0.1820_jprb * 100.0_jprb * coef%dp(layer) / (4.3429_jprb * gravity)
    ENDDO


    DO i = 1, nchanprof
      j = chanprof(i)%prof

      IF (opts%rt_mw%clw_data) THEN

        DO layer = 2, prof_k(i)%nlayers
          level = layer + 1
          prof_k(i)%clw(level - 1)   =      &
             prof_k(i)%clw(level - 1) + 0.5_jprb * predictors_k(i)%clw( layer) * deltac(layer) * geom(j)%seczen
          predictors_k(i)%clw( layer) = 0.5_jprb * predictors_k(i)%clw( layer)
        ENDDO


        DO layer = 1, prof_k(i)%nlayers
          level                = layer + 1
          prof_k(i)%clw(level) = prof_k(i)%clw(level) + predictors_k(i)%clw( layer) * deltac(layer) * geom(j)%seczen
        ENDDO

      ENDIF

    ENDDO

  ENDIF

!5.4 ozone
!---------

  IF (coef%nozone > 0) THEN
    o_k(:,:)      = 0._jprb
    or_k(:,:)     = 0._jprb
    wr_k(:,:)     = 0._jprb
    ow_k(:,:)     = 0._jprb
    dto_k(:,:)    = 0._jprb
    sec_or_k(:,:) = 0._jprb

    DO i = 1, nchanprof
      j = chanprof(i)%prof
! One can pack all ow_k lines in one longer statement
! same for sec_or_k and dto_k

      DO layer = 1, prof_k(i)%nlayers
        level = layer + 1
        ow_k(layer, i)                 = ow_k(layer, i) +      &
           predictors_k(i)%ozone(11, layer) * 2._jprb * raytracing%pathsat(layer, j) * predictors(j)%ozone(10, layer)
        raytracing_k%pathsat(layer, i) = raytracing_k%pathsat(layer, i) +      &
           predictors_k(i)%ozone(11, layer) * 2._jprb * ow(layer, j) * predictors(j)%ozone(10, layer)
        ow_k(layer, i)                 =      &
           ow_k(layer, i) + predictors_k(i)%ozone(10, layer) * raytracing%pathsat(layer, j)
        raytracing_k%pathsat(layer, i) =      &
           raytracing_k%pathsat(layer, i) + predictors_k(i)%ozone(10, layer) * ow(layer, j)
        or_k(layer, i)                 = or_k(layer, i) +                                          &
           predictors_k(i)%ozone(9, layer) * SQRT(raytracing%pathsat(layer, j) * ow(layer, j)) *  &
           raytracing%pathsat(layer, j)
        ow_k(layer, i)                 = ow_k(layer, i) +                                                           &
           predictors_k(i)%ozone(9, layer) * predictors(j)%ozone(1, layer) * 0.5_jprb * raytracing%pathsat(layer, j) /  &
           SQRT(raytracing%pathsat(layer, j) * ow(layer, j))
        raytracing_k%pathsat(layer, i) = raytracing_k%pathsat(layer, i) +      &
           predictors_k(i)%ozone(9, layer) * 1.5_jprb * or(layer, j) * SQRT(predictors(j)%ozone(10, layer))
        or_k(layer, i)                 =      &
           or_k(layer, i) + predictors_k(i)%ozone(8, layer) * predictors(j)%ozone(10, layer)
        ow_k(layer, i)                 =      &
           ow_k(layer, i) + predictors_k(i)%ozone(8, layer) * raytracing%pathsat(layer, j) * or(layer, j)
        raytracing_k%pathsat(layer, i) =      &
           raytracing_k%pathsat(layer, i) + predictors_k(i)%ozone(8, layer) * or(layer, j) * ow(layer, j)
        or_k(layer, i)                 =      &
           or_k(layer, i) + predictors_k(i)%ozone(7, layer) * 1.5_jprb * predictors(j)%ozone(2, layer) / ow(layer, j)
        ow_k(layer, i)                 =      &
           ow_k(layer, i) - predictors_k(i)%ozone(7, layer) * predictors(j)%ozone(7, layer) / ow(layer, j)
        raytracing_k%pathsat(layer, i) = raytracing_k%pathsat(layer, i) +      &
           predictors_k(i)%ozone(7, layer) * 0.5_jprb * or(layer, j) ** 1.5_jprb /      &
           (raytracing%pathsat(layer, j) ** 0.5_jprb * ow(layer, j))
        or_k(layer, i)                 =      &
           or_k(layer, i) + predictors_k(i)%ozone(6, layer) * 2._jprb * predictors(j)%ozone(1, layer) * ow(layer, j)
        ow_k(layer, i)                 =      &
           ow_k(layer, i) + predictors_k(i)%ozone(6, layer) * predictors(j)%ozone(4, layer) / raytracing%pathsat(layer, j)
        raytracing_k%pathsat(layer, i) =      &
           raytracing_k%pathsat(layer, i) + predictors_k(i)%ozone(6, layer) * or(layer, j) ** 2 * ow(layer, j)
        sec_or_k(layer, i)             = sec_or_k(layer, i) +                             &
           predictors_k(i)%ozone(5, layer) * 0.5_jprb * predictors(j)%ozone(3, layer) /  &
           (predictors(j)%ozone(1, layer) * predictors(j)%ozone(2, layer))
        dto_k(layer, i)                =      &
           dto_k(layer, i) + predictors_k(i)%ozone(5, layer) * predictors(j)%ozone(2, layer)
        sec_or_k(layer, i)             =      &
           sec_or_k(layer, i) + predictors_k(i)%ozone(4, layer) * 2._jprb * predictors(j)%ozone(1, layer)
        sec_or_k(layer, i)             = sec_or_k(layer, i) +      &
           predictors_k(i)%ozone(3, layer) * predictors(j)%ozone(3, layer) / predictors(j)%ozone(1, layer)
        dto_k(layer, i)                =      &
           dto_k(layer, i) + predictors_k(i)%ozone(3, layer) * predictors(j)%ozone(1, layer)
        sec_or_k(layer, i)             =      &
           sec_or_k(layer, i) + predictors_k(i)%ozone(2, layer) * 0.5_jprb / predictors(j)%ozone(2, layer)
        sec_or_k(layer, i)             = sec_or_k(layer, i) + predictors_k(i)%ozone(1, layer)
        or_k(layer, i)                 = or_k(layer, i) + sec_or_k(layer, i) * raytracing%pathsat(layer, j)
        raytracing_k%pathsat(layer, i) = raytracing_k%pathsat(layer, i) + sec_or_k(layer, i) * or(layer, j)
      ENDDO
! layers
    ENDDO
! channels
  ENDIF
! Coef O3
!5.3 Water Vapour Continuum based on RTIASI
!------------------------------------------

  IF (coef%nwvcont > 0) THEN

    DO i = 1, nchanprof
      j = chanprof(i)%prof

      DO layer = 1, prof_k(i)%nlayers
        level                = layer + 1
        sec_wr_k(layer, i)   = sec_wr_k(layer, i) + predictors_k(i)%wvcont(4, layer) / tr_sq(layer, j)
        tr_k(layer, i)       = tr_k(layer, i) -      &
           2._jprb * predictors_k(i)%wvcont(4, layer) * predictors(j)%watervapour(7, layer) / (tr_sq(layer, j) * tr(layer, j))
        sec_wr_k(layer, i)   = sec_wr_k(layer, i) + predictors_k(i)%wvcont(3, layer) / tr(layer, j)
        tr_k(layer, i)       =      &
           tr_k(layer, i) - predictors_k(i)%wvcont(3, layer) * predictors(j)%watervapour(7, layer) / tr_sq(layer, j)
        sec_wrwr_k(layer, i) = sec_wrwr_k(layer, i) + predictors_k(i)%wvcont(2, layer) / tr_4(layer, j)
        tr_k(layer, i)       =      &
           tr_k(layer, i) - 4._jprb * predictors_k(i)%wvcont(2, layer) * predictors(j)%wvcont(1, layer) / tr_4(layer, j)
        sec_wrwr_k(layer, i) = sec_wrwr_k(layer, i) + predictors_k(i)%wvcont(1, layer) / tr(layer, j)
        tr_k(layer, i)       =      &
           tr_k(layer, i) - predictors_k(i)%wvcont(1, layer) * predictors(j)%wvcont(1, layer) / tr(layer, j)
      ENDDO

    ENDDO
! channels
  ENDIF
! Coefs WV Cont
!
!5.2 water vapour based on RTIASI
!--------------------------------

  DO i = 1, nchanprof
    j = chanprof(i)%prof

    DO layer = 1, prof_k(i)%nlayers
      level = layer + 1
      sec_wr(layer, j)               = raytracing%pathsat(layer, j) * wr(layer, j)
      sec_wrwr(layer, j)             = sec_wr(layer, j) * wr(layer, j)
      raytracing_k%pathsat(layer, i) = raytracing_k%pathsat(layer, i) +                             &
         predictors_k(i)%watervapour(12, layer) * 0.5_jprb / Sqrt(raytracing%pathsat(layer, j)) *  &
         (wr(layer, j) ** 1.5_jprb / wwr(layer, j))
      wr_k(layer, i)                 = wr_k(layer, i) +                                                                   &
         predictors_k(i)%watervapour(12, layer) * sqrt(raytracing%pathsat(layer, j)) * 1.5_jprb * wr(layer, j) ** 0.5_jprb /  &
         wwr(layer, j)
      wwr_k(layer, i)                = wwr_k(layer, i) -                                                       &
         predictors_k(i)%watervapour(12, layer) * sqrt(raytracing%pathsat(layer, j)) * wr(layer, j) ** 1.5_jprb /  &
         wwr(layer, j) ** 2
      sec_wrwr_k(layer, i)           = sec_wrwr_k(layer, i) + predictors_k(i)%watervapour(11, layer) / wwr(layer, j)
      wwr_k(layer, i)                =      &
         wwr_k(layer, i) - predictors_k(i)%watervapour(11, layer) * sec_wrwr(layer, j) / wwr(layer, j) ** 2_jpim
      dt_k(layer, i)                 =      &
         dt_k(layer, i) + predictors_k(i)%watervapour(10, layer) * predictors(j)%watervapour(5, layer)
      sec_wr_k(layer, i)             = sec_wr_k(layer, i) +      &
         0.5_jprb * predictors_k(i)%watervapour(10, layer) * dt(layer, j) / predictors(j)%watervapour(5, layer)
      sec_wr_k(layer, i)             =      &
         sec_wr_k(layer, i) + predictors_k(i)%watervapour(9, layer) * dtabs(layer, j) * dt(layer, j)
      dt_k(layer, i)                 = dt_k(layer, i) +      &
         2._jprb * predictors_k(i)%watervapour(9, layer) * predictors(j)%watervapour(7, layer) * dtabs(layer, j)
      sec_wr_k(layer, i)             =      &
         sec_wr_k(layer, i) + 3._jprb * predictors_k(i)%watervapour(8, layer) * predictors(j)%watervapour(1, layer)
      sec_wr_k(layer, i)             = sec_wr_k(layer, i) + predictors_k(i)%watervapour(7, layer)
      sec_wr_k(layer, i)             =      &
         sec_wr_k(layer, i) + 0.25_jprb * predictors_k(i)%watervapour(6, layer) / predictors(j)%watervapour(6, layer) ** 3_jpim
      sec_wr_k(layer, i)             =      &
         sec_wr_k(layer, i) + 0.5_jprb * predictors_k(i)%watervapour(5, layer) / predictors(j)%watervapour(5, layer)
      dt_k(layer, i)                 =      &
         dt_k(layer, i) + predictors_k(i)%watervapour(4, layer) * predictors(j)%watervapour(7, layer)
      sec_wr_k(layer, i)             = sec_wr_k(layer, i) + predictors_k(i)%watervapour(4, layer) * dt(layer, j)
      ww_k(layer, i)                 = ww_k(layer, i) +      &
         predictors_k(i)%watervapour(3, layer) * 2._jprb * predictors(j)%watervapour(2, layer) * raytracing%pathsat(layer, j)
      raytracing_k%pathsat(layer, i) = raytracing_k%pathsat(layer, i) +      &
         predictors_k(i)%watervapour(3, layer) * 2._jprb * predictors(j)%watervapour(2, layer) * ww(layer, j)
      ww_k(layer, i)                 =      &
         ww_k(layer, i) + predictors_k(i)%watervapour(2, layer) * raytracing%pathsat(layer, j)
      raytracing_k%pathsat(layer, i) =      &
         raytracing_k%pathsat(layer, i) + predictors_k(i)%watervapour(2, layer) * ww(layer, j)
      sec_wr_k(layer, i)             =      &
         sec_wr_k(layer, i) + 2._jprb * predictors_k(i)%watervapour(1, layer) * predictors(j)%watervapour(7, layer)
      sec_wr_k(layer, i)             = sec_wr_k(layer, i) + sec_wrwr_k(layer, i) * wr(layer, j)
      wr_k(layer, i)                 = wr_k(layer, i) + sec_wrwr_k(layer, i) * predictors(j)%watervapour(7, layer)
      wr_k(layer, i)                 = wr_k(layer, i) + sec_wr_k(layer, i) * raytracing%pathsat(layer, j)
      raytracing_k%pathsat(layer, i) = raytracing_k%pathsat(layer, i) + sec_wr_k(layer, i) * wr(layer, j)
    ENDDO
! layers
  ENDDO
! channels
!5.1 mixed gases
!---------------

  DO i = 1, nchanprof
    j = chanprof(i)%prof

    DO layer = 2, prof(1)%nlayers
      level = layer + 1
! X10
      raytracing_k%pathsat(layer, i) = raytracing_k%pathsat(layer, i) +      &
         predictors_k(i)%mixedgas(10, layer) * 0.5_jprb * tw(layer, j) ** 0.25_jprb / predictors(j)%mixedgas(9, layer)
      tw_k(layer, i)                 = tw_k(layer, i) +      &
         predictors_k(i)%mixedgas(10, layer) * 0.25_jprb * predictors(j)%mixedgas(9, layer) / tw(layer, j) ** 0.75_jprb
    ENDDO

  ENDDO


  DO i = 1, nchanprof
    j = chanprof(i)%prof

    DO layer = 1, prof_k(i)%nlayers
      level = layer + 1
! X9
      raytracing_k%pathsat(layer, i) =      &
         raytracing_k%pathsat(layer, i) + predictors_k(i)%mixedgas(9, layer) * 0.5_jprb / predictors(j)%mixedgas(9, layer)
! X8
      raytracing_k%pathsat(layer, i) =      &
         raytracing_k%pathsat(layer, i) + predictors_k(i)%mixedgas(8, layer) * tw(layer, j) / tr(layer, j)
      tw_k(layer, i)                 =      &
         tw_k(layer, i) + predictors_k(i)%mixedgas(8, layer) * raytracing%pathsat(layer, j) / tr(layer, j)
      tr_k(layer, i)                 = tr_k(layer, i) -      &
         predictors_k(i)%mixedgas(8, layer) * tw(layer, j) * raytracing%pathsat(layer, j) / tr(layer, j) ** 2_jpim
! X7
      raytracing_k%pathsat(layer, i) =      &
         raytracing_k%pathsat(layer, i) + predictors_k(i)%mixedgas(7, layer) * tw(layer, j)
      tw_k(layer, i)                 =      &
         tw_k(layer, i) + predictors_k(i)%mixedgas(7, layer) * raytracing%pathsat(layer, j)
! X6
      tr_k(layer, i)                 =      &
         tr_k(layer, i) + predictors_k(i)%mixedgas(6, layer) * 2._jprb * predictors(j)%mixedgas(5, layer)
! X5
      tr_k(layer, i)                 = tr_k(layer, i) + predictors_k(i)%mixedgas(5, layer)
! X4
      tr_k(layer, i)                 =      &
         tr_k(layer, i) + predictors_k(i)%mixedgas(4, layer) * 2._jprb * predictors(j)%mixedgas(3, layer)
      raytracing_k%pathsat(layer, i) =      &
         raytracing_k%pathsat(layer, i) + predictors_k(i)%mixedgas(4, layer) * predictors(j)%mixedgas(5, layer) ** 2_jpim
! X3
      tr_k(layer, i)                 =      &
         tr_k(layer, i) + predictors_k(i)%mixedgas(3, layer) * raytracing%pathsat(layer, j)
      raytracing_k%pathsat(layer, i) =      &
         raytracing_k%pathsat(layer, i) + predictors_k(i)%mixedgas(3, layer) * tr(layer, j)
! X2
      raytracing_k%pathsat(layer, i) =      &
         raytracing_k%pathsat(layer, i) + predictors_k(i)%mixedgas(2, layer) * 2._jprb * raytracing%pathsat(layer, j)
! X1
      raytracing_k%pathsat(layer, i) = raytracing_k%pathsat(layer, i) + predictors_k(i)%mixedgas(1, layer)
    ENDDO
! layers
  ENDDO
! channels

  DO i = 1, nchanprof
    j = chanprof(i)%prof
!-------------------------------------------------------------------
!   calc K of profile/reference sums
!-------------------------------------------------------------------

    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN
      sum1 = 0._jprb

      DO layer = prof_k(i)%nlayers, 1,  - 1
        sum1            = sum1 + co2w_k(layer, i) / sum2_co2w(layer, j)
        co2_k(layer, i) = co2_k(layer, i) + sum1 * coef%dpp(layer - 1)
      ENDDO
    ENDIF

    IF (coef%nco2 > 0) THEN
      sum1 = 0._jprb

      DO layer = prof_k(i)%nlayers, 2,  - 1
        sum1 = sum1 + twr_k(layer, i) / sum2_twr(layer, j)
        t_k(layer - 1, i) = t_k(layer - 1, i) + sum1 * coef%dpp(layer - 1)
      ENDDO
    ENDIF

!
    sum1 = 0._jprb

    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN

      DO layer = prof_k(i)%nlayers, 1,  - 1
        sum1          = sum1 + ow_k(layer, i) / sum2_ow(layer, j)
        o_k(layer, i) = o_k(layer, i) + sum1 * coef%dpp(layer - 1)
      ENDDO

    ELSE
      o_k(:, i) = 0._jprb
    ENDIF

!
    sum1 = 0._jprb

    DO layer = prof_k(i)%nlayers, 1,  - 1
      sum1          = sum1 + wwr_k(layer, i) / sum2_wwr(layer, j)
      w_k(layer, i) = w_k(layer, i) + sum1 * coef%dpp(layer - 1) * t(layer, j)
      t_k(layer, i) = t_k(layer, i) + sum1 * coef%dpp(layer - 1) * w(layer, j)
    ENDDO

!
    sum1 = 0._jprb

    DO layer = prof_k(i)%nlayers, 1,  - 1
      sum1          = sum1 + ww_k(layer, i) / sum2_ww(layer, j)
      w_k(layer, i) = w_k(layer, i) + sum1 * coef%dpp(layer - 1)
    ENDDO


    DO layer = prof_k(i)%nlayers, 2,  - 1
      tw_k(layer - 1, i) = tw_k(layer - 1, i) + tw_k(layer, i)
      tr_k(layer - 1, i) = tr_k(layer - 1, i) + tw_k(layer, i) * coef%dpp(layer - 1)
    ENDDO

!-------------------------------------------------------------------
!   calc adjoint of profile deviations
!-------------------------------------------------------------------

    DO layer = 1, prof(1)%nlayers

      IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN
        co2_k(layer, i) = co2_k(layer, i) + co2r_k(layer, i) / coef%co2star(layer)
      ENDIF


      IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN
        o_k(layer, i) = o_k(layer, i) + or_k(layer, i) / coef%ostar(layer)
      ENDIF

      w_k(layer, i) = w_k(layer, i) + wr_k(layer, i) / coef%wstar(layer)
      t_k(layer, i) = t_k(layer, i) + tr_k(layer, i) / coef%tstar(layer)

      IF (coef%nozone > 0) t_k(layer, i) = t_k(layer, i) + dto_k(layer, i)

      t_k(layer, i) = t_k(layer, i) + dt_k(layer, i)
    ENDDO

!-------------------------------------------------------------------
!   calc adjoint of profile layer means
!-------------------------------------------------------------------

    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN

      DO level = 2, prof(1)%nlevels
        layer = level - 1
        prof_k(i)%co2(level - 1) = prof_k(i)%co2(level - 1) + 0.5_jprb * co2_k(layer, i)
        prof_k(i)%co2(level)     = prof_k(i)%co2(level) + 0.5_jprb * co2_k(layer, i)
      ENDDO

    ENDIF


    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN

      DO level = 2, prof(1)%nlevels
        layer = level - 1
        prof_k(i)%o3(level - 1) = prof_k(i)%o3(level - 1) + 0.5_jprb * o_k(layer, i)
        prof_k(i)%o3(level)     = prof_k(i)%o3(level) + 0.5_jprb * o_k(layer, i)
      ENDDO

    ENDIF

! include K surface humidity

    IF (opts%rt_all%use_q2m) THEN
      iv2lev = aux%s(j)%nearestlev_surf

      ! It is not immediately obvious that this is correct, but after careful comparison with
      ! the TL one can see that it is.
      DO level = 2, prof(1)%nlevels
        layer = level - 1
        prof_k(i)%q(level - 1) = prof_k(i)%q(level - 1) + 0.5_jprb * w_k(layer, i)

        IF (level == iv2lev) THEN
          iv2lay = iv2lev - 1
          prof_k(i)%s2m%q = prof_k(i)%s2m%q + 0.5_jprb * w_k(iv2lay, i)
        ELSE
          prof_k(i)%q(level) = prof_k(i)%q(level) + 0.5_jprb * w_k(layer, i)
        ENDIF
      ENDDO

    ELSE

      DO level = 2, prof(1)%nlevels
        layer = level - 1
        prof_k(i)%q(level - 1) = prof_k(i)%q(level - 1) + 0.5_jprb * w_k(layer, i)
        prof_k(i)%q(level)     = prof_k(i)%q(level) + 0.5_jprb * w_k(layer, i)
      ENDDO

    ENDIF

    DO level = 2, prof(1)%nlevels
      layer = level - 1
      prof_k(i)%t(level - 1) = prof_k(i)%t(level - 1) + 0.5_jprb * t_k(layer, i)
      prof_k(i)%t(level)     = prof_k(i)%t(level) + 0.5_jprb * t_k(layer, i)
    ENDDO

  ENDDO

! channels
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_K', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_setpredictors_8_k
