! Description:
!> @file
!!   AD of v8 predictor calculation.
!!
!> @brief
!!   AD of v8 predictor calculation.
!!
!! @param[in]     opts            RTTOV options
!! @param[in]     prof            profiles on coefficient levels
!! @param[in,out] prof_ad         profile increments on coefficient levels
!! @param[in]     geom            RTTOV geometry structure
!! @param[in]     coef            rttov_coef structure
!! @param[in]     aux             RTTOV profile_aux structure
!! @param[in]     predictors      predictors
!! @param[in,out] predictors_ad   predictor increments
!! @param[in]     raytracing      RTTOV raytracing structure
!! @param[in,out] raytracing_ad   raytracing structure increments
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
SUBROUTINE rttov_setpredictors_8_ad( &
             opts,          &
             prof,          &
             prof_ad,       &
             geom,          &
             coef,          &
             aux,           &
             predictors,    &
             predictors_ad, &
             raytracing,    &
             raytracing_ad)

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
  TYPE(rttov_profile)     , INTENT(INOUT) :: prof_ad(SIZE(prof))
  TYPE(rttov_geometry)    , INTENT(IN)    :: geom(SIZE(prof))
  TYPE(rttov_coef)        , INTENT(IN)    :: coef
  TYPE(rttov_profile_aux) , INTENT(IN)    :: aux
  TYPE(rttov_path_pred)   , INTENT(IN)    :: predictors(:)
  TYPE(rttov_path_pred)   , INTENT(INOUT) :: predictors_ad(:)
  TYPE(rttov_raytracing)  , INTENT(IN)    :: raytracing
  TYPE(rttov_raytracing)  , INTENT(INOUT) :: raytracing_ad
!INTF_END

  INTEGER(KIND=jpim) :: level, layer, iprof, iv2lev, iv3lev, iv2lay
! user profile
  REAL   (KIND=jprb) :: t(prof(1)%nlayers)
  REAL   (KIND=jprb) :: w(prof(1)%nlayers)
  REAL   (KIND=jprb) :: o(prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2  (prof(1)%nlayers)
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
  REAL   (KIND=jprb) :: sum2_ww    (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sum2_wwr   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sum2_ow    (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sum2_twr   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sum2_co2w  (prof(1)%nlayers)
  REAL   (KIND=jprb) :: tr_sq      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: tr_sqrt    (prof(1)%nlayers)
  REAL   (KIND=jprb) :: tr_4       (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wrwr   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wr     (prof(1)%nlayers)
! AD variables
  REAL   (KIND=jprb) :: t_ad       (prof(1)%nlayers)
  REAL   (KIND=jprb) :: w_ad       (prof(1)%nlayers)
  REAL   (KIND=jprb) :: o_ad       (prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2_ad     (prof(1)%nlayers)
  REAL   (KIND=jprb) :: tr_ad      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: wr_ad      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: or_ad      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: wwr_ad     (prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2r_ad    (prof(1)%nlayers)
  REAL   (KIND=jprb) :: twr_ad     (prof(1)%nlayers)
  REAL   (KIND=jprb) :: dt_ad      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: dto_ad     (prof(1)%nlayers)
  REAL   (KIND=jprb) :: tw_ad      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: ww_ad      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: ow_ad      (prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2w_ad    (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_or_ad  (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wr_ad  (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wrwr_ad(prof(1)%nlayers)
  INTEGER(KIND=jpim) :: nprofiles, nlayers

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
  REAL   (KIND=jprb) :: acm_AD
  REAL   (KIND=jprb) :: Pcel_Lev_AD
  REAL   (KIND=jprb) :: Pnom_LevM1_AD
  REAL   (KIND=jprb) :: Pcel_LevM1_AD
  REAL   (KIND=jprb) :: Pnom_Lev_AD

  REAL   (KIND=jprb) :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------
!-------------------------------------------------------------------------------
! Recompute Direct variables
!-------------------------------------------------------------------------------
!1) Profile layer quantities
!-------------------------------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_AD', 0_jpim, ZHOOK_HANDLE)
  nprofiles = SIZE(prof)
  nlayers = prof(1)%nlayers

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
    dt(:)      = t(:) - coef%tstar(:)
    dtabs(:)   = Abs(dt(:))
!------------------------------------------------------------------------------
!3) calculate (profile / reference profile) ratios; tr wr or
! if no input O3 profile, set to reference value (or =1)
!------------------------------------------------------------------------------
! All assignments 1:prof(1) % nlayers
    tr(:)      = t(:) / coef%tstar(:)
    tr_sq(:)   = tr(:) * tr(:)
    tr_4(:)    = tr_sq(:) * tr_sq(:)
    tr_sqrt(:) = Sqrt(tr(:))
    wr(:)      = w(:) / coef%wstar(:)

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
! 4. calculate profile / reference profile sums: tw wwr
!--------------------------------------------------------------------
    tw(1) = 0.

    DO layer = 2, prof(1)%nlayers
      tw(layer) = tw(layer - 1) + coef%dpp(layer - 1) * tr(layer - 1)
    ENDDO

    sum1 = 0._jprb
    sum2 = 0._jprb

    DO layer = 1, prof(1)%nlayers
      sum1            = sum1 + coef%dpp(layer - 1) * w(layer) * t(layer)
      sum2            = sum2 + coef%dpp(layer - 1) * coef%wstar(layer) * coef%tstar(layer)
      sum2_wwr(layer) = sum2
      wwr(layer)      = sum1 / sum2
    ENDDO

    sum1 = 0._jprb
    sum2 = 0._jprb

    DO layer = 1, prof(1)%nlayers
      sum1           = sum1 + coef%dpp(layer - 1) * w(layer)
      sum2           = sum2 + coef%dpp(layer - 1) * coef%wstar(layer)
      sum2_ww(layer) = sum2
      ww(layer)      = sum1 / sum2
    ENDDO


    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN
      sum1 = 0._jprb
      sum2 = 0._jprb

      DO layer = 1, prof(1)%nlayers
        sum1           = sum1 + coef%dpp(layer - 1) * o(layer)
        sum2           = sum2 + coef%dpp(layer - 1) * coef%ostar(layer)
        sum2_ow(layer) = sum2
        ow(layer)      = sum1 / sum2
      ENDDO

    ELSE
      sum2_ow(:) = 0._jprb
      ow(:)      = 1._jprb
    ENDIF


    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN
      sum1 = 0._jprb
      sum2 = 0._jprb

      DO layer = 1, prof(1)%nlayers
        sum1             = sum1 + coef%dpp(layer - 1) * co2(layer)
        sum2             = sum2 + coef%dpp(layer - 1) * coef%co2star(layer)
        sum2_co2w(layer) = sum2
        co2w(layer)      = sum1 / sum2
      ENDDO
    
    ELSE
      sum2_co2w(:) = 0._jprb
      co2w(:)      = 1._jprb
    ENDIF
    
    IF (coef%nco2 > 0) THEN
      sum1        = 0._jprb
      sum2        = 0._jprb
      sum2_twr(1) = 0._jprb
      twr(1)      = 1._jprb
      
      DO layer = 2, prof(1)%nlayers
        sum1            = sum1 + coef%dpp(layer - 1) * t(layer - 1)
        sum2            = sum2 + coef%dpp(layer - 1) * coef%tstar(layer - 1)
        sum2_twr(layer) = sum2
        twr(layer)      = sum1 / sum2
      ENDDO

    ENDIF
  

!-------------------------------------------------------------------------
! Adjoint code
!-------------------------------------------------------------------------
! DAR - 1:nlayers is seemingly necessary to stop ifort from optimising these lines out at -O3
    w_ad(1:nlayers)        = 0._jprb
    wr_ad(1:nlayers)       = 0._jprb
    ww_ad(1:nlayers)       = 0._jprb
    wwr_ad(1:nlayers)      = 0._jprb
    sec_wr_ad(1:nlayers)   = 0._jprb
    sec_wrwr_ad(1:nlayers) = 0._jprb
    dt_ad(1:nlayers)       = 0._jprb
    t_ad(1:nlayers)        = 0._jprb
    tr_ad(1:nlayers)       = 0._jprb
    tw_ad(1:nlayers)       = 0._jprb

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

! This is on coef levels so pressure is not an active variable in the AD

      DO layer = 1, prof(1)%nlayers
        level=layer+1
! nlay (for pmc) may be less than prof(1)%nlayers
        IF (layer .LE. nlay) THEN
          acm = raytracing%co2_cm(iprof)/(2._jprb*betaplus1*Lcel_cm)
          DO ichan=1, coef%fmv_chn
            Pcel_Lev= acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim + Pcel(ichan)**2_jpim
            Pnom_LevM1=acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim + Pnom(ichan)**2_jpim
            Pcel_LevM1= acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim + Pcel(ichan)**2_jpim
            Pnom_Lev=acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim + Pnom(ichan)**2_jpim
! AD
            Pcel_Lev_AD =  0._jprb
            Pnom_LevM1_AD = 0._jprb
            Pcel_LevM1_AD =  0._jprb
            Pnom_Lev_AD = 0._jprb
            acm_AD = 0._jprb
! for PMC predictor 2
            predictors_AD(iprof)%pmc(2,layer,ichan)=0._jprb
! for PMC predictor 1
            Pcel_Lev_AD = Pcel_Lev_AD                                                    &
            + predictors_AD(iprof)%pmc(1,layer,ichan) * Pnom_LevM1/(Pcel_Lev*Pnom_LevM1)
            Pnom_LevM1_AD = Pnom_LevM1_AD                                                  &
            + predictors_AD(iprof)%pmc(1,layer,ichan) * Pcel_Lev/(Pcel_Lev*Pnom_LevM1)
            Pcel_LevM1_AD = Pcel_LevM1_AD                                                    &
            - predictors_AD(iprof)%pmc(1,layer,ichan) * Pnom_Lev/(Pcel_LevM1*Pnom_Lev)
            Pnom_Lev_AD = Pnom_Lev_AD                                                  &
            - predictors_AD(iprof)%pmc(1,layer,ichan) * Pcel_LevM1/(Pcel_LevM1*Pnom_Lev)
            predictors_AD(iprof)%pmc(1,layer,ichan) = 0._jprb

            acm_AD = acm_AD                                                              &
            + Pnom_Lev_AD * raytracing%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim
            raytracing_AD%pathsat(layer,iprof) = raytracing_AD%pathsat(layer,iprof)      &
            + Pnom_Lev_AD * acm * prof(iprof)%p(level  )**2_jpim
            prof_AD(iprof)%p(level  ) =  0._jprb
            Pnom_Lev_AD = 0._jprb

            acm_AD = acm_AD                                                              &
            + Pcel_LevM1_AD * raytracing%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim
            raytracing_AD%pathsat(layer,iprof) = raytracing_AD%pathsat(layer,iprof)      &
            + Pcel_LevM1_AD * acm * prof(iprof)%p(level-1)**2_jpim
            prof_AD(iprof)%p(level-1) =  0._jprb
            Pcel_LevM1_AD = 0._jprb

            acm_AD = acm_AD                                                              &
            + Pnom_LevM1_AD * raytracing%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim
            raytracing_AD%pathsat(layer,iprof) = raytracing_AD%pathsat(layer,iprof)      &
            + Pnom_LevM1_AD * acm * prof(iprof)%p(level-1)**2_jpim
            prof_AD(iprof)%p(level-1) =  0._jprb
            Pnom_LevM1_AD = 0._jprb

            acm_AD = acm_AD                                                              &
            + Pcel_Lev_AD * raytracing%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim
            raytracing_AD%pathsat(layer,iprof) = raytracing_AD%pathsat(layer,iprof)      &
            + Pcel_Lev_AD * acm * prof(iprof)%p(level  )**2_jpim
            prof_AD(iprof)%p(level-1) =  0._jprb
            Pcel_Lev_AD = 0._jprb

            raytracing_AD%co2_cm(iprof) = raytracing_AD%co2_cm(iprof)                    &
            + acm_AD/(2._jprb*betaplus1*Lcel_cm)
            acm_AD = 0._jprb

          ENDDO
        ENDIF
      ENDDO

      ENDIF
    

!5.6 CO2
!-------

    IF (coef%nco2 > 0) THEN
      co2r_ad(:) = 0._jprb
      co2w_ad(:) = 0._jprb
      twr_ad(:)  = 0._jprb
      co2_ad(:)  = 0._jprb
!

      DO layer = 1, prof(1)%nlayers
        level = layer + 1
        twr_ad(layer)                      =      &
           twr_ad(layer) + predictors_ad(iprof)%co2(10, layer) * raytracing%pathsat(layer, iprof) * tr_sqrt(layer)
        tr_ad(layer)                       =      &
           tr_ad(layer) + predictors_ad(iprof)%co2(10, layer) * 0.5_jprb * predictors(iprof)%co2(7, layer) / tr_sqrt(layer)
        raytracing_ad%pathsat(layer, iprof) =     &
           raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%co2(10, layer) * twr(layer) * tr_sqrt(layer)
        twr_ad(layer)                      = twr_ad(layer) + &
           predictors_ad(iprof)%co2(9, layer) * 3._jprb * raytracing%pathsat(layer, iprof) * &
           predictors(iprof)%co2(9, layer) / predictors(iprof)%co2(7, layer)
        co2w_ad(layer)                     = co2w_ad(layer) + &
           2._jprb * raytracing%pathsat(layer, iprof) * predictors_ad(iprof)%co2(8, layer) * &
           Sqrt(predictors(iprof)%co2(8, layer))
        raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) + &
           2._jprb * co2w(layer) * predictors_ad(iprof)%co2(8, layer) * &
           Sqrt(predictors(iprof)%co2(8, layer))
        twr_ad(layer)                      =      &
           twr_ad(layer) + predictors_ad(iprof)%co2(7, layer) * raytracing%pathsat(layer, iprof)
        raytracing_ad%pathsat(layer, iprof) =     &
           raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%co2(7, layer) * twr(layer)
        raytracing_ad%pathsat(layer, iprof) =     &
           raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%co2(6, layer)
        tr_ad(layer)                       = tr_ad(layer) + predictors_ad(iprof)%co2(5, layer)
        tr_ad(layer)                       =      &
           tr_ad(layer) + 2._jprb * predictors_ad(iprof)%co2(4, layer) * predictors(iprof)%co2(3, layer)
        raytracing_ad%pathsat(layer, iprof) =     &
           raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%co2(4, layer) * predictors(iprof)%co2(2, layer)
        tr_ad(layer)                       =      &
           tr_ad(layer) + predictors_ad(iprof)%co2(3, layer) * raytracing%pathsat(layer, iprof)
        raytracing_ad%pathsat(layer, iprof) =     &
           raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%co2(3, layer) * tr(layer)
        tr_ad(layer)                       =      &
           tr_ad(layer) + 2._jprb * predictors_ad(iprof)%co2(2, layer) * predictors(iprof)%co2(5, layer)
        co2r_ad(layer)                     =      &
           co2r_ad(layer) + predictors_ad(iprof)%co2(1, layer) * raytracing%pathsat(layer, iprof)
        raytracing_ad%pathsat(layer, iprof) =     &
           raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%co2(1, layer) * co2r(layer)
      ENDDO

    ENDIF

!5.5 cloud
!---------

    IF (coef%id_sensor == sensor_id_mw) THEN
      IF (opts%rt_mw%clw_data) THEN

        DO layer = 1, prof(1)%nlayers
          deltac(layer) = 0.1820_jprb * 100.0_jprb * coef%dp(layer) / (4.3429_jprb * gravity)
        ENDDO


        DO layer = 2, prof(1)%nlayers
          level = layer + 1
          prof_ad(iprof)%clw(level - 1)   =      &
             prof_ad(iprof)%clw(level - 1) + 0.5_jprb * predictors_ad(iprof)%clw( layer) * deltac(layer) * geom(iprof)%seczen
          predictors_ad(iprof)%clw( layer) = 0.5_jprb * predictors_ad(iprof)%clw( layer)
        ENDDO


        DO layer = 1, prof(1)%nlayers
          level = layer + 1
          prof_ad(iprof)%clw(level) =      &
             prof_ad(iprof)%clw(level) + predictors_ad(iprof)%clw( layer) * deltac(layer) * geom(iprof)%seczen
        ENDDO

      ENDIF
    ENDIF

!5.4 ozone
!---------

    IF (coef%nozone > 0) THEN
      o_ad(:)      = 0._jprb
      or_ad(:)     = 0._jprb
      wr_ad(:)     = 0._jprb
      ow_ad(:)     = 0._jprb
      dto_ad(:)    = 0._jprb
      sec_or_ad(:) = 0._jprb

      DO layer = 1, prof(1)%nlayers
        level = layer + 1
! One can pack all ow_ad lines in one longer statement
! same for sec_or_ad and dto_ad
        ow_ad(layer)                        = ow_ad(layer) +                                &
           predictors_ad(iprof)%ozone(11, layer) * 2._jprb * raytracing%pathsat(layer, iprof) *  &
           predictors(iprof)%ozone(10, layer)
        raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) +      &
           predictors_ad(iprof)%ozone(11, layer) * 2._jprb * ow(layer) * predictors(iprof)%ozone(10, layer)
        ow_ad(layer)                        =      &
           ow_ad(layer) + predictors_ad(iprof)%ozone(10, layer) * raytracing%pathsat(layer, iprof)
        raytracing_ad%pathsat(layer, iprof) =      &
           raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%ozone(10, layer) * ow(layer)
        or_ad(layer)                        = or_ad(layer) +                                             &
           predictors_ad(iprof)%ozone(9, layer) * SQRT(raytracing%pathsat(layer, iprof) * ow(layer)) *  &
           raytracing%pathsat(layer, iprof)
        ow_ad(layer)                        = ow_ad(layer) +                                  &
           predictors_ad(iprof)%ozone(9, layer) * predictors(iprof)%ozone(1, layer) * 0.5_jprb *  &
           raytracing%pathsat(layer, iprof) / SQRT(raytracing%pathsat(layer, iprof) * ow(layer))
        raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) +      &
           predictors_ad(iprof)%ozone(9, layer) * 1.5_jprb * or(layer) * SQRT(predictors(iprof)%ozone(10, layer))
        or_ad(layer)                        =      &
           or_ad(layer) + predictors_ad(iprof)%ozone(8, layer) * predictors(iprof)%ozone(10, layer)
        ow_ad(layer)                        =      &
           ow_ad(layer) + predictors_ad(iprof)%ozone(8, layer) * raytracing%pathsat(layer, iprof) * or(layer)
        raytracing_ad%pathsat(layer, iprof) =      &
           raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%ozone(8, layer) * or(layer) * ow(layer)
        or_ad(layer)                        =      &
           or_ad(layer) + predictors_ad(iprof)%ozone(7, layer) * 1.5_jprb * predictors(iprof)%ozone(2, layer) / ow(layer)
        ow_ad(layer)                        =      &
           ow_ad(layer) - predictors_ad(iprof)%ozone(7, layer) * predictors(iprof)%ozone(7, layer) / ow(layer)
        raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) +      &
           predictors_ad(iprof)%ozone(7, layer) * 0.5_jprb * or(layer) ** 1.5_jprb /              &
           (raytracing%pathsat(layer, iprof) ** 0.5_jprb * ow(layer))
        or_ad(layer)                        =      &
           or_ad(layer) + predictors_ad(iprof)%ozone(6, layer) * 2._jprb * predictors(iprof)%ozone(1, layer) * ow(layer)
        ow_ad(layer)                        = ow_ad(layer) +      &
           predictors_ad(iprof)%ozone(6, layer) * predictors(iprof)%ozone(4, layer) / raytracing%pathsat(layer, iprof)
        raytracing_ad%pathsat(layer, iprof) =      &
           raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%ozone(6, layer) * or(layer) ** 2 * ow(layer)
        sec_or_ad(layer)                    = sec_or_ad(layer) +                                   &
           predictors_ad(iprof)%ozone(5, layer) * 0.5_jprb * predictors(iprof)%ozone(3, layer) /  &
           (predictors(iprof)%ozone(1, layer) * predictors(iprof)%ozone(2, layer))
        dto_ad(layer)                       =      &
           dto_ad(layer) + predictors_ad(iprof)%ozone(5, layer) * predictors(iprof)%ozone(2, layer)
        sec_or_ad(layer)                    =      &
           sec_or_ad(layer) + predictors_ad(iprof)%ozone(4, layer) * 2._jprb * predictors(iprof)%ozone(1, layer)
        sec_or_ad(layer)                    = sec_or_ad(layer) +      &
           predictors_ad(iprof)%ozone(3, layer) * predictors(iprof)%ozone(3, layer) / predictors(iprof)%ozone(1, layer)
        dto_ad(layer)                       =      &
           dto_ad(layer) + predictors_ad(iprof)%ozone(3, layer) * predictors(iprof)%ozone(1, layer)
        sec_or_ad(layer)                    =      &
           sec_or_ad(layer) + predictors_ad(iprof)%ozone(2, layer) * 0.5_jprb / predictors(iprof)%ozone(2, layer)
        sec_or_ad(layer)                    = sec_or_ad(layer) + predictors_ad(iprof)%ozone(1, layer)
        or_ad(layer)                        = or_ad(layer) + sec_or_ad(layer) * raytracing%pathsat(layer, iprof)
        raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) + sec_or_ad(layer) * or(layer)
      ENDDO

    ENDIF

!5.3 Water Vapour Continuum based on RTIASI
!------------------------------------------

    IF (coef%nwvcont > 0) THEN

      DO layer = 1, prof(1)%nlayers
        level              = layer + 1
        sec_wr_ad(layer)   = sec_wr_ad(layer) + predictors_ad(iprof)%wvcont(4, layer) / tr_sq(layer)
        tr_ad(layer)       = tr_ad(layer) -                                                              &
           2._jprb * predictors_ad(iprof)%wvcont(4, layer) * predictors(iprof)%watervapour(7, layer) /  &
           (tr_sq(layer) * tr(layer))
        sec_wr_ad(layer)   = sec_wr_ad(layer) + predictors_ad(iprof)%wvcont(3, layer) / tr(layer)
        tr_ad(layer)       =      &
           tr_ad(layer) - predictors_ad(iprof)%wvcont(3, layer) * predictors(iprof)%watervapour(7, layer) / tr_sq(layer)
        sec_wrwr_ad(layer) = sec_wrwr_ad(layer) + predictors_ad(iprof)%wvcont(2, layer) / tr_4(layer)
        tr_ad(layer)       = tr_ad(layer) -      &
           4._jprb * predictors_ad(iprof)%wvcont(2, layer) * predictors(iprof)%wvcont(1, layer) / tr_4(layer)
        sec_wrwr_ad(layer) = sec_wrwr_ad(layer) + predictors_ad(iprof)%wvcont(1, layer) / tr(layer)
        tr_ad(layer)       =      &
           tr_ad(layer) - predictors_ad(iprof)%wvcont(1, layer) * predictors(iprof)%wvcont(1, layer) / tr(layer)
      ENDDO

    ENDIF

!
!5.2 water vapour based on RTIASI
!--------------------------------

    DO layer = 1, prof(1)%nlayers
      level = layer + 1
      sec_wr = raytracing%pathsat(layer, iprof) * wr(layer)
      sec_wrwr = sec_wr(layer) * wr(layer)
      raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) +                            &
         predictors_ad(iprof)%watervapour(12, layer) * 0.5_jprb / Sqrt(raytracing%pathsat(layer, iprof)) *  &
         (wr(layer) ** 1.5_jprb / wwr(layer))
      wr_ad(layer)                        = wr_ad(layer) +                                                                   &
         predictors_ad(iprof)%watervapour(12, layer) * sqrt(raytracing%pathsat(layer, iprof)) * 1.5_jprb * wr(layer) ** 0.5_jprb &
          / wwr(layer)
      wwr_ad(layer)                       = wwr_ad(layer) -                                                               &
         predictors_ad(iprof)%watervapour(12, layer) * sqrt(raytracing%pathsat(layer, iprof)) * wr(layer) ** 1.5_jprb /  &
         wwr(layer) ** 2
      sec_wrwr_ad(layer)                  =      &
         sec_wrwr_ad(layer) + predictors_ad(iprof)%watervapour(11, layer) / wwr(layer)
      wwr_ad(layer)                       =      &
         wwr_ad(layer) - predictors_ad(iprof)%watervapour(11, layer) * sec_wrwr(layer) / wwr(layer) ** 2_jpim
      dt_ad(layer)                        =      &
         dt_ad(layer) + predictors_ad(iprof)%watervapour(10, layer) * predictors(iprof)%watervapour(5, layer)
      sec_wr_ad(layer)                    = sec_wr_ad(layer) +      &
         0.5_jprb * predictors_ad(iprof)%watervapour(10, layer) * dt(layer) / predictors(iprof)%watervapour(5, layer)
      sec_wr_ad(layer)                    =      &
         sec_wr_ad(layer) + predictors_ad(iprof)%watervapour(9, layer) * dtabs(layer) * dt(layer)
      dt_ad(layer)                        = dt_ad(layer) +      &
         2.0_jprb * predictors_ad(iprof)%watervapour(9, layer) * predictors(iprof)%watervapour(7, layer) * dtabs(layer)
      sec_wr_ad(layer)                    =      &
         sec_wr_ad(layer) + 3._jprb * predictors_ad(iprof)%watervapour(8, layer) * predictors(iprof)%watervapour(1, layer)
      sec_wr_ad(layer)                    = sec_wr_ad(layer) + predictors_ad(iprof)%watervapour(7, layer)
      sec_wr_ad(layer)                    = sec_wr_ad(layer) +      &
         0.25_jprb * predictors_ad(iprof)%watervapour(6, layer) / predictors(iprof)%watervapour(6, layer) ** 3_jpim
      sec_wr_ad(layer)                    =      &
         sec_wr_ad(layer) + 0.5_jprb * predictors_ad(iprof)%watervapour(5, layer) / predictors(iprof)%watervapour(5, layer)
      dt_ad(layer)                        =      &
         dt_ad(layer) + predictors_ad(iprof)%watervapour(4, layer) * predictors(iprof)%watervapour(7, layer)
      sec_wr_ad(layer)                    = sec_wr_ad(layer) + predictors_ad(iprof)%watervapour(4, layer) * dt(layer)
      ww_ad(layer)                        = ww_ad(layer) +                                            &
         predictors_ad(iprof)%watervapour(3, layer) * 2._jprb * predictors(iprof)%watervapour(2, layer) *  &
         raytracing%pathsat(layer, iprof)
      raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) +      &
         predictors_ad(iprof)%watervapour(3, layer) * 2._jprb * predictors(iprof)%watervapour(2, layer) * ww(layer)
      ww_ad(layer)                        =      &
         ww_ad(layer) + predictors_ad(iprof)%watervapour(2, layer) * raytracing%pathsat(layer, iprof)
      raytracing_ad%pathsat(layer, iprof) =      &
         raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%watervapour(2, layer) * ww(layer)
      sec_wr_ad(layer)                    =      &
         sec_wr_ad(layer) + 2._jprb * predictors_ad(iprof)%watervapour(1, layer) * predictors(iprof)%watervapour(7, layer)
      sec_wr_ad(layer)                    = sec_wr_ad(layer) + sec_wrwr_ad(layer) * wr(layer)
      wr_ad(layer)                        = wr_ad(layer) + sec_wrwr_ad(layer) * predictors(iprof)%watervapour(7, layer)
      wr_ad(layer)                        = wr_ad(layer) + sec_wr_ad(layer) * raytracing%pathsat(layer, iprof)
      raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) + sec_wr_ad(layer) * wr(layer)
    ENDDO

!5.1 mixed gases
!---------------

    DO layer = 2, prof(1)%nlayers
      level = layer + 1
! X10
      raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) +         &
         predictors_ad(iprof)%mixedgas(10, layer) * 0.5_jprb * tw(layer) ** 0.25_jprb /  &
         predictors(iprof)%mixedgas(9, layer)
      tw_ad(layer)                        = tw_ad(layer) +      &
         predictors_ad(iprof)%mixedgas(10, layer) * 0.25_jprb * predictors(iprof)%mixedgas(9, layer) / tw(layer) ** 0.75_jprb
    ENDDO


    DO layer = 1, prof_ad(1)%nlayers
      level = layer + 1
! X9
      raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) +      &
         predictors_ad(iprof)%mixedgas(9, layer) * 0.5_jprb / predictors(iprof)%mixedgas(9, layer)
! X8
      raytracing_ad%pathsat(layer, iprof) =      &
         raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%mixedgas(8, layer) * tw(layer) / tr(layer)
      tw_ad(layer)                        =      &
         tw_ad(layer) + predictors_ad(iprof)%mixedgas(8, layer) * raytracing%pathsat(layer, iprof) / tr(layer)
      tr_ad(layer)                        = tr_ad(layer) -      &
         predictors_ad(iprof)%mixedgas(8, layer) * tw(layer) * raytracing%pathsat(layer, iprof) / tr(layer) ** 2_jpim
! X7
      raytracing_ad%pathsat(layer, iprof) =      &
         raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%mixedgas(7, layer) * tw(layer)
      tw_ad(layer)                        =      &
         tw_ad(layer) + predictors_ad(iprof)%mixedgas(7, layer) * raytracing%pathsat(layer, iprof)
! X6
      tr_ad(layer)                        =      &
         tr_ad(layer) + predictors_ad(iprof)%mixedgas(6, layer) * 2._jprb * predictors(iprof)%mixedgas(5, layer)
! X5
      tr_ad(layer)                        = tr_ad(layer) + predictors_ad(iprof)%mixedgas(5, layer)
! X4
      tr_ad(layer)                        =      &
         tr_ad(layer) + predictors_ad(iprof)%mixedgas(4, layer) * 2._jprb * predictors(iprof)%mixedgas(3, layer)
      raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) +      &
         predictors_ad(iprof)%mixedgas(4, layer) * predictors(iprof)%mixedgas(5, layer) ** 2_jpim
! X3
      tr_ad(layer)                        =      &
         tr_ad(layer) + predictors_ad(iprof)%mixedgas(3, layer) * raytracing%pathsat(layer, iprof)
      raytracing_ad%pathsat(layer, iprof) =      &
         raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%mixedgas(3, layer) * tr(layer)
! X2
      raytracing_ad%pathsat(layer, iprof) = raytracing_ad%pathsat(layer, iprof) +      &
         predictors_ad(iprof)%mixedgas(2, layer) * 2._jprb * raytracing%pathsat(layer, iprof)
! X1
      raytracing_ad%pathsat(layer, iprof) =      &
         raytracing_ad%pathsat(layer, iprof) + predictors_ad(iprof)%mixedgas(1, layer)
    ENDDO

!-------------------------------------------------------------------
!   calc adjoint of profile/reference sums
!-------------------------------------------------------------------

    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN
      sum1 = 0._jprb

      DO layer = prof(1)%nlayers, 1,  - 1
        sum1          = sum1 + co2w_ad(layer) / sum2_co2w(layer)
        co2_ad(layer) = co2_ad(layer) + sum1 * coef%dpp(layer - 1)
      ENDDO
    ENDIF

    IF (coef%nco2 > 0) THEN
      sum1 = 0._jprb

      DO layer = prof(1)%nlayers, 2,  - 1
        sum1            = sum1 + twr_ad(layer) / sum2_twr(layer)
        t_ad(layer - 1) = t_ad(layer - 1) + sum1 * coef%dpp(layer - 1)
      ENDDO
    ENDIF

!
    sum1 = 0._jprb

    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN

      DO layer = prof(1)%nlayers, 1,  - 1
        sum1        = sum1 + ow_ad(layer) / sum2_ow(layer)
        o_ad(layer) = o_ad(layer) + sum1 * coef%dpp(layer - 1)
      ENDDO

    ELSE
      o_ad(:) = 0._jprb
    ENDIF

!
    sum1 = 0._jprb

    DO layer = prof(1)%nlayers, 1,  - 1
      sum1        = sum1 + wwr_ad(layer) / sum2_wwr(layer)
      w_ad(layer) = w_ad(layer) + sum1 * coef%dpp(layer - 1) * t(layer)
      t_ad(layer) = t_ad(layer) + sum1 * coef%dpp(layer - 1) * w(layer)
!    write(48,*) layer, w_ad(layer), sum1, coef % dpp( layer-1 ), t( layer )
    ENDDO

!
    sum1 = 0._jprb

    DO layer = prof(1)%nlayers, 1,  - 1
      sum1        = sum1 + ww_ad(layer) / sum2_ww(layer)
      w_ad(layer) = w_ad(layer) + sum1 * coef%dpp(layer - 1)
    ENDDO


    DO layer = prof(1)%nlayers, 2,  - 1
      tw_ad(layer - 1) = tw_ad(layer - 1) + tw_ad(layer)
      tr_ad(layer - 1) = tr_ad(layer - 1) + tw_ad(layer) * coef%dpp(layer - 1)
    ENDDO

!-------------------------------------------------------------------
!   calc adjoint of profile deviations
!-------------------------------------------------------------------

    DO layer = 1, prof(1)%nlayers

      IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN
        co2_ad(layer) = co2_ad(layer) + co2r_ad(layer) / coef%co2star(layer)
      ENDIF


      IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN
        o_ad(layer) = o_ad(layer) + or_ad(layer) / coef%ostar(layer)
      ENDIF

      w_ad(layer) = w_ad(layer) + wr_ad(layer) / coef%wstar(layer)
      t_ad(layer) = t_ad(layer) + tr_ad(layer) / coef%tstar(layer)
!    write(48,*) layer, w_ad(layer), 'w_ad'

      IF (coef%nozone > 0) t_ad(layer) = t_ad(layer) + dto_ad(layer)

      t_ad(layer) = t_ad(layer) + dt_ad(layer)
    ENDDO

!-------------------------------------------------------------------
!   calc adjoint of profile layer means
!-------------------------------------------------------------------

    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN

      DO level = 2, prof(1)%nlevels
        layer = level - 1
        prof_ad(iprof)%co2(level - 1) = prof_ad(iprof)%co2(level - 1) + 0.5_jprb * co2_ad(layer)
        prof_ad(iprof)%co2(level)     = prof_ad(iprof)%co2(level) + 0.5_jprb * co2_ad(layer)
      ENDDO

    ENDIF


    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN

      DO level = 2, prof(1)%nlevels
        layer = level - 1
        prof_ad(iprof)%o3(level - 1) = prof_ad(iprof)%o3(level - 1) + 0.5_jprb * o_ad(layer)
        prof_ad(iprof)%o3(level)     = prof_ad(iprof)%o3(level) + 0.5_jprb * o_ad(layer)
      ENDDO

    ENDIF


! include adjoint surface humidity

    IF (opts%rt_all%use_q2m) THEN

      ! It is not immediately obvious that this is correct, but after careful comparison with
      ! the TL one can see that it is.
      DO level = 2, prof(1)%nlevels
        layer = level - 1
        prof_ad(iprof)%q(level - 1) = prof_ad(iprof)%q(level - 1) + 0.5_jprb * w_ad(layer)

        IF (level == iv2lev) THEN
          iv2lay = iv2lev - 1
          prof_ad(iprof)%s2m%q = prof_ad(iprof)%s2m%q + 0.5_jprb * w_ad(iv2lay)
        ELSE
          prof_ad(iprof)%q(level) = prof_ad(iprof)%q(level) + 0.5_jprb * w_ad(layer)
        ENDIF
      ENDDO

    ELSE

      DO level = 2, prof(1)%nlevels
        layer = level - 1
        prof_ad(iprof)%q(level - 1) = prof_ad(iprof)%q(level - 1) + 0.5_jprb * w_ad(layer)
        prof_ad(iprof)%q(level)     = prof_ad(iprof)%q(level) + 0.5_jprb * w_ad(layer)
      ENDDO

    ENDIF


    DO level = 2, prof(1)%nlevels
      layer = level - 1
      prof_ad(iprof)%t(level - 1) = prof_ad(iprof)%t(level - 1) + 0.5_jprb * t_ad(layer)
      prof_ad(iprof)%t(level)     = prof_ad(iprof)%t(level) + 0.5_jprb * t_ad(layer)
    ENDDO

  ENDDO

  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_AD', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_setpredictors_8_ad
