! Description:
!> @file
!!   Calculates v8 predictors.
!!
!> @brief
!!   Calculates v8 predictors.
!!
!! @details
!!   The v8 predictors include separate water vapour continuum and
!!   allow for optional variable O3, and CO2. Predictors are also
!!   calculated for absorption due to cloud liquid water for MW
!!   simulations and also for the pressure modulated cell (PMC)
!!   sensor capability.
!!
!!   This subroutine operates on coefficient layers/levels.
!!
!! @param[in]     opts            RTTOV options
!! @param[in]     prof            profiles on coefficient levels
!! @param[in]     geom            RTTOV geometry structure
!! @param[in]     coef            rttov_coef structure
!! @param[in]     aux             RTTOV profile_aux structure
!! @param[in,out] pred_info       top level predictors structure
!! @param[in,out] predictors      calculated predictors
!! @param[in]     raytracing      RTTOV raytracing structure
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
SUBROUTINE rttov_setpredictors_8( &
             opts,       &
             prof,       &
             geom,       &
             coef,       &
             aux,        &
             pred_info,  &
             predictors, &
             raytracing)

  USE rttov_types, ONLY :  &
        rttov_coef,        &
        rttov_options,     &
        rttov_profile,     &
        rttov_geometry,    &
        rttov_profile_aux, &
        rttov_predictors,  &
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
  TYPE(rttov_geometry)    , INTENT(IN)    :: geom(SIZE(prof))
  TYPE(rttov_coef)        , INTENT(IN)    :: coef
  TYPE(rttov_profile_aux) , INTENT(IN)    :: aux
  TYPE(rttov_predictors)  , INTENT(INOUT) :: pred_info
  TYPE(rttov_path_pred)   , INTENT(INOUT) :: predictors(:)
  TYPE(rttov_raytracing)  , INTENT(INOUT) :: raytracing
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
  REAL   (KIND=jprb) :: wwr  (prof(1)%nlayers)
  REAL   (KIND=jprb) :: or   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2r (prof(1)%nlayers)
  REAL   (KIND=jprb) :: twr  (prof(1)%nlayers)
! user - reference
  REAL   (KIND=jprb) :: dt   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: dto  (prof(1)%nlayers)
  REAL   (KIND=jprb) :: dtabs(prof(1)%nlayers)
! pressure weighted
  REAL   (KIND=jprb) :: tw   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: ww   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: ow   (prof(1)%nlayers)
  REAL   (KIND=jprb) :: co2w (prof(1)%nlayers)
! intermediate variables
  REAL   (KIND=jprb) :: sum1, sum2
  REAL   (KIND=jprb) :: deltac  (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_or  (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wr  (prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wrwr(prof(1)%nlayers)
  REAL   (KIND=jprb) :: tr_sq   (prof(1)%nlayers)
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
  REAL   (KIND=jprb) :: Pupper
  REAL   (KIND=jprb) :: Plower
  INTEGER(KIND=jpim) :: ichan
  INTEGER(KIND=jpim) :: i
  INTEGER(KIND=jpim) :: nlay
  
  REAL   (KIND=jprb) :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------
!-------------------------------------------------------------------------------
! 1 profile layer quantities
!-------------------------------------------------------------------------------
! layer N-1 lies between levels N-1 and N
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8', 0_jpim, ZHOOK_HANDLE)
  nprofiles = SIZE(prof)

  DO iprof = 1, nprofiles

    DO layer = 1, prof(1)%nlayers
      level    = layer + 1
      t(layer) = (prof(iprof)%t(level - 1) + prof(iprof)%t(level)) / 2._jprb
      w(layer) = (prof(iprof)%q(level - 1) + prof(iprof)%q(level)) / 2._jprb
    ENDDO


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
! 2 calculate deviations from reference profile (layers)
! if no input O3 profile we still use the input temperature profile for dto
!-----------------------------------------------------------------------------
! All assignments 1:prof(1) % nlayers
    dt(:)    = t(:) - coef%tstar(:)
    dtabs(:) = Abs(dt(:))
    IF (coef%nozone > 0) dto(:) = t(:) - coef%to3star(:)

!------------------------------------------------------------------------------
! 3 calculate (profile / reference profile) ratios; tr wr or co2r
!------------------------------------------------------------------------------
! All assignments 1:prof(1) % nlayers
    tr(:) = t(:) / coef%tstar(:)
    wr(:) = w(:) / coef%wstar(:)
! if no input O3 profile, set to reference value (or =1)

    IF (coef%nozone > 0) THEN
      IF (opts%rt_ir%ozone_data) THEN
        or(:) = o(:) / coef%ostar(:)
      ELSE
        or(:) = 1._jprb
      ENDIF
    ENDIF
    
! if no input CO2 profile, set to reference value (co2r=1)

    IF (coef%nco2 > 0) THEN
      IF (opts%rt_ir%co2_data) THEN
        co2r(:) = co2(:) / coef%co2star(:)
      ELSE
        co2r(:) = 1._jprb
      ENDIF
    ENDIF
    
!------------------------------------------------------------------------------
! 4 calculate profile / reference profile sums: tw ww ow co2w twr
!------------------------------------------------------------------------------
    tw(1) = 0._jprb

    DO layer = 2, prof(1)%nlayers
! cumulate overlying layers (tr relates to same layer as dpp)
! do not need dpp(0) to start
      tw(layer) = tw(layer - 1) + coef%dpp(layer - 1) * tr(layer - 1)
    ENDDO

    sum1 = 0._jprb
    sum2 = 0._jprb
! cumulating overlying layer and the layer itself

    DO layer = 1, prof(1)%nlayers
! cumulate overlying layers (w, wstar relate to layer below dpp)
! need dpp(0) to start
      sum1      = sum1 + coef%dpp(layer - 1) * w(layer)
      sum2      = sum2 + coef%dpp(layer - 1) * coef%wstar(layer)
      ww(layer) = sum1 / sum2
    ENDDO

    sum1 = 0._jprb
    sum2 = 0._jprb

    DO layer = 1, prof(1)%nlayers
      sum1       = sum1 + coef%dpp(layer - 1) * w(layer) * t(layer)
      sum2       = sum2 + coef%dpp(layer - 1) * coef%wstar(layer) * coef%tstar(layer)
      wwr(layer) = sum1 / sum2
    ENDDO

! if no input O3 profile, set to reference value (ow =1)

    IF (opts%rt_ir%ozone_data .AND. coef%nozone > 0) THEN
      sum1 = 0._jprb
      sum2 = 0._jprb

      DO layer = 1, prof(1)%nlayers
! cumulate overlying layers (o, ostar relate to layer below dpp)
! need dpp(0) to start
        sum1      = sum1 + coef%dpp(layer - 1) * o(layer)
        sum2      = sum2 + coef%dpp(layer - 1) * coef%ostar(layer)
        ow(layer) = sum1 / sum2
      ENDDO

    ELSE
      ow(:) = 1._jprb
    ENDIF

! if no input co2 profile, set to reference value (co2w=1) 
! but twr calculation still uses the input temperature profile

    IF (opts%rt_ir%co2_data .AND. coef%nco2 > 0) THEN
      sum1 = 0._jprb
      sum2 = 0._jprb

      DO layer = 1, prof(1)%nlayers
! cumulate overlying layers (co2, co2star relate to layer below dpp)
! need dpp(0) to start
        sum1        = sum1 + coef%dpp(layer - 1) * co2(layer)
        sum2        = sum2 + coef%dpp(layer - 1) * coef%co2star(layer)
        co2w(layer) = sum1 / sum2
      ENDDO

    ELSE
      co2w(:) = 1._jprb
    ENDIF
    
    ! twr only used in CO2 predictors
    IF (coef%nco2 > 0) THEN
      sum1   = 0._jprb
      sum2   = 0._jprb
      twr(1) = 1._jprb
  
      DO layer = 2, prof(1)%nlayers
! cumulate overlying layers (t, tstar relate to same layer as dpp)
! do not need dpp(0) to start
        sum1       = sum1 + coef%dpp(layer - 1) * t(layer - 1)
        sum2       = sum2 + coef%dpp(layer - 1) * coef%tstar(layer - 1)
        twr(layer) = sum1 / sum2
      ENDDO
    ENDIF

!5) set predictors for RTTOV-8 options
!--
!5.1 mixed gases
!---

    DO layer = 1, prof(1)%nlayers
      level = layer + 1! raytracing % pathsat(layer,i) is angle at lower boundary of layer
      tr_sq(layer)                             = tr(layer) * tr(layer)
      predictors(iprof)%mixedgas(1, layer)     = raytracing%pathsat(layer, iprof)
      predictors(iprof)%mixedgas(2, layer)     = raytracing%pathsat(layer, iprof) * raytracing%pathsat(layer, iprof)
      predictors(iprof)%mixedgas(3, layer)     = raytracing%pathsat(layer, iprof) * tr(layer)
      predictors(iprof)%mixedgas(4, layer)     = raytracing%pathsat(layer, iprof) * tr_sq(layer)
      predictors(iprof)%mixedgas(5, layer)     = tr(layer)
      predictors(iprof)%mixedgas(6, layer)     = tr_sq(layer)
      predictors(iprof)%mixedgas(7, layer)     = raytracing%pathsat(layer, iprof) * tw(layer)
      predictors(iprof)%mixedgas(8, layer)     = raytracing%pathsat(layer, iprof) * tw(layer) / tr(layer)
      predictors(iprof)%mixedgas(9, layer)     = raytracing%pathsat(layer, iprof) ** 0.5_jprb
      predictors(iprof)%mixedgas(10, layer)    = raytracing%pathsat(layer, iprof) ** 0.5_jprb * tw(layer) ** 0.25_jprb
!5.2 water vapour line transmittance based on RTIASI but with pred 9 removed
!----------------
      sec_wr(layer)                            = raytracing%pathsat(layer, iprof) * wr(layer)
      sec_wrwr(layer)                          = sec_wr(layer) * wr(layer)
!predictors % watervapour(:,:,iprof) = 0._jprb
      predictors(iprof)%watervapour(1, layer)  = sec_wr(layer) * sec_wr(layer)
      predictors(iprof)%watervapour(2, layer)  = raytracing%pathsat(layer, iprof) * ww(layer)
      predictors(iprof)%watervapour(3, layer)  = (raytracing%pathsat(layer, iprof) * ww(layer)) ** 2_jpim
      predictors(iprof)%watervapour(4, layer)  = sec_wr(layer) * dt(layer)
      predictors(iprof)%watervapour(5, layer)  = Sqrt(sec_wr(layer))
      predictors(iprof)%watervapour(6, layer)  = sec_wr(layer) ** 0.25_jprb
      predictors(iprof)%watervapour(7, layer)  = sec_wr(layer)
      predictors(iprof)%watervapour(8, layer)  = sec_wr(layer) ** 3_jpim
      predictors(iprof)%watervapour(9, layer)  = sec_wr(layer) * dt(layer) * dtabs(layer)
      predictors(iprof)%watervapour(10, layer) = Sqrt(sec_wr(layer)) * dt(layer)
      predictors(iprof)%watervapour(11, layer) = sec_wrwr(layer) / wwr(layer)
      predictors(iprof)%watervapour(12, layer) =      &
         Sqrt(raytracing%pathsat(layer, iprof)) * wr(layer) ** 1.5_jprb / wwr(layer)
!5.3 water vapour continuum transmittance based on RTIASI
!----------------
!

      IF (coef%nwvcont > 0) THEN
!predictors % wvcont(:,:,iprof)  = 0._jprb
        predictors(iprof)%wvcont(1, layer) = sec_wrwr(layer) / tr(layer)
        predictors(iprof)%wvcont(2, layer) = sec_wrwr(layer) / (tr_sq(layer) * tr_sq(layer))
        predictors(iprof)%wvcont(3, layer) = sec_wr(layer) / tr(layer)
        predictors(iprof)%wvcont(4, layer) = sec_wr(layer) / tr_sq(layer)
      ENDIF

!5.4 ozone
!---------
! if no input O3 profile, variables or, ow and dto have been set
! to the reference profile values (1, 1, 0)

      IF (coef%nozone > 0) THEN
        sec_or(layer)                      = or(layer) * raytracing%pathsat(layer, iprof)
        predictors(iprof)%ozone(1, layer)  = sec_or(layer)
        predictors(iprof)%ozone(2, layer)  = Sqrt(sec_or(layer))
        predictors(iprof)%ozone(3, layer)  = sec_or(layer) * dto(layer)
        predictors(iprof)%ozone(4, layer)  = sec_or(layer) * sec_or(layer)
        predictors(iprof)%ozone(5, layer)  = Sqrt(sec_or(layer)) * dto(layer)
        predictors(iprof)%ozone(6, layer)  = sec_or(layer) * or(layer) * ow(layer)
        predictors(iprof)%ozone(7, layer)  = Sqrt(sec_or(layer)) * or(layer) / ow(layer)
        predictors(iprof)%ozone(8, layer)  = sec_or(layer) * ow(layer)
        predictors(iprof)%ozone(9, layer)  = sec_or(layer) * Sqrt(raytracing%pathsat(layer, iprof) * ow(layer))
        predictors(iprof)%ozone(10, layer) = raytracing%pathsat(layer, iprof) * ow(layer)
        predictors(iprof)%ozone(11, layer) =      &
           raytracing%pathsat(layer, iprof) * ow(layer) * raytracing%pathsat(layer, iprof) * ow(layer)
      ENDIF
    ENDDO

!5.5 cloud
!---------

    IF (coef%id_sensor == sensor_id_mw) THEN
      IF (opts%rt_mw%clw_data) THEN

        DO layer = 1, prof(1)%nlayers
  ! NB in RTTOV-10, layer 1 is the layer above level 2
          level = layer + 1
          deltac(layer)                = 0.1820_jprb * 100.0_jprb * coef%dp(layer) / (4.3429_jprb * gravity)
          predictors(iprof)%clw( layer) = deltac(layer) * prof(iprof)%clw(level) * geom(iprof)%seczen
        ENDDO


        DO layer = 2, prof(1)%nlayers
          level = layer + 1
          predictors(iprof)%clw( layer) =      &
             0.5_jprb * (predictors(iprof)%clw( layer) + deltac(layer) * prof(iprof)%clw(level - 1) * geom(iprof)%seczen)
        ENDDO

        pred_info%ncloud = 1
      ELSE
        DO i = 1, SIZE(predictors)
          predictors(i)%clw = 0._jprb
        ENDDO
      ENDIF
    ENDIF

!5.6 carbon dioxide transmittance based on RTIASI
!-------------------------------------------------
!

    IF (coef%nco2 > 0) THEN

      DO layer = 1, prof(1)%nlayers
        level = layer + 1
        predictors(iprof)%co2(1, layer)  = raytracing%pathsat(layer, iprof) * co2r(layer)
        predictors(iprof)%co2(2, layer)  = tr_sq(layer)
        predictors(iprof)%co2(3, layer)  = raytracing%pathsat(layer, iprof) * tr(layer)
        predictors(iprof)%co2(4, layer)  = raytracing%pathsat(layer, iprof) * tr_sq(layer)
        predictors(iprof)%co2(5, layer)  = tr(layer)
        predictors(iprof)%co2(6, layer)  = raytracing%pathsat(layer, iprof)
        predictors(iprof)%co2(7, layer)  = raytracing%pathsat(layer, iprof) * twr(layer)
        predictors(iprof)%co2(8, layer)  = (raytracing%pathsat(layer, iprof) * co2w(layer)) ** 2_jpim
        predictors(iprof)%co2(9, layer)  = twr(layer) * twr(layer) * twr(layer)
        predictors(iprof)%co2(10, layer) = raytracing%pathsat(layer, iprof) * twr(layer) * Sqrt(tr(layer))
      ENDDO

    ENDIF

!5.7  pressure-modulated cell (pmc) changes
!-------------------------------------------
    IF (coef%pmc_shift) THEN

! FROM COEF FILE
! cell length, temperature and air- to self -broadening conversion
      Lcel_cm=coef%pmc_lengthcell
!       Tcel=coef%pmc_tempcell
      betaplus1=coef%pmc_betaplus1

! nominal cell pressure (coef file) and actual cell pressure (user input)
      DO ichan = 1, coef%fmv_chn
        Pnom(ichan)=coef%pmc_pnominal(ichan)
        Pcel(ichan)=coef%pmc_ppmc(ichan)
      ENDDO

! Number of layers (may be less than prof(1)%nlayers) and predictors used 
      nlay=coef%pmc_nlay  
      acm = raytracing%co2_cm(iprof)/(2._jprb*betaplus1*Lcel_cm)

      DO ichan=1, coef%fmv_chn
        DO layer = 1, nlay
          level=layer+1
! PMC Predictor-1
          Pcel_Lev=acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim + Pcel(ichan)**2_jpim
          Pnom_LevM1=acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim + Pnom(ichan)**2_jpim
          Pcel_LevM1=acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level-1)**2_jpim + Pcel(ichan)**2_jpim
          Pnom_Lev=acm*raytracing%pathsat(layer,iprof)*prof(iprof)%p(level  )**2_jpim + Pnom(ichan)**2_jpim

          predictors(iprof)%pmc(1,layer,ichan)=log( (Pcel_Lev*Pnom_LevM1)/(Pcel_LevM1*Pnom_Lev) )

! PMC Predictor-2 - use layer depth as lower bound for denominator
          Pupper=prof(iprof)%p(level-1)
          IF (layer < prof(1)%nlayers) THEN
            Plower=prof(iprof)%p(level+1)
          ELSE
            Plower=prof(iprof)%p(level)
          ENDIF
          IF ( (Pcel(ichan) <= Pupper) .or. (Pcel(ichan) >= Plower) ) THEN
! Denominator goes from bottom of present layer to Pcel
                 predictors(iprof)%pmc(2,layer,ichan) &
                  =(Pcel(ichan)-Pnom(ichan))/(Pcel(ichan)-prof(iprof)%p(level))
          ELSE
! Denominator is the depth of the present layer
                 predictors(iprof)%pmc(2,layer,ichan) &
                  =(Pcel(ichan)-Pnom(ichan))/(prof(iprof)%p(level-1)-prof(iprof)%p(level))
          ENDIF

        ENDDO
      ENDDO
    ENDIF
!
  ENDDO

  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8', 1_jpim, ZHOOK_HANDLE)

END SUBROUTINE rttov_setpredictors_8
