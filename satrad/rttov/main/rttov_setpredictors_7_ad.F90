! Description:
!> @file
!!   AD of v7 predictor calculation.
!!
!> @brief
!!   AD of v7 predictor calculation.
!!
!! @param[in]     opts            RTTOV options
!! @param[in]     prof            profiles on coefficient levels
!! @param[in,out] prof_ad         profile increments on coefficient levels
!! @param[in]     geom            RTTOV geometry structure
!! @param[in]     coef            rttov_coef structure
!! @param[in]     aux             RTTOV profile_aux structure
!! @param[in,out] aux_ad          increments in RTTOV profile_aux structure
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
SUBROUTINE rttov_setpredictors_7_ad( &
             opts,          &
             prof,          &
             prof_ad,       &
             geom,          &
             coef,          &
             aux,           &
             aux_ad,        &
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
  USE rttov_const, ONLY :  &
        gravity,           &
        sensor_id_mw,      &
        inst_id_ssmis,     &
        inst_id_ssmisz,    &
        inst_id_amsua
  USE yomhook, ONLY : LHOOK, DR_HOOK
  USE parkind1, ONLY : jpim, jprb
!INTF_ON
  USE rttov_math_mod
  IMPLICIT NONE

  TYPE(rttov_options)     , INTENT(IN)    :: opts
  TYPE(rttov_profile)     , INTENT(IN)    :: prof(:)
  TYPE(rttov_profile)     , INTENT(INOUT) :: prof_ad(:)
  TYPE(rttov_geometry)    , INTENT(IN)    :: geom(:)
  TYPE(rttov_coef)        , INTENT(IN)    :: coef
  TYPE(rttov_profile_aux) , INTENT(IN)    :: aux
  TYPE(rttov_profile_aux) , INTENT(INOUT) :: aux_ad
  TYPE(rttov_path_pred)   , INTENT(IN)    :: predictors(:)
  TYPE(rttov_path_pred)   , INTENT(INOUT) :: predictors_ad(:)
  TYPE(rttov_raytracing)  , INTENT(IN)    :: raytracing
  TYPE(rttov_raytracing)  , INTENT(INOUT) :: raytracing_ad
!INTF_END

  INTEGER(KIND=jpim) :: level, layer, lay, i
  REAL   (KIND=jprb) :: deltac(prof(1)%nlayers)

  REAL   (KIND=jprb) :: sec_wr   (prof(1)%nlayers), sec_wr_sqrt(prof(1)%nlayers) 
  REAL   (KIND=jprb) :: sec_or   (prof(1)%nlayers), sec_or_sqrt(prof(1)%nlayers) 
  REAL   (KIND=jprb) :: sec_or_ad(prof(1)%nlayers), sec_or_sqrt_ad(prof(1)%nlayers) 
  REAL   (KIND=jprb) :: sec_wr_ad(prof(1)%nlayers), sec_wr_sqrt_ad(prof(1)%nlayers) 
  REAL   (KIND=jprb) :: sec_wr_rsqrt(prof(1)%nlayers)

  REAL   (KIND=jprb) :: ztemp
  INTEGER(KIND=jpim) :: nprofiles, nlayers
  REAL   (KIND=jprb) :: ZHOOK_HANDLE

!- End of header --------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_7_AD', 0_jpim, ZHOOK_HANDLE)
  nprofiles = SIZE(prof)
  nlayers = prof(1)%nlayers

  IF (aux%on_coef_levels) raytracing_ad%pathsat = 0._jprb ! zero the COEF copy of pathsat

! cloud
!---------
  IF (coef%id_sensor == sensor_id_mw .AND. opts%rt_mw%clw_data) THEN

    ztemp = 1.0_jprb / (4.3429_jprb * gravity)

    DO layer = 1, prof(1)%nlayers
      deltac(layer) = 0.1820_jprb * 100.0_jprb * coef%dp(layer) * ztemp
    ENDDO

!CDIR NOLOOPCHG

    DO layer = 2, prof(1)%nlayers
      level = layer + 1
      DO i = 1, nprofiles
        prof_ad(i)%clw(level - 1)   =      &
           prof_ad(i)%clw(level - 1) + 0.5_jprb * predictors_ad(i)%clw(layer) * deltac(layer) * geom(i)%seczen
        predictors_ad(i)%clw(layer) = 0.5_jprb * predictors_ad(i)%clw(layer)
      ENDDO
    ENDDO

!CDIR NOLOOPCHG

    DO layer = 1, prof(1)%nlayers
      level = layer + 1
      DO i = 1, nprofiles
        prof_ad(i)%clw(level) = prof_ad(i)%clw(level) + predictors_ad(i)%clw(layer) * deltac(layer) * geom(i)%seczen
      ENDDO
    ENDDO
  ENDIF

!--
! mixed gases
!---

  IF (coef%id_inst == inst_id_ssmisz .AND.  coef%inczeeman) THEN

      ! SSMISZ coefficient file - for testing only
      DO i = 1, nprofiles
        DO lay = 1, nlayers
          predictors_ad(i)%mixedgas(10, lay) = predictors_ad(i)%mixedgas(10, lay) + &
             predictors_ad(i)%mixedgas(11, lay) * prof(i)%Be
          predictors_ad(i)%mixedgas(3, lay) = predictors_ad(i)%mixedgas(3, lay) + &
             predictors_ad(i)%mixedgas(10, lay) * prof(i)%Be

          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             prof(i)%Be ** 3_jpim * predictors_ad(i)%mixedgas(9, lay)
          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             prof(i)%Be * predictors_ad(i)%mixedgas(8, lay)
          predictors_ad(i)%mixedgas(6, lay) = predictors_ad(i)%mixedgas(6, lay) + &
             predictors_ad(i)%mixedgas(7, lay) / prof(i)%Be
          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             predictors_ad(i)%mixedgas(6, lay) / prof(i)%Be
          predictors_ad(i)%mixedgas(2, lay) = predictors_ad(i)%mixedgas(2, lay) + &
             predictors_ad(i)%mixedgas(5, lay) * prof(i)%cosbk ** 2_jpim
          predictors_ad(i)%mixedgas(2, lay) = predictors_ad(i)%mixedgas(2, lay) + &
             predictors_ad(i)%mixedgas(4, lay) / prof(i)%Be

          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             prof(i)%cosbk ** 2_jpim * predictors_ad(i)%mixedgas(3, lay)

          aux_ad%t_layer(lay, i) = &!aux_ad%t_layer(lay, i)
            -(predictors(i)%mixedgas(2, lay) / &
             aux%t_layer(lay, i)) * predictors_ad(i)%mixedgas(2, lay)

          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             (300.0_jprb / aux%t_layer(lay, i)) * predictors_ad(i)%mixedgas(2, lay)
          raytracing_ad%pathsat(lay, i) =  raytracing_ad%pathsat(lay, i) + predictors_ad(i)%mixedgas(1, lay)

          ! Initialise some AD variables which are initialised in the ELSE clause for other instruments
          aux_ad%tr(lay, i) = 0._jprb
          aux_ad%tr_r(lay, i) = 0._jprb
          aux_ad%tw(lay, i) = 0._jprb
          aux_ad%tw_4rt(lay, i) = 0._jprb
          raytracing_ad%pathsat_sqrt(lay, i) = 0._jprb
        ENDDO
      ENDDO

  ELSE
    DO i = 1, nprofiles
      DO lay = 1, nlayers
        ! only effective for non-Zeeman chans 1-18,23-24 - coefficient file will have zeros for chan 19-22
        raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
                                                 predictors_ad(i)%mixedgas(1, lay) + &
          2._jprb * raytracing%pathsat(lay, i) * predictors_ad(i)%mixedgas(2, lay) + &
          aux%tr(lay, i) *                       predictors_ad(i)%mixedgas(3, lay) + &
          aux%tr(lay, i) * aux%tr(lay, i) *      predictors_ad(i)%mixedgas(4, lay) + &
          aux%tw(lay, i) *                       predictors_ad(i)%mixedgas(7, lay) + &
          aux%tw(lay, i) * aux%tr_r(lay, i) *    predictors_ad(i)%mixedgas(8, lay)


        aux_ad%tr(lay, i) = &!aux_ad%tr(lay, i) + &
          raytracing%pathsat(lay, i) *                            predictors_ad(i)%mixedgas(3, lay) + &
          2._jprb * aux%tr(lay, i) * raytracing%pathsat(lay, i) * predictors_ad(i)%mixedgas(4, lay) + &
                                                                  predictors_ad(i)%mixedgas(5, lay) + &
          2._jprb * aux%tr(lay, i) *                              predictors_ad(i)%mixedgas(6, lay)


        aux_ad%tw(lay, i) = &!aux_ad%tw(lay, i) +
          raytracing%pathsat(lay, i) *                    predictors_ad(i)%mixedgas(7, lay) + &
          raytracing%pathsat(lay, i) * aux%tr_r(lay, i) * predictors_ad(i)%mixedgas(8, lay)

        aux_ad%tr_r(lay, i) = &!aux_ad%tr_r(lay, i) + &
          raytracing%pathsat(lay, i) * aux%tw(lay, i) * predictors_ad(i)%mixedgas(8, lay)

        raytracing_ad%pathsat_sqrt(lay, i) = &!raytracing_ad%pathsat_sqrt(lay, i) +
                               predictors_ad(i)%mixedgas(9, lay) + &
          aux%tw_4rt(lay, i) * predictors_ad(i)%mixedgas(10, lay)

        aux_ad%tw_4rt(lay, i) = &!aux_ad%tw_4rt(lay, i) + &
          raytracing%pathsat_sqrt(lay, i) * predictors_ad(i)%mixedgas(10, lay)
      ENDDO
    ENDDO

    IF (coef%id_inst == inst_id_ssmis .AND. coef%inczeeman) THEN
      DO i = 1, nprofiles
        DO lay = 1, nlayers
          ! SSMIS with Zeeman coefficient file
          ! geomagnetic field variables (Be, cosbk) are part of the user input

          ! only effective for Zeeman chans 19-22 - coefficient file will have zeros for chan 1-18,23-24
          ! NB require prof(i) % Be >0. (divisor)

          ! X11 -> X21
          ! only effective for Zeeman chans 19-22 - coefficient file will have zeros for chan 1-18,23-24
          predictors_ad(i)%mixedgas(20, lay) = predictors_ad(i)%mixedgas(20, lay) + &
             predictors_ad(i)%mixedgas(21, lay) * prof(i)%Be
          predictors_ad(i)%mixedgas(13, lay) = predictors_ad(i)%mixedgas(13, lay) + &
             predictors_ad(i)%mixedgas(20, lay) * prof(i)%Be

          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             prof(i)%Be ** 3_jpim * predictors_ad(i)%mixedgas(19, lay)
          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             prof(i)%Be * predictors_ad(i)%mixedgas(18, lay)
          predictors_ad(i)%mixedgas(16, lay) = predictors_ad(i)%mixedgas(16, lay) + &
             predictors_ad(i)%mixedgas(17, lay) / prof(i)%Be
          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             predictors_ad(i)%mixedgas(16, lay) / prof(i)%Be
          predictors_ad(i)%mixedgas(12, lay) = predictors_ad(i)%mixedgas(12, lay) + &
             predictors_ad(i)%mixedgas(15, lay) * prof(i)%cosbk ** 2_jpim
          predictors_ad(i)%mixedgas(12, lay) = predictors_ad(i)%mixedgas(12, lay) + &
             predictors_ad(i)%mixedgas(14, lay) / prof(i)%Be

          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             prof(i)%cosbk ** 2_jpim * predictors_ad(i)%mixedgas(13, lay)

          aux_ad%t_layer(lay, i) = &!aux_ad%t_layer(lay, i)
            -(predictors(i)%mixedgas(12, lay) / &
             aux%t_layer(lay, i)) * predictors_ad(i)%mixedgas(12, lay)

          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             (300.0_jprb / aux%t_layer(lay, i)) * predictors_ad(i)%mixedgas(12, lay)
          raytracing_ad%pathsat(lay, i) =  raytracing_ad%pathsat(lay, i) + predictors_ad(i)%mixedgas(11, lay)
        ENDDO
      ENDDO
    ELSEIF (coef%id_inst == inst_id_amsua .AND. coef%inczeeman) THEN
      ! AMSU-A with Zeeman coefficient file
      ! only effective for Zeeman chan 14 - coefficient file will have zeros for chan 1-13
      ! NB some of YH's original predictors omitted - effectively duplicated by predictors 1-4 above
      DO i = 1, nprofiles
        DO lay = 1, nlayers
          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             prof(i)%cosbk ** 2_jpim * predictors_ad(i)%mixedgas(11, lay)
          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) +     &
             2.0_jprb * prof(i)%Be * raytracing%pathsat(lay, i) * predictors_ad(i)%mixedgas(12, lay)
          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             prof(i)%Be ** 3_jpim * predictors_ad(i)%mixedgas(13, lay)
          raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
             2.0_jprb * (prof(i)%cosbk * prof(i)%Be) ** 2_jpim * &
            raytracing%pathsat(lay, i) * predictors_ad(i)%mixedgas(14, lay)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

! water vapour - numbers in right hand are predictor numbers
! in the reference document for RTTOV7 (science and validation report)
!----------------

  DO i = 1, nprofiles
    sec_wr_sqrt(:) = raytracing%pathsat_sqrt(:, i) * aux%wr_sqrt(:, i)
    sec_wr_rsqrt(:) = raytracing%pathsat_rsqrt(:, i) * aux%wr_rsqrt(:, i)
    sec_wr(:) = sec_wr_sqrt(:)**2_jpim

    DO lay = 1, nlayers
      predictors_ad(i)%watervapour(14, lay) = predictors_ad(i)%watervapour(14, lay) + &
         aux%tr_r(lay, i)**3_jpim * predictors_ad(i)%watervapour(15, lay)

      aux_ad%wr(lay, i) = &!aux_ad%wr(lay, i) + &
         sec_wr(lay) * aux%tr_r(lay, i) *      predictors_ad(i)%watervapour(14, lay) + &
         sec_wr(lay) * aux%ww_r(lay, i) *      predictors_ad(i)%watervapour(3, lay)  + &  !12
         sec_wr_sqrt(lay) * aux%ww_r(lay, i) * predictors_ad(i)%watervapour(8, lay) !13

      aux_ad%tr_r(lay, i) = aux_ad%tr_r(lay, i) + &
         sec_wr(lay) * aux%wr(lay, i) * predictors_ad(i)%watervapour(14, lay) + &
         3._jprb * aux%tr_r(lay, i)**2_jpim * predictors(i)%watervapour(14, lay) * &
                                        predictors_ad(i)%watervapour(15, lay)

      predictors_ad(i)%watervapour(13, lay) = predictors_ad(i)%watervapour(13, lay) + &
         2._jprb * predictors(i)%watervapour(13, lay) * predictors_ad(i)%watervapour(12, lay)  ! 3

      raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
         2._jprb * raytracing%pathsat(lay, i) * aux%ww(lay, i) * aux%ww(lay, i) * & !12
                                        predictors_ad(i)%watervapour(13, lay)

      aux_ad%ww(lay, i) = &!aux_ad%ww(lay, i) + &
         2._jprb * raytracing%pathsat(lay, i)**2_jpim * aux%ww(lay, i) * &
                                        predictors_ad(i)%watervapour(13, lay)  !12

      aux_ad%dt(lay, i) = &!aux_ad%dt(lay, i) + &
         ABS(aux%dt(lay, i)) * sec_wr(lay) * 2._jprb * predictors_ad(i)%watervapour(11, lay) + &      ! 10
         sec_wr(lay) *                                 predictors_ad(i)%watervapour(4, lay)  + & !4
         sec_wr_sqrt(lay) *                            predictors_ad(i)%watervapour(6, lay) !11
   ENDDO

    DO lay = 1, nlayers
      predictors_ad(i)%watervapour(9, lay) = predictors_ad(i)%watervapour(9, lay) + &
         (4._jprb / 3._jprb) * sec_wr(lay) *           predictors_ad(i)%watervapour(10, lay)        ! 9
      predictors_ad(i)%watervapour(5, lay) = predictors_ad(i)%watervapour(5, lay) + &
         1.5_jprb * sec_wr(lay) *                      predictors_ad(i)%watervapour(9, lay)

      sec_wr_ad(lay) = &!sec_wr_ad(lay) + &
                                               predictors_ad(i)%watervapour(1, lay) + &  !  7
        aux%wr(lay, i) * aux%ww_r(lay, i) *    predictors_ad(i)%watervapour(3, lay) + &  ! 12
        aux%dt(lay, i) *                       predictors_ad(i)%watervapour(4, lay) + &  !  4
        2._jprb * sec_wr(lay) *                predictors_ad(i)%watervapour(5, lay) + &  !  1
        ABS(aux%dt(lay, i)) * aux%dt(lay, i) * predictors_ad(i)%watervapour(11, lay)+ &  ! 10
        aux%wr(lay, i) * aux%tr_r(lay, i) *    predictors_ad(i)%watervapour(14, lay)     ! 14

      sec_wr_sqrt_ad(lay) = &!sec_wr_sqrt_ad(lay) + &
                                             predictors_ad(i)%watervapour(2, lay) + &                  !  5
        aux%dt(lay, i) *                     predictors_ad(i)%watervapour(6, lay) + &!11
        0.5_jprb * SQRT(sec_wr_rsqrt(lay)) * predictors_ad(i)%watervapour(7, lay) + &! 6
        aux%wr(lay, i) * aux%ww_r(lay, i) *  predictors_ad(i)%watervapour(8, lay) !13

      aux_ad%ww_r(lay, i) = &!aux_ad%ww_r(lay, i) + &
         sec_wr(lay) * aux%wr(lay, i) *      predictors_ad(i)%watervapour(3, lay) + &!12
         sec_wr_sqrt(lay) * aux%wr(lay, i) * predictors_ad(i)%watervapour(8, lay) ! 13
    ENDDO

    sec_wr_sqrt_ad(:) = sec_wr_sqrt_ad(:) + &
      2._jprb * sec_wr_sqrt(:) * sec_wr_ad(:)

    raytracing_ad%pathsat_sqrt(:, i) = raytracing_ad%pathsat_sqrt(:, i) + &
      sec_wr_sqrt_ad(:) * aux%wr_sqrt(:, i)

    aux_ad%wr_sqrt(:, i) = &!aux_ad%wr_sqrt(:, i) + &
      raytracing%pathsat_sqrt(:, i) * sec_wr_sqrt_ad(:)
  ENDDO

!
! ozone
!---------
! if no input O3 profile, variables or, ow and dto have been set
! to the reference profile values (1, 1, 0)

  IF (coef%nozone > 0) THEN
    DO i = 1, nprofiles
      sec_or_sqrt(:)             = raytracing%pathsat_sqrt(:, i) * aux%or_sqrt(:, i)
      sec_or(:)                  = sec_or_sqrt(:)**2_jpim
      DO lay = 1, prof(1)%nlayers
        predictors_ad(i)%ozone(10, lay) = predictors_ad(i)%ozone(10, lay) + &
           2._jprb * predictors(i)%ozone(10, lay) * predictors_ad(i)%ozone(11, lay)

        raytracing_ad%pathsat(lay, i) = raytracing_ad%pathsat(lay, i) + &
          aux%ow(lay, i) *                    predictors_ad(i)%ozone(10, lay)

        raytracing_ad%pathsat_sqrt(lay, i) = raytracing_ad%pathsat_sqrt(lay, i) + &
          sec_or(lay) * aux%ow_sqrt(lay, i) * predictors_ad(i)%ozone(9, lay)

        aux_ad%ow(lay, i) = &!aux_ad%ow(lay, i) + &
           sec_or(lay) * aux%or(lay, i) * predictors_ad(i)%ozone(6, lay) + &
           sec_or(lay) *                  predictors_ad(i)%ozone(8, lay) + &
           raytracing%pathsat(lay, i) *   predictors_ad(i)%ozone(10, lay)

        sec_or_ad(lay) = &!sec_or_ad(lay) + &
                                                                  predictors_ad(i)%ozone(1, lay) + &
          aux%dto(lay, i) *                                       predictors_ad(i)%ozone(3, lay) + &
          2._jprb * sec_or(lay) *                                 predictors_ad(i)%ozone(4, lay) + &
          aux%or(lay, i) * aux%ow(lay, i) *                       predictors_ad(i)%ozone(6, lay) + &
          aux%ow(lay, i) *                                        predictors_ad(i)%ozone(8, lay) + &
          raytracing%pathsat_sqrt(lay, i) * aux%ow_sqrt(lay, i) * predictors_ad(i)%ozone(9, lay)

        sec_or_sqrt_ad(lay) = &!sec_or_sqrt_ad(lay) + &
                                              predictors_ad(i)%ozone(2, lay) + &
          aux%dto(lay, i) *                   predictors_ad(i)%ozone(5, lay) + &
          aux%or(lay, i) * aux%ow_r(lay, i) * predictors_ad(i)%ozone(7, lay)

        aux_ad%dto(lay, i) = &!aux_ad%dto(lay, i) + &
          sec_or(lay) *      predictors_ad(i)%ozone(3, lay) + &
          sec_or_sqrt(lay) * predictors_ad(i)%ozone(5, lay)

        aux_ad%or(lay, i) = &!aux_ad%or(lay, i) + &
          sec_or(lay) * aux%ow(lay, i) *        predictors_ad(i)%ozone(6, lay) + &
          sec_or_sqrt(lay) * aux%ow_r(lay, i) * predictors_ad(i)%ozone(7, lay)

        aux_ad%ow_r(lay, i) = &!aux_ad%ow_r(lay, i) +
          sec_or_sqrt(lay) * aux%or(lay, i) * predictors_ad(i)%ozone(7, lay)

        aux_ad%ow_sqrt(lay, i) = &!aux_ad%ow_sqrt(lay, i) + &
           sec_or(lay) * raytracing%pathsat_sqrt(lay, i) * predictors_ad(i)%ozone(9, lay)
      ENDDO

      sec_or_sqrt_ad(:) = sec_or_sqrt_ad(:) + &
        2._jprb * sec_or_sqrt(:) * sec_or_ad(:)

      raytracing_ad%pathsat_sqrt(:, i) = raytracing_ad%pathsat_sqrt(:, i) + &
        aux%or_sqrt(:, i) * sec_or_sqrt_ad(:)
      aux_ad%or_sqrt(:, i) = &!aux_ad%or_sqrt(:, i) + &
        raytracing%pathsat_sqrt(:, i) * sec_or_sqrt_ad(:)
    ENDDO
  ENDIF

  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_7_AD', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_setpredictors_7_ad
