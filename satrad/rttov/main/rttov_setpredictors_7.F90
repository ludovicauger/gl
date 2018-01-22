! Description:
!> @file
!!   Calculates v7 predictors.
!!
!> @brief
!!   Calculates v7 predictors.
!!
!! @details
!!   The v7 predictors allow for optional variable O3. Predictors
!!   are also calculated for absorption due to cloud liquid water
!!   for MW simulations.
!!
!!   Various quantities used in the calculations were precalculated
!!   in rttov_profaux.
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
SUBROUTINE rttov_setpredictors_7( &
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
  USE rttov_const, ONLY :  &
        gravity,           &
        sensor_id_mw,      &
        inst_id_ssmis,     &
        inst_id_ssmisz,    &
        inst_id_amsua
  USE yomhook, ONLY : LHOOK, DR_HOOK
  USE parkind1, ONLY : jpim, jprb
!INTF_ON
  IMPLICIT NONE

  TYPE(rttov_options)     , INTENT(IN)    :: opts
  TYPE(rttov_profile)     , INTENT(IN)    :: prof(:)
  TYPE(rttov_coef)        , INTENT(IN)    :: coef
  TYPE(rttov_geometry)    , INTENT(IN)    :: geom(SIZE(prof))
  TYPE(rttov_predictors)  , INTENT(INOUT) :: pred_info
  TYPE(rttov_path_pred)   , INTENT(INOUT) :: predictors(:)
  TYPE(rttov_profile_aux) , INTENT(IN)    :: aux
  TYPE(rttov_raytracing)  , INTENT(IN)    :: raytracing
!INTF_END

  INTEGER(KIND=jpim) :: level, lay, i
  REAL   (KIND=jprb) :: deltac(prof(1)%nlayers)
  REAL   (KIND=jprb) :: ztemp
  REAL   (KIND=jprb) :: sec_or(prof(1)%nlayers), sec_or_sqrt(prof(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wr(prof(1)%nlayers), sec_wr_sqrt(prof(1)%nlayers)
  INTEGER(KIND=jpim) :: nprofiles, nlayers
  REAL   (KIND=jprb) :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_7', 0_jpim, ZHOOK_HANDLE)
  nprofiles = SIZE(prof)
  nlayers = prof(1)%nlayers

! aux% variables are calculated in rttov_profaux

! mixed gases
!---
  IF (coef%id_inst == inst_id_ssmisz .AND.  coef%inczeeman) THEN
    ! The ssmisz instrument ID is for SSMIS coef files containing *only* Zeeman channels
    ! so we only calculate the Zeeman predictors (not the "regular" ones).
    ! This is intended for testing rather than for public coefs.
    DO i = 1, nprofiles
      DO lay = 1, nlayers
          predictors(i)%mixedgas(1, lay) = raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(2, lay) = (300.0_jprb/aux%t_layer(lay, i)) * raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(3, lay) = prof(i)%cosbk**2_jpim * raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(4, lay) = predictors(i)%mixedgas(2, lay) / prof(i)%Be
          predictors(i)%mixedgas(5, lay) = predictors(i)%mixedgas(2, lay) * prof(i)%cosbk**2_jpim
          predictors(i)%mixedgas(6, lay) = raytracing%pathsat(lay, i) / prof(i)%Be
          predictors(i)%mixedgas(7, lay) = predictors(i)%mixedgas(6, lay) / prof(i)%Be
          predictors(i)%mixedgas(8, lay) = prof(i)%Be * raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(9, lay) = prof(i)%Be**3_jpim * raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(10, lay) = predictors(i)%mixedgas(3, lay) * prof(i)%Be
          predictors(i)%mixedgas(11, lay) = predictors(i)%mixedgas(10, lay) * prof(i)%Be
      ENDDO
    ENDDO

  ELSE
    DO i = 1, nprofiles
      DO lay = 1, nlayers
        ! only effective for non-Zeeman chans 1-18,23-24 - coefficient file will have zeros for chan 19-22
        predictors(i)%mixedgas(1, lay)  = raytracing%pathsat(lay, i)
        predictors(i)%mixedgas(2, lay)  = raytracing%pathsat(lay, i) ** 2_jpim
        predictors(i)%mixedgas(3, lay)  = raytracing%pathsat(lay, i) * aux%tr(lay, i)
        predictors(i)%mixedgas(4, lay)  = raytracing%pathsat(lay, i) * aux%tr(lay, i) * aux%tr(lay, i)
        predictors(i)%mixedgas(5, lay)  = aux%tr(lay, i)
        predictors(i)%mixedgas(6, lay)  = aux%tr(lay, i) * aux%tr(lay, i)!tr*tr
        predictors(i)%mixedgas(7, lay)  = raytracing%pathsat(lay, i) * aux%tw(lay, i)
        predictors(i)%mixedgas(8, lay)  = raytracing%pathsat(lay, i) * aux%tw(lay, i) * aux%tr_r(lay, i)
        predictors(i)%mixedgas(9, lay)  = raytracing%pathsat_sqrt(lay, i)
        predictors(i)%mixedgas(10, lay) = raytracing%pathsat_sqrt(lay, i) * aux%tw_4rt(lay, i)
      ENDDO
    ENDDO

    IF (coef%id_inst == inst_id_ssmis .AND. coef%inczeeman) THEN
      DO i = 1, nprofiles
        DO lay = 1, nlayers
          ! SSMIS with Zeeman coefficient file
          ! geomagnetic field variables (Be, cosbk) are part of the user input

          ! only effective for Zeeman chans 19-22 - coefficient file will have zeros for chan 1-18,23-24
          ! NB require prof(i) % Be > 0. (divisor)
          predictors(i)%mixedgas(11, lay) = raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(12, lay) = (300.0_jprb/aux%t_layer(lay, i)) * raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(13, lay) = prof(i)%cosbk**2_jpim * raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(14, lay) = predictors(i)%mixedgas(12, lay) / prof(i)%Be
          predictors(i)%mixedgas(15, lay) = predictors(i)%mixedgas(12, lay) * prof(i)%cosbk**2_jpim
          predictors(i)%mixedgas(16, lay) = raytracing%pathsat(lay, i) / prof(i)%Be
          predictors(i)%mixedgas(17, lay) = predictors(i)%mixedgas(16, lay) / prof(i)%Be
          predictors(i)%mixedgas(18, lay) = prof(i)%Be * raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(19, lay) = prof(i)%Be**3_jpim * raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(20, lay) = predictors(i)%mixedgas(13, lay) * prof(i)%Be
          predictors(i)%mixedgas(21, lay) = predictors(i)%mixedgas(20, lay) * prof(i)%Be
        ENDDO
      ENDDO
    ELSEIF (coef%id_inst == inst_id_amsua .AND. coef%inczeeman) THEN
      ! AMSU-A with Zeeman coefficient file
      ! only effective for Zeeman chan 14 - coefficient file will have zeros for chan 1-13
      ! NB some of YH's original predictors omitted - effectively duplicated by predictors 1-4 above
      DO i = 1, nprofiles
        DO lay = 1, nlayers
          predictors(i)%mixedgas(11, lay) = prof(i)%cosbk ** 2_jpim * raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(12, lay) = prof(i)%Be * raytracing%pathsat(lay, i) ** 2_jpim
          predictors(i)%mixedgas(13, lay) = prof(i)%Be ** 3_jpim * raytracing%pathsat(lay, i)
          predictors(i)%mixedgas(14, lay) = (prof(i)%cosbk * prof(i)%Be * raytracing%pathsat(lay, i)) ** 2_jpim
        ENDDO
      ENDDO
    ENDIF
  ENDIF
! water vapour - numbers in right hand are predictor numbers
! in the reference document for RTTOV7 (science and validation report)
!----------------

  DO i = 1, nprofiles
    sec_wr_sqrt(:) = raytracing%pathsat_sqrt(:, i) * aux%wr_sqrt(:, i)
    sec_wr(:) = sec_wr_sqrt(:)**2_jpim

    DO lay = 1, nlayers
      predictors(i)%watervapour(1, lay)  = sec_wr(lay)                                                           !  7
      predictors(i)%watervapour(2, lay)  = sec_wr_sqrt(lay)                                                      !  5
      predictors(i)%watervapour(3, lay)  = sec_wr(lay) * aux%wr(lay, i) * aux%ww_r(lay, i)                       ! 12
      predictors(i)%watervapour(4, lay)  = sec_wr(lay) * aux%dt(lay, i)                                          !  4
      predictors(i)%watervapour(5, lay)  = sec_wr(lay) * sec_wr(lay)                                             !  1
      predictors(i)%watervapour(6, lay)  = sec_wr_sqrt(lay) * aux%dt(lay, i)                                     ! 11
      predictors(i)%watervapour(7, lay)  = SQRT(predictors(i)%watervapour(2, lay))                               ! 6
      predictors(i)%watervapour(8, lay)  = predictors(i)%watervapour(2, lay) * aux%wr(lay, i) * aux%ww_r(lay, i) ! 13
      predictors(i)%watervapour(9, lay)  = predictors(i)%watervapour(5, lay) * sec_wr(lay)                       ! 8
      predictors(i)%watervapour(10, lay) = predictors(i)%watervapour(9, lay) * sec_wr(lay)                       ! 9
    ENDDO

    DO lay = 1, nlayers
      predictors(i)%watervapour(11, lay) = sec_wr(lay) * aux%dt(lay, i) * ABS(aux%dt(lay, i))                    ! 10
      predictors(i)%watervapour(13, lay) = (raytracing%pathsat(lay, i) * aux%ww(lay, i)) ** 2_jpim               ! 2
      predictors(i)%watervapour(12, lay) = predictors(i)%watervapour(13, lay) ** 2_jpim                          ! 3
      predictors(i)%watervapour(14, lay) = sec_wr(lay) * aux%wr(lay, i) * aux%tr_r(lay, i)                       ! 14
      predictors(i)%watervapour(15, lay) = sec_wr(lay) * aux%wr(lay, i) * aux%tr_r(lay, i) ** 4_jpim
    ENDDO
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
        predictors(i)%ozone(1, lay)  = sec_or(lay)
        predictors(i)%ozone(2, lay)  = sec_or_sqrt(lay)
        predictors(i)%ozone(3, lay)  = sec_or(lay) * aux%dto(lay, i)
        predictors(i)%ozone(4, lay)  = sec_or(lay) * sec_or(lay)
        predictors(i)%ozone(5, lay)  = sec_or_sqrt(lay) * aux%dto(lay, i)
        predictors(i)%ozone(6, lay)  = sec_or(lay) * aux%or(lay, i) * aux%ow(lay, i)
        predictors(i)%ozone(7, lay)  = sec_or_sqrt(lay) * aux%or(lay, i) * aux%ow_r(lay, i)
        predictors(i)%ozone(8, lay)  = sec_or(lay) * aux%ow(lay, i)
        predictors(i)%ozone(9, lay)  = sec_or(lay) * raytracing%pathsat_sqrt(lay, i) * aux%ow_sqrt(lay, i)
        predictors(i)%ozone(10, lay) = raytracing%pathsat(lay, i) * aux%ow(lay, i)
        predictors(i)%ozone(11, lay) = (raytracing%pathsat(lay, i) * aux%ow(lay, i)) ** 2_jpim
      ENDDO
    ENDDO
  ENDIF

!
! cloud
!---------
  IF (coef%id_sensor == sensor_id_mw) THEN
    IF (opts%rt_mw%clw_data) THEN

      pred_info%ncloud = 1

      ztemp = 1.0_jprb / (4.3429_jprb * gravity)

      DO i = 1, nprofiles
        DO lay = 1, prof(1)%nlayers
          ! NB in RTTOV-10, lay 1 is the lay above level 2
          level         = lay + 1
          deltac(lay) = 0.1820_jprb * 100.0_jprb * coef%dp(lay) * ztemp
          predictors(i)%clw(lay) = deltac(lay) * prof(i)%clw(level) * geom(i)%seczen
        ENDDO
      ENDDO

      DO i = 1, nprofiles
        DO lay = 2, prof(1)%nlayers
          level = lay + 1
          predictors(i)%clw(lay) =      &
             0.5_jprb * (predictors(i)%clw(lay) + deltac(lay) * prof(i)%clw(level - 1) * geom(i)%seczen)
        ENDDO
      ENDDO
    ELSE
      DO i = 1, SIZE(predictors)
        predictors(i)%clw(:) = 0._jprb
      ENDDO
      pred_info%ncloud = 0_jpim
    ENDIF
  ENDIF

  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_7', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_setpredictors_7
