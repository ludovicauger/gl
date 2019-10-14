! Description:
!> @file
!!   TL of v7 predictor calculation.
!!
!> @brief
!!   TL of v7 predictor calculation.
!!
!! @param[in]     opts            RTTOV options
!! @param[in]     prof            profiles on coefficient levels
!! @param[in]     prof_tl         profile perturbations on coefficient levels
!! @param[in]     geom            RTTOV geometry structure
!! @param[in]     coef            rttov_coef structure
!! @param[in]     aux             RTTOV profile_aux structure
!! @param[in]     aux_tl          perturbations in RTTOV profile_aux structure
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
SUBROUTINE rttov_setpredictors_7_tl( &
             opts,          &
             prof,          &
             prof_tl,       &
             geom,          &
             coef,          &
             aux,           &
             aux_tl,        &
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
  TYPE(rttov_profile)     , INTENT(IN)    :: prof_tl(SIZE(prof))
  TYPE(rttov_geometry)    , INTENT(IN)    :: geom(SIZE(prof))
  TYPE(rttov_coef)        , INTENT(IN)    :: coef
  TYPE(rttov_profile_aux) , INTENT(IN)    :: aux
  TYPE(rttov_profile_aux) , INTENT(IN)    :: aux_tl
  TYPE(rttov_path_pred)   , INTENT(IN)    :: predictors(:)
  TYPE(rttov_path_pred)   , INTENT(INOUT) :: predictors_tl(:)
  TYPE(rttov_raytracing)  , INTENT(IN)    :: raytracing
  TYPE(rttov_raytracing)  , INTENT(IN)    :: raytracing_tl
!INTF_END

  INTEGER(KIND=jpim) :: level, lay, i
  REAL   (KIND=jprb) :: deltac(prof(1)%nlayers)

  REAL   (KIND=jprb) :: sec_wr   (prof(1)%nlayers), sec_wr_sqrt(prof(1)%nlayers) 
  REAL   (KIND=jprb) :: sec_or   (prof(1)%nlayers), sec_or_sqrt(prof(1)%nlayers) 
  REAL   (KIND=jprb) :: sec_or_tl(prof(1)%nlayers), sec_or_sqrt_tl(prof(1)%nlayers) 
  REAL   (KIND=jprb) :: sec_wr_tl(prof(1)%nlayers), sec_wr_sqrt_tl(prof(1)%nlayers) 
  REAL   (KIND=jprb) :: sec_wr_rsqrt(prof(1)%nlayers)

  INTEGER(KIND=jpim) :: nprofiles, nlayers
  REAL   (KIND=jprb) :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------
! layer number agrees with the level number of its upper boundary
! layer N-1 lies between levels N-1 and N
! profile layer quantities
! Direct variables
!CDIR NOLOOPCHG
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_7_TL', 0_jpim, ZHOOK_HANDLE)
  nprofiles = SIZE(prof)
  nlayers = prof(1)%nlayers

! aux% variables are calculated in rttov_profaux

!--
! mixed gases
!---
  IF (coef%id_inst == inst_id_ssmisz .AND.  coef%inczeeman) THEN

      ! SSMISZ coefficient file - for testing only
      DO i = 1, nprofiles
        DO lay = 1, nlayers
           predictors_tl(i)%mixedgas(1, lay)  = raytracing_tl%pathsat(lay, i)
           predictors_tl(i)%mixedgas(2, lay)  =  - (predictors(i)%mixedgas(2, lay) / &
             aux%t_layer(lay, i)) * aux_tl%t_layer(lay, i) +      &
              (300.0_jprb / aux%t_layer(lay, i)) * raytracing_tl%pathsat(lay, i)
           predictors_tl(i)%mixedgas(3, lay)  = prof(i)%cosbk ** 2_jpim * raytracing_tl%pathsat(lay, i)
           predictors_tl(i)%mixedgas(4, lay)  = predictors_tl(i)%mixedgas(2, lay) / prof(i)%Be
           predictors_tl(i)%mixedgas(5, lay)  = predictors_tl(i)%mixedgas(2, lay) * prof(i)%cosbk ** 2_jpim
           predictors_tl(i)%mixedgas(6, lay)  = raytracing_tl%pathsat(lay, i) / prof(i)%Be
           predictors_tl(i)%mixedgas(7, lay)  = predictors_tl(i)%mixedgas(6, lay) / prof(i)%Be
           predictors_tl(i)%mixedgas(8, lay)  = prof(i)%Be * raytracing_tl%pathsat(lay, i)
           predictors_tl(i)%mixedgas(9, lay)  = prof(i)%Be ** 3_jpim * raytracing_tl%pathsat(lay, i)
           predictors_tl(i)%mixedgas(10, lay) = predictors_tl(i)%mixedgas(3, lay) * prof(i)%Be
           predictors_tl(i)%mixedgas(11, lay) = predictors_tl(i)%mixedgas(10, lay) * prof(i)%Be
         ENDDO
      ENDDO

  ELSE
    DO i = 1, nprofiles
      DO lay = 1, nlayers
        ! only effective for non-Zeeman chans 1-18,23-24 - coefficient file will have zeros for chan 19-22
        predictors_tl(i)%mixedgas(1, lay)  = raytracing_tl%pathsat(lay, i)
        predictors_tl(i)%mixedgas(2, lay)  = 2._jprb * raytracing_tl%pathsat(lay, i) * raytracing%pathsat(lay, i)
        predictors_tl(i)%mixedgas(3, lay)  = raytracing_tl%pathsat(lay, i) * aux%tr(lay, i) + &
                                             raytracing%pathsat(lay, i) * aux_tl%tr(lay, i)
        predictors_tl(i)%mixedgas(4, lay)  = aux%tr(lay, i) * (&
                                                               raytracing_tl%pathsat(lay, i) * aux%tr(lay, i) + &
                                                               2._jprb * raytracing%pathsat(lay, i) * aux_tl%tr(lay, i))
        predictors_tl(i)%mixedgas(5, lay)  = aux_tl%tr(lay, i)
        predictors_tl(i)%mixedgas(6, lay)  = 2._jprb * aux%tr(lay, i) * aux_tl%tr(lay, i) !tr*tr
        predictors_tl(i)%mixedgas(7, lay)  = raytracing_tl%pathsat(lay, i) * aux%tw(lay, i) + &
                                             raytracing%pathsat(lay, i) * aux_tl%tw(lay, i)
        predictors_tl(i)%mixedgas(8, lay)  = raytracing_tl%pathsat(lay, i) * aux%tw(lay, i) * aux%tr_r(lay, i) + &
                                             raytracing%pathsat(lay, i) * (aux_tl%tw(lay, i) * aux%tr_r(lay, i) + &
                                                                           aux%tw(lay, i) * aux_tl%tr_r(lay, i))
        predictors_tl(i)%mixedgas(9, lay)  = raytracing_tl%pathsat_sqrt(lay, i)
        predictors_tl(i)%mixedgas(10, lay) = raytracing_tl%pathsat_sqrt(lay, i) * aux%tw_4rt(lay, i) + &
                                             raytracing%pathsat_sqrt(lay, i) * aux_tl%tw_4rt(lay, i)
      ENDDO
    ENDDO

    IF (coef%id_inst == inst_id_ssmis .AND. coef%inczeeman) THEN
      DO i = 1, nprofiles
        DO lay = 1, nlayers
           ! SSMIS with Zeeman coefficient file
           ! geomagnetic field variables (Be, cosbk) are part of the user input

           ! only effective for Zeeman chans 19-22 - coefficient file will have zeros for chan 1-18,23-24
           ! NB require prof(i) % Be > 0. (divisor)

           ! X11 -> X21
           ! only effective for Zeeman chans 19-22 - coefficient file will have zeros for chan 1-18,23-24
           predictors_tl(i)%mixedgas(11, lay)  = raytracing_tl%pathsat(lay, i)
           predictors_tl(i)%mixedgas(12, lay)  =  - (predictors(i)%mixedgas(12, lay) / &
             aux%t_layer(lay, i)) * aux_tl%t_layer(lay, i) +      &
              (300.0_jprb / aux%t_layer(lay, i)) * raytracing_tl%pathsat(lay, i)
           predictors_tl(i)%mixedgas(13, lay)  = prof(i)%cosbk ** 2_jpim * raytracing_tl%pathsat(lay, i)
           predictors_tl(i)%mixedgas(14, lay)  = predictors_tl(i)%mixedgas(12, lay) / prof(i)%Be
           predictors_tl(i)%mixedgas(15, lay)  = predictors_tl(i)%mixedgas(12, lay) * prof(i)%cosbk ** 2_jpim
           predictors_tl(i)%mixedgas(16, lay)  = raytracing_tl%pathsat(lay, i) / prof(i)%Be
           predictors_tl(i)%mixedgas(17, lay)  = predictors_tl(i)%mixedgas(16, lay) / prof(i)%Be
           predictors_tl(i)%mixedgas(18, lay)  = prof(i)%Be * raytracing_tl%pathsat(lay, i)
           predictors_tl(i)%mixedgas(19, lay)  = prof(i)%Be ** 3_jpim * raytracing_tl%pathsat(lay, i)
           predictors_tl(i)%mixedgas(20, lay) = predictors_tl(i)%mixedgas(13, lay) * prof(i)%Be
           predictors_tl(i)%mixedgas(21, lay) = predictors_tl(i)%mixedgas(20, lay) * prof(i)%Be
         ENDDO
      ENDDO
    ELSEIF (coef%id_inst == inst_id_amsua .AND. coef%inczeeman) THEN
      ! AMSU-A with Zeeman coefficient file
      ! only effective for Zeeman chan 14 - coefficient file will have zeros for chan 1-13
      ! NB some of YH's original predictors omitted - effectively duplicated by predictors 1-4 above
      DO i = 1, nprofiles
        DO lay = 1, nlayers
          predictors_tl(i)%mixedgas(11, lay) = prof(i)%cosbk ** 2_jpim * raytracing_tl%pathsat(lay, i)
          predictors_tl(i)%mixedgas(12, lay) =      &
             2.0_jprb * prof(i)%Be * raytracing%pathsat(lay, i) * raytracing_tl%pathsat(lay, i)
          predictors_tl(i)%mixedgas(13, lay) = prof(i)%Be ** 3_jpim * raytracing_tl%pathsat(lay, i)
          predictors_tl(i)%mixedgas(14, lay) =      &
             2.0_jprb * (prof(i)%cosbk * prof(i)%Be) ** 2_jpim * raytracing%pathsat(lay, i) * raytracing_tl%pathsat(lay, i)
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
    sec_wr_sqrt_tl(:) = raytracing_tl%pathsat_sqrt(:, i) * aux%wr_sqrt(:, i) + &
                        raytracing%pathsat_sqrt(:, i) * aux_tl%wr_sqrt(:, i)

    sec_wr_tl(:) = 2._jprb * sec_wr_sqrt(:) * sec_wr_sqrt_tl(:)

    DO lay = 1, nlayers
      predictors_tl(i)%watervapour(1, lay)  = sec_wr_tl(lay)                                             !  7
      predictors_tl(i)%watervapour(2, lay)  = sec_wr_sqrt_tl(lay)                                      !  5
      predictors_tl(i)%watervapour(3, lay)  = sec_wr_tl(lay) * aux%wr(lay, i) * aux%ww_r(lay, i) + &
                                              sec_wr(lay) * (aux_tl%wr(lay, i) * aux%ww_r(lay, i) + &
                                                             aux%wr(lay, i) * aux_tl%ww_r(lay, i)) ! 12

      predictors_tl(i)%watervapour(4, lay)  = sec_wr_tl(lay) * aux%dt(lay, i) + sec_wr(lay) * aux_tl%dt(lay, i)   !4
      predictors_tl(i)%watervapour(5, lay)  = 2._jprb * sec_wr_tl(lay) * sec_wr(lay)                             !  1
      predictors_tl(i)%watervapour(6, lay)  = sec_wr_sqrt_tl(lay) * aux%dt(lay, i) + &
                                              sec_wr_sqrt(lay) * aux_tl%dt(lay, i) !11

      predictors_tl(i)%watervapour(7, lay)  = 0.5_jprb * SQRT(sec_wr_rsqrt(lay)) * sec_wr_sqrt_tl(lay)              ! 6

      predictors_tl(i)%watervapour(8, lay)  = sec_wr_sqrt_tl(lay) * aux%wr(lay, i) * aux%ww_r(lay, i) + &
                                              sec_wr_sqrt(lay) * (aux_tl%wr(lay, i) * aux%ww_r(lay, i) + &
                                                                  aux%wr(lay, i) * aux_tl%ww_r(lay, i)) ! 13
      predictors_tl(i)%watervapour(9, lay)  = 1.5_jprb * predictors_tl(i)%watervapour(5, lay) * sec_wr(lay)
      predictors_tl(i)%watervapour(10, lay) = (4._jprb / 3._jprb) * predictors_tl(i)%watervapour(9, lay) * sec_wr(lay)       ! 9
    ENDDO

    DO lay = 1, nlayers
      predictors_tl(i)%watervapour(11, lay) = ABS(aux%dt(lay, i)) * (&
                                                                     sec_wr_tl(lay) * aux%dt(lay, i) + &
                                                                     sec_wr(lay) * 2._jprb * aux_tl%dt(lay, i))     ! 10
      predictors_tl(i)%watervapour(13, lay) = 2._jprb * (raytracing%pathsat(lay, i) * aux%ww(lay, i)) * &  ! 2
                                              (raytracing_tl%pathsat(lay, i) * aux%ww(lay, i) + &
                                               raytracing%pathsat(lay, i) * aux_tl%ww(lay, i))
      predictors_tl(i)%watervapour(12, lay) = 2._jprb * predictors(i)%watervapour(13, lay) * &
                                              predictors_tl(i)%watervapour(13, lay) ! 3
      predictors_tl(i)%watervapour(14, lay) = sec_wr_tl(lay) * aux%wr(lay, i) * aux%tr_r(lay, i) + &      ! 14
                                              sec_wr(lay) * (aux_tl%wr(lay, i) * aux%tr_r(lay, i) + &
                                                             aux%wr(lay, i) * aux_tl%tr_r(lay, i))

      predictors_tl(i)%watervapour(15, lay) = aux%tr_r(lay, i)**2_jpim * ( &
                                                 3._jprb * predictors(i)%watervapour(14, lay) * aux_tl%tr_r(lay, i) + &
                                                 predictors_tl(i)%watervapour(14, lay) * aux%tr_r(lay, i))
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
      sec_or_sqrt_tl(:)          = raytracing_tl%pathsat_sqrt(:, i) * aux%or_sqrt(:, i) + &
                                   raytracing%pathsat_sqrt(:, i) * aux_tl%or_sqrt(:, i)
      sec_or_tl(:)                  = 2._jprb * sec_or_sqrt(:) * sec_or_sqrt_tl(:)

      DO lay = 1, prof(1)%nlayers
        predictors_tl(i)%ozone(1, lay)  = sec_or_tl(lay)
        predictors_tl(i)%ozone(2, lay)  = sec_or_sqrt_tl(lay)
        predictors_tl(i)%ozone(3, lay)  = sec_or_tl(lay) * aux%dto(lay, i) + sec_or(lay) * aux_tl%dto(lay, i)
        predictors_tl(i)%ozone(4, lay)  = 2._jprb * sec_or(lay) * sec_or_tl(lay)
        predictors_tl(i)%ozone(5, lay)  = sec_or_sqrt_tl(lay) * aux%dto(lay, i) + sec_or_sqrt(lay) * aux_tl%dto(lay, i)
        predictors_tl(i)%ozone(6, lay)  = sec_or_tl(lay) * aux%or(lay, i) * aux%ow(lay, i) + &
                                          sec_or(lay) * (aux_tl%or(lay, i) * aux%ow(lay, i) + &
                                                         aux%or(lay, i) * aux_tl%ow(lay, i))
        predictors_tl(i)%ozone(7, lay)  = sec_or_sqrt_tl(lay) * aux%or(lay, i) * aux%ow_r(lay, i) + &
                                          sec_or_sqrt(lay) * (aux_tl%or(lay, i) * aux%ow_r(lay, i) + &
                                                              aux%or(lay, i) * aux_tl%ow_r(lay, i))
        predictors_tl(i)%ozone(8, lay)  = sec_or_tl(lay) * aux%ow(lay, i) + sec_or(lay) * aux_tl%ow(lay, i)
        predictors_tl(i)%ozone(9, lay)  = sec_or_tl(lay) * raytracing%pathsat_sqrt(lay, i) * aux%ow_sqrt(lay, i) + &
                                          sec_or(lay) * (raytracing_tl%pathsat_sqrt(lay, i) * aux%ow_sqrt(lay, i) + &
                                                         raytracing%pathsat_sqrt(lay, i) * aux_tl%ow_sqrt(lay, i))
        predictors_tl(i)%ozone(10, lay) = raytracing_tl%pathsat(lay, i) * aux%ow(lay, i) + &
                                          raytracing%pathsat(lay, i) * aux_tl%ow(lay, i)
        predictors_tl(i)%ozone(11, lay) = 2._jprb * predictors(i)%ozone(10, lay) * predictors_tl(i)%ozone(10, lay)
      ENDDO
    ENDDO
  ENDIF

! cloud
!---------
!CDIR NOLOOPCHG
  IF (coef%id_sensor == sensor_id_mw) THEN
    IF (opts%rt_mw%clw_data) THEN

      DO lay = 1, prof(1)%nlayers
        level         = lay + 1
        deltac(lay) = 0.1820_jprb * 100.0_jprb * coef%dp(lay) / (4.3429_jprb * gravity)
        DO i = 1, nprofiles
          predictors_tl(i)%clw(lay) = deltac(lay) * prof_tl(i)%clw(level) * geom(i)%seczen
        ENDDO
      ENDDO

!CDIR NOLOOPCHG

      DO lay = 2, prof_tl(1)%nlayers
        level = lay + 1
        DO i = 1, nprofiles
          predictors_tl(i)%clw(lay) =      &
             0.5_jprb * (predictors_tl(i)%clw(lay) + deltac(lay) * prof_tl(i)%clw(level - 1) * geom(i)%seczen)
        ENDDO
      ENDDO

    ELSE
      DO i = 1, SIZE(predictors)
        predictors_tl(i)%clw(:) = 0._jprb
      ENDDO
    ENDIF
  ENDIF

  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_7_TL', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_setpredictors_7_tl
