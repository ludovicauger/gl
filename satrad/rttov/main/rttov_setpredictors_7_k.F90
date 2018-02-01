! Description:
!> @file
!!   K of v7 predictor calculation.
!!
!> @brief
!!   K of v7 predictor calculation.
!!
!! @param[in]     opts            RTTOV options
!! @param[in]     chanprof        specifies channels and profiles to simulate
!! @param[in]     profiles        profiles on coefficient levels
!! @param[in,out] profiles_k      profile increments on coefficient levels
!! @param[in]     geom            RTTOV geometry structure
!! @param[in]     coef            rttov_coef structure
!! @param[in]     aux             RTTOV profile_aux structure
!! @param[in,out] aux_k           increments in RTTOV profile_aux structure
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
SUBROUTINE rttov_setpredictors_7_k( &
             opts,          &
             chanprof,      &
             profiles,      &
             profiles_k,    &
             geom,          &
             coef,          &
             aux,           &
             aux_k,         &
             predictors,    &
             predictors_k,  &
             raytracing,    &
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
  TYPE(rttov_chanprof)    , INTENT(IN)    :: chanprof(:)
  TYPE(rttov_profile)     , INTENT(IN)    :: profiles(:)
  TYPE(rttov_profile)     , INTENT(INOUT) :: profiles_k(:)
  TYPE(rttov_geometry)    , INTENT(IN)    :: geom(:)
  TYPE(rttov_coef)        , INTENT(IN)    :: coef
  TYPE(rttov_profile_aux) , INTENT(IN)    :: aux
  TYPE(rttov_profile_aux) , INTENT(INOUT) :: aux_k
  TYPE(rttov_path_pred)   , INTENT(IN)    :: predictors(:)
  TYPE(rttov_path_pred)   , INTENT(INOUT) :: predictors_k(:)
  TYPE(rttov_raytracing)  , INTENT(IN)    :: raytracing
  TYPE(rttov_raytracing)  , INTENT(INOUT) :: raytracing_k
!INTF_END

  INTEGER(KIND=jpim) :: lev, lay, prof, i
  REAL   (KIND=jprb) :: deltac(profiles(1)%nlayers)

  REAL   (KIND=jprb) :: sec_or_k(profiles(1)%nlayers), sec_or_sqrt_k(profiles(1)%nlayers) 
  REAL   (KIND=jprb) :: sec_wr_sqrt(profiles(1)%nlayers), sec_or_sqrt(profiles(1)%nlayers)
  REAL   (KIND=jprb) :: sec_wr_k(profiles(1)%nlayers), sec_wr_sqrt_k(profiles(1)%nlayers) 

  REAL   (KIND=jprb) :: mgtemp(4,profiles(1)%nlayers), wtemp(16,profiles(1)%nlayers), o3temp(11,profiles(1)%nlayers)
  INTEGER(KIND=jpim) :: nlayers, nchanprof
  INTEGER(KIND=jpim) :: last_prof
  REAL   (KIND=jprb) :: ZHOOK_HANDLE
 
!- End of header --------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_7_K', 0_jpim, ZHOOK_HANDLE)

  nchanprof = SIZE(chanprof)
  nlayers = profiles(1)%nlayers

  IF (aux%on_coef_levels) raytracing_k%pathsat = 0._jprb

! cloud
!---------
  IF (coef%id_sensor == sensor_id_mw .AND. opts%rt_mw%clw_data) THEN
    DO lay = 1, profiles(1)%nlayers
      deltac(lay) = 0.1820_jprb * 100.0_jprb * coef%dp(lay) / (4.3429_jprb * gravity)
    ENDDO

!CDIR NOLOOPCHG
    DO lay = 2, profiles(1)%nlayers
      lev = lay + 1
      DO i = 1, nchanprof
        prof = chanprof(i)%prof
        profiles_k(i)%clw(lev - 1) =      &
           profiles_k(i)%clw(lev - 1) + 0.5_jprb * predictors_k(i)%clw(lay) * deltac(lay) * geom(prof)%seczen
        predictors_k(i)%clw(lay)   = 0.5_jprb * predictors_k(i)%clw(lay)
      ENDDO
    ENDDO

!CDIR NOLOOPCHG
    DO lay = 1, profiles(1)%nlayers
      lev = lay + 1
      DO i = 1, nchanprof
        prof = chanprof(i)%prof
        profiles_k(i)%clw(lev) =      &
           profiles_k(i)%clw(lev) + predictors_k(i)%clw(lay) * deltac(lay) * geom(prof)%seczen
      ENDDO
    ENDDO
  ENDIF


! mixed gases
!---

  IF (coef%id_inst == inst_id_ssmisz .AND.  coef%inczeeman) THEN

      ! SSMISZ coefficient file - for testing only
      DO i = 1, nchanprof
        prof = chanprof(i)%prof
        DO lay = 1, nlayers
          predictors_k(i)%mixedgas(10, lay) = predictors_k(i)%mixedgas(10, lay) + &
             predictors_k(i)%mixedgas(11, lay) * profiles(prof)%Be
          predictors_k(i)%mixedgas(3, lay) = predictors_k(i)%mixedgas(3, lay) + &
             predictors_k(i)%mixedgas(10, lay) * profiles(prof)%Be

          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             profiles(prof)%Be ** 3_jpim * predictors_k(i)%mixedgas(9, lay)
          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             profiles(prof)%Be * predictors_k(i)%mixedgas(8, lay)
          predictors_k(i)%mixedgas(6, lay) = predictors_k(i)%mixedgas(6, lay) + &
             predictors_k(i)%mixedgas(7, lay) / profiles(prof)%Be
          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             predictors_k(i)%mixedgas(6, lay) / profiles(prof)%Be
          predictors_k(i)%mixedgas(2, lay) = predictors_k(i)%mixedgas(2, lay) + &
             predictors_k(i)%mixedgas(5, lay) * profiles(prof)%cosbk ** 2_jpim
          predictors_k(i)%mixedgas(2, lay) = predictors_k(i)%mixedgas(2, lay) + &
             predictors_k(i)%mixedgas(4, lay) / profiles(prof)%Be

          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             profiles(prof)%cosbk ** 2_jpim * predictors_k(i)%mixedgas(3, lay)

          aux_k%t_layer(lay, i) = &!aux_k%t_layer(lay, i)
            -(predictors(prof)%mixedgas(2, lay) / &
             aux%t_layer(lay, prof)) * predictors_k(i)%mixedgas(2, lay)

          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             (300.0_jprb / aux%t_layer(lay, prof)) * predictors_k(i)%mixedgas(2, lay)
          raytracing_k%pathsat(lay, i) =  raytracing_k%pathsat(lay, i) + predictors_k(i)%mixedgas(1, lay)

          ! Initialise some K variables which are initialised in the ELSE clause for other instruments
          aux_k%tr(lay, i) = 0._jprb
          aux_k%tr_r(lay, i) = 0._jprb
          aux_k%tw(lay, i) = 0._jprb
          aux_k%tw_4rt(lay, i) = 0._jprb
          raytracing_k%pathsat_sqrt(lay, i) = 0._jprb
        ENDDO
      ENDDO

  ELSE
    last_prof = -1
    DO i = 1, nchanprof
      prof = chanprof(i)%prof
      IF (prof .NE. last_prof) THEN
        DO lay=1, nlayers
          mgtemp(1,lay) = 2._jprb * raytracing%pathsat(lay, prof)
          mgtemp(2,lay) = mgtemp(1,lay) * aux%tr(lay, prof)
          mgtemp(3,lay) = aux%tw(lay, prof) * aux%tr_r(lay, prof)
          mgtemp(4,lay) = raytracing%pathsat(lay, prof) * aux%tw(lay, prof)
        ENDDO
        last_prof = prof
      ENDIF
      
      DO lay = 1, nlayers
        ! only effective for non-Zeeman chans 1-18,23-24 - coefficient file will have zeros for chan 19-22
        raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
                                       predictors_k(i)%mixedgas(1, lay) + &
          mgtemp(1,lay)   *            predictors_k(i)%mixedgas(2, lay) + &
          aux%tr(lay, prof) *          predictors_k(i)%mixedgas(3, lay) + &
          aux%tr(lay, prof) **2_jpim * predictors_k(i)%mixedgas(4, lay) + &
          aux%tw(lay, prof) *          predictors_k(i)%mixedgas(7, lay) + &
          mgtemp(3,lay)   *            predictors_k(i)%mixedgas(8, lay)
          
        aux_k%tr(lay, i) = &!aux_k%tr(lay, i) + &
          raytracing%pathsat(lay, prof) * predictors_k(i)%mixedgas(3, lay) + &
          mgtemp(2,lay) *                 predictors_k(i)%mixedgas(4, lay) + &
                                          predictors_k(i)%mixedgas(5, lay) + &
          2._jprb * aux%tr(lay, prof) *   predictors_k(i)%mixedgas(6, lay)

        aux_k%tw(lay, i) = &!aux_k%tw(lay, i) +
          raytracing%pathsat(lay, prof) * ( predictors_k(i)%mixedgas(7, lay) + &
                      aux%tr_r(lay, prof) * predictors_k(i)%mixedgas(8, lay))

        aux_k%tr_r(lay, i) = &!aux_k%tr_r(lay, i) + &
          mgtemp(4,lay) * predictors_k(i)%mixedgas(8, lay)

        raytracing_k%pathsat_sqrt(lay, i) = &!raytracing_k%pathsat_sqrt(lay, i) + &
                                  predictors_k(i)%mixedgas(9, lay) + &
          aux%tw_4rt(lay, prof) * predictors_k(i)%mixedgas(10, lay)

        aux_k%tw_4rt(lay, i) = &!aux_k%tw_4rt(lay, i) + &
          raytracing%pathsat_sqrt(lay, prof) * predictors_k(i)%mixedgas(10, lay)
      ENDDO
!    ENDIF
  ENDDO

    IF (coef%id_inst == inst_id_ssmis .AND. coef%inczeeman) THEN
      DO i = 1, nchanprof
        prof = chanprof(i)%prof
        DO lay = 1, nlayers
          ! SSMIS with Zeeman coefficient file
          ! geomagnetic field variables (Be, cosbk) are part of the user input

          ! only effective for Zeeman chans 19-22 - coefficient file will have zeros for chan 1-18,23-24
          ! NB require prof(i) % Be >0. (divisor)

          ! X11 -> X21
          ! only effective for Zeeman chans 19-22 - coefficient file will have zeros for chan 1-18,23-24
          predictors_k(i)%mixedgas(20, lay) = predictors_k(i)%mixedgas(20, lay) + &
             predictors_k(i)%mixedgas(21, lay) * profiles(prof)%Be
          predictors_k(i)%mixedgas(13, lay) = predictors_k(i)%mixedgas(13, lay) + &
             predictors_k(i)%mixedgas(20, lay) * profiles(prof)%Be

          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             profiles(prof)%Be ** 3_jpim * predictors_k(i)%mixedgas(19, lay)
          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             profiles(prof)%Be * predictors_k(i)%mixedgas(18, lay)
          predictors_k(i)%mixedgas(16, lay) = predictors_k(i)%mixedgas(16, lay) + &
             predictors_k(i)%mixedgas(17, lay) / profiles(prof)%Be
          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             predictors_k(i)%mixedgas(16, lay) / profiles(prof)%Be
          predictors_k(i)%mixedgas(12, lay) = predictors_k(i)%mixedgas(12, lay) + &
             predictors_k(i)%mixedgas(15, lay) * profiles(prof)%cosbk ** 2_jpim
          predictors_k(i)%mixedgas(12, lay) = predictors_k(i)%mixedgas(12, lay) + &
             predictors_k(i)%mixedgas(14, lay) / profiles(prof)%Be

          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             profiles(prof)%cosbk ** 2_jpim * predictors_k(i)%mixedgas(13, lay)

          aux_k%t_layer(lay, i) = &!aux_k%t_layer(lay, i)
            -(predictors(prof)%mixedgas(12, lay) / &
             aux%t_layer(lay, prof)) * predictors_k(i)%mixedgas(12, lay)

          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             (300.0_jprb / aux%t_layer(lay, prof)) * predictors_k(i)%mixedgas(12, lay)
          raytracing_k%pathsat(lay, i) =  raytracing_k%pathsat(lay, i) + predictors_k(i)%mixedgas(11, lay)
        ENDDO
      ENDDO
    ELSEIF (coef%id_inst == inst_id_amsua .AND. coef%inczeeman) THEN
      ! AMSU-A with Zeeman coefficient file
      ! only effective for Zeeman chan 14 - coefficient file will have zeros for chan 1-13
      ! NB some of YH's original predictors omitted - effectively duplicated by predictors 1-4 above
      DO i = 1, nchanprof
        prof = chanprof(i)%prof
        DO lay = 1, nlayers

          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             profiles(prof)%cosbk ** 2_jpim * predictors_k(i)%mixedgas(11, lay)
          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) +     &
             2.0_jprb * profiles(prof)%Be * raytracing%pathsat(lay, prof) * predictors_k(i)%mixedgas(12, lay)
          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             profiles(prof)%Be ** 3_jpim * predictors_k(i)%mixedgas(13, lay)
          raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
             2.0_jprb * (profiles(prof)%cosbk * profiles(prof)%Be) ** 2_jpim * &
            raytracing%pathsat(lay, prof) * predictors_k(i)%mixedgas(14, lay)
        ENDDO
      ENDDO
    ENDIF
  ENDIF
  
!--
! water vapour - numbers in right hand are predictor numbers
! in the reference document for RTTOV7 (science and validation report)
!----------------
  last_prof = -1
  
  DO i = 1, nchanprof
    prof = chanprof(i)%prof

    IF (prof .NE. last_prof) THEN
      sec_wr_sqrt(:) = raytracing%pathsat_sqrt(:, prof) * aux%wr_sqrt(:, prof)
      wtemp(1,:) = sec_wr_sqrt(:)
      wtemp(2,:) = wtemp(1,:)**2_jpim

      DO lay=1, nlayers
        wtemp(3,lay) = aux%tr_r(lay, prof)**3_jpim
        wtemp(4,lay) = wtemp(2,lay) * aux%ww_r(lay, prof)
        wtemp(5,lay) = wtemp(1,lay) * aux%ww_r(lay, prof)
        wtemp(6,lay) = wtemp(2,lay) * aux%tr_r(lay, prof)
        wtemp(7,lay) = wtemp(2,lay) * aux%wr(lay, prof)
        wtemp(8,lay) = 2._jprb * raytracing%pathsat(lay, prof) * aux%ww(lay, prof)**2_jpim
        wtemp(9,lay) = 2._jprb * raytracing%pathsat(lay, prof)**2_jpim * aux%ww(lay, prof)
        wtemp(10,lay) = ABS(aux%dt(lay, prof)) * wtemp(2,lay) * 2._jprb
        wtemp(11,lay) = aux%wr(lay, prof) * aux%ww_r(lay, prof)
        wtemp(12,lay) = ABS(aux%dt(lay, prof)) * aux%dt(lay, prof)
        wtemp(13,lay) = aux%wr(lay, prof) * aux%tr_r(lay, prof)
        wtemp(15,lay) = wtemp(1,lay) * aux%wr(lay, prof)
        wtemp(16,lay) = 3._jprb * aux%tr_r(lay, prof)**2_jpim * predictors(prof)%watervapour(14, lay)
      ENDDO
      wtemp(14,:) = 0.5_jprb * SQRT(raytracing%pathsat_rsqrt(:, prof) * aux%wr_rsqrt(:, prof))
      last_prof = prof
    ENDIF
      
    DO lay = 1, nlayers
      predictors_k(i)%watervapour(14, lay) = predictors_k(i)%watervapour(14, lay) + &
        wtemp(3,lay) * predictors_k(i)%watervapour(15, lay)

      aux_k%wr(lay, i) = &!aux_k%wr(lay, i) + &
        wtemp(4,lay) * predictors_k(i)%watervapour(3, lay)  + &  !12
        wtemp(5,lay) * predictors_k(i)%watervapour(8, lay) + &!13
        wtemp(6,lay) * predictors_k(i)%watervapour(14, lay)
    
      aux_k%tr_r(lay, i) = aux_k%tr_r(lay, i) + &
        wtemp(7,lay)  * predictors_k(i)%watervapour(14, lay) + &
        wtemp(16,lay) * predictors_k(i)%watervapour(15, lay)
    
      predictors_k(i)%watervapour(13, lay) = predictors_k(i)%watervapour(13, lay) + &
        2._jprb * predictors(prof)%watervapour(13, lay) * predictors_k(i)%watervapour(12, lay)  ! 3
    
      raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
        wtemp(8,lay) * predictors_k(i)%watervapour(13, lay) !12

      aux_k%ww(lay, i) = &!aux_k%ww(lay, i) + &
        wtemp(9,lay) * predictors_k(i)%watervapour(13, lay)  !12

      aux_k%dt(lay, i) = &!aux_k%dt(lay, i) + &
        wtemp(2,lay) *  predictors_k(i)%watervapour(4, lay) + & !4
        wtemp(1,lay) *  predictors_k(i)%watervapour(6, lay) + & !11
        wtemp(10,lay) * predictors_k(i)%watervapour(11, lay)    ! 10
    ENDDO

    DO lay = 1, nlayers
      predictors_k(i)%watervapour(9, lay) = predictors_k(i)%watervapour(9, lay) + &
        (4._jprb / 3._jprb) * wtemp(2,lay) *           predictors_k(i)%watervapour(10, lay)        ! 9
      predictors_k(i)%watervapour(5, lay) = predictors_k(i)%watervapour(5, lay) + &
         1.5_jprb * wtemp(2,lay) *                      predictors_k(i)%watervapour(9, lay) 
        
      sec_wr_k(lay) = &!sec_wr_k(lay) + &
        predictors_k(i)%watervapour(1, lay) + &  !  7 
        wtemp(11,lay) *          predictors_k(i)%watervapour(3, lay) + &  ! 12
        aux%dt(lay, prof) *      predictors_k(i)%watervapour(4, lay) + &  !  4
        2._jprb * wtemp(2,lay) * predictors_k(i)%watervapour(5, lay) + &  !  1
        wtemp(12,lay) *          predictors_k(i)%watervapour(11, lay)+ &  ! 10
        wtemp(13,lay) *          predictors_k(i)%watervapour(14, lay)     ! 14
      
      sec_wr_sqrt_k(lay) = &!sec_wr_sqrt_k(lay) + &
        predictors_k(i)%watervapour(2, lay) + &                  !  5 
        aux%dt(lay, prof) * predictors_k(i)%watervapour(6, lay) + &!11
        wtemp(14,lay) *     predictors_k(i)%watervapour(7, lay) + &! 6
        wtemp(11,lay) *     predictors_k(i)%watervapour(8, lay) !13
      
      aux_k%ww_r(lay, i) = &!aux_k%ww_r(lay, i) + &
        wtemp(7,lay) *  predictors_k(i)%watervapour(3, lay) + &!12
        wtemp(15,lay) * predictors_k(i)%watervapour(8, lay) ! 13
    ENDDO
      
    sec_wr_sqrt_k(:) = sec_wr_sqrt_k(:) + &
      2._jprb * sec_wr_sqrt(:) * sec_wr_k(:)
      
    raytracing_k%pathsat_sqrt(:, i) = raytracing_k%pathsat_sqrt(:, i) + &
      sec_wr_sqrt_k(:) * aux%wr_sqrt(:, prof)
    aux_k%wr_sqrt(:, i) = &!aux_k%wr_sqrt(:, i) + &
      raytracing%pathsat_sqrt(:, prof) * sec_wr_sqrt_k(:)
  ENDDO

! ozone
!---------
! if no input O3 profile, variables or, ow and dto have been set
! to the reference profile values (1, 1, 0)

  IF (coef%nozone > 0) THEN
    last_prof = -1
    
    DO i = 1, nchanprof
      prof = chanprof(i)%prof

      IF (prof .NE. last_prof) THEN
        sec_or_sqrt(:) = raytracing%pathsat_sqrt(:, prof) * aux%or_sqrt(:, prof)
        o3temp(1,:) = sec_or_sqrt(:)
        o3temp(2,:) = sec_or_sqrt(:)**2_jpim

        DO lay = 1, nlayers
          o3temp(3, lay)  = o3temp(2,lay) * aux%ow_sqrt(lay, prof)
          o3temp(4, lay)  = o3temp(2,lay) * aux%or(lay, prof)
          o3temp(5, lay)  = aux%ow(lay, prof) * aux%or(lay, prof)
          o3temp(6, lay)  = raytracing%pathsat_sqrt(lay, prof) * aux%ow_sqrt(lay, prof)
          o3temp(7, lay)  = aux%or(lay, prof) * aux%ow_r(lay, prof)
          o3temp(8, lay)  = o3temp(2,lay) * aux%ow(lay, prof)
          o3temp(9, lay)  = o3temp(1,lay) * aux%ow_r(lay, prof)
          o3temp(10, lay) = o3temp(1,lay) * aux%or(lay, prof)
          o3temp(11, lay) = o3temp(2,lay) * raytracing%pathsat_sqrt(lay, prof)
        ENDDO
        last_prof = prof
      ENDIF

      DO lay = 1, nlayers
        predictors_k(i)%ozone(10, lay) = predictors_k(i)%ozone(10, lay) + &
          2._jprb * predictors(prof)%ozone(10, lay) * predictors_k(i)%ozone(11, lay)

        raytracing_k%pathsat(lay, i) = raytracing_k%pathsat(lay, i) + &
          aux%ow(lay, prof) * predictors_k(i)%ozone(10, lay)

        raytracing_k%pathsat_sqrt(lay, i) = raytracing_k%pathsat_sqrt(lay, i) + &
          o3temp(3,lay) * predictors_k(i)%ozone(9, lay)

        aux_k%ow(lay, i) = &!aux_k%ow(lay, i) + &
          o3temp(4,lay) *                 predictors_k(i)%ozone(6, lay) + &
          o3temp(2,lay) *                 predictors_k(i)%ozone(8, lay) + & ! * sec_or(lay)
          raytracing%pathsat(lay, prof) * predictors_k(i)%ozone(10, lay)

        sec_or_k(lay) = &!sec_or_k(lay) + &
                                    predictors_k(i)%ozone(1, lay) + &
          aux%dto(lay, prof) *      predictors_k(i)%ozone(3, lay) + &
          2._jprb * o3temp(2,lay) * predictors_k(i)%ozone(4, lay) + &
          o3temp(5,lay) *           predictors_k(i)%ozone(6, lay) + &
          aux%ow(lay, prof) *       predictors_k(i)%ozone(8, lay)+ &
          o3temp(6,lay) *           predictors_k(i)%ozone(9, lay)

        sec_or_sqrt_k(lay) = &!sec_or_sqrt_k(lay) + &
                               predictors_k(i)%ozone(2, lay) + &
          aux%dto(lay, prof) * predictors_k(i)%ozone(5, lay) + &
          o3temp(7,lay)    *   predictors_k(i)%ozone(7, lay)

        aux_k%dto(lay, i) = &!aux_k%dto(lay, i) + &
          o3temp(2,lay) * predictors_k(i)%ozone(3, lay) + &
          o3temp(1,lay) * predictors_k(i)%ozone(5, lay)
          
        aux_k%or(lay, i) = &!aux_k%or(lay, i) + &
          o3temp(8,lay) * predictors_k(i)%ozone(6, lay) + &
          o3temp(9,lay) * predictors_k(i)%ozone(7, lay)
          
        aux_k%ow_r(lay, i) = &!aux_k%ow_r(lay, i) +
          o3temp(10,lay) * predictors_k(i)%ozone(7, lay)
          
        aux_k%ow_sqrt(lay, i) = &!aux_k%ow_sqrt(lay, i) + &
          o3temp(11,lay) * predictors_k(i)%ozone(9, lay)        
      ENDDO

      sec_or_sqrt_k(:) = sec_or_sqrt_k(:) + &
        2._jprb * sec_or_sqrt(:) * sec_or_k(:)

      raytracing_k%pathsat_sqrt(:, i) = raytracing_k%pathsat_sqrt(:, i) + &
        aux%or_sqrt(:, prof) * sec_or_sqrt_k(:)

      aux_k%or_sqrt(:, i) = &!aux_k%or_sqrt(:, i) + &
        raytracing%pathsat_sqrt(:, prof) * sec_or_sqrt_k(:)
!    ENDIF
    ENDDO
  ENDIF

  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_7_K', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_setpredictors_7_k
