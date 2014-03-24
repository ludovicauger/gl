SUBROUTINE rttov_opdep_9_solar_k( &
            & nlayers,      &
            & chanprof,     &
            & solar,        &
            & predictors,   &
            & predictors_k, &
            & coef,         &
            & fast_coef,    &
            & opdp_path,    &
            & opdp_path_k,  &
            & opdpsun_ref)
! Copyright:
!    This software was developed within the context of
!    the EUMETSAT Satellite Application Facility on
!    Numerical Weather Prediction (NWP SAF), under the
!    Cooperation Agreement dated 25 November 1998, between
!    EUMETSAT and the Met Office, UK, by one or more partners
!    within the NWP SAF. The partners in the NWP SAF are
!    the Met Office, ECMWF, KNMI and MeteoFrance.
!
!    Copyright 2010, EUMETSAT, All Rights Reserved.
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
!  1.0    01/06/2005  Marco Matricardi (ECMWF):
!            --       New routine based on rttov_transmit_k.F90.
!                     Variable trace gases, CO2, N2O,CO and CH4
!                     have been introduced for AIRS and IASI
!  2.0    01/07/2006  Marco Matricardi (ECMWF):
!            --       The contribution of aerosols and clouds
!                     has been added to the total transmission.
!  3.0   06/02/2007   removed polarisation R Saunders
!  3.1   30/06/2009   Use rttov9 constant intervals from rttov_const
!                     and change test on upper bounds from <= to <
!                     Philippe Marguinaud
!  4.0   15/09/2009   User defined ToA. Layers distinct from levels (P.Rayer)
!  5.0   03/11/2009   Transmittances / optical depths on levels (A Geer)
!  5.1   05/07/2010   Remove addsolar flag from profiles structure (J Hocking)
!  5.2   04/08/2010   Move addsolar check to calling routine (J Hocking)
!  5.3   14/12/2010   Use traj0_sta%solar array to flag channels for which solar calculations
!                     should be performed (J Hocking)
!
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
!
! Adjoint variables
! input transmission_k% tau_surf and transmission_k% tau_level set inside integrate_k
!
! output predictors_k initialised inside rttov_k (need input
!    intent for memory allocation in calling routine)
!
  USE rttov_types, ONLY :  &
       & rttov_chanprof,  &
       & rttov_coef,      &
       & rttov_fast_coef, &
       & rttov_path_pred, &
       & opdp_path_Type
  USE parkind1, ONLY : jpim, jprb, jplm
!INTF_OFF
  USE rttov_const, ONLY :  &
       & rttov9_wv2000_00, &
       & rttov9_wv2250_00
  USE yomhook, ONLY : LHOOK, DR_HOOK
!INTF_ON
  IMPLICIT NONE
!subroutine arguments:
  INTEGER(KIND=jpim)   , INTENT(IN)    :: nlayers
  TYPE(rttov_chanprof ), INTENT(IN)    :: chanprof(:)
  LOGICAL(KIND=jplm)   , INTENT(IN)    :: solar(size(chanprof))
  TYPE(rttov_path_pred), INTENT(IN)    :: predictors
  TYPE(rttov_path_pred), INTENT(INOUT) :: predictors_k
  TYPE(opdp_path_Type ), INTENT(INOUT) :: opdp_path
  TYPE(opdp_path_Type ), INTENT(INOUT) :: opdp_path_k
  TYPE(rttov_coef     ), INTENT(IN)    :: coef
  TYPE(rttov_fast_coef), INTENT(IN)    :: fast_coef
  REAL(KIND=jprb)      , INTENT(IN)    :: opdpsun_ref(nlayers, size(chanprof))
!INTF_END
!local variables:
  REAL   (KIND=jprb) :: opticaldepth_k(nlayers, size(chanprof))
  REAL   (KIND=jprb) :: chanx
  INTEGER(KIND=jpim) :: lev         , lay, chan, i, j, ii, nlevels
  INTEGER(KIND=jpim) :: prof
  INTEGER(KIND=jpim) :: nchannels                                 ! Number of radiances computed (channels used * profiles)
  REAL   (KIND=JPRB) :: ZHOOK_HANDLE
!---------------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_9_SOLAR_K', 0_jpim, ZHOOK_HANDLE)
  nchannels           = size(chanprof)
  nlevels             = nlayers + 1
!----------------------------------------
!2.Assemble layer optical depths
!----------------------------------------
! note that optical depth in the calculations is negative
  opticaldepth_k(:,:) = 0._JPRB
  DO j = 1, nchannels
    IF (solar(j)) THEN
      DO lev = nlevels, 2,  - 1
        lay = lev - 1
        opdp_path_k%sun_level_path2(lev - 1, j) = opdp_path_k%sun_level_path2(lev - 1, j) + opdp_path_k%sun_level_path2(lev, j)
        opticaldepth_k(lay, j)            = opticaldepth_k(lay, j) + opdp_path_k%sun_level_path2(lev, j)
        opdp_path_k%sun_level_path2(lev, j)     = 0.0_JPRB
      ENDDO
      opdp_path_k%sun_level_path2(1, j) = 0.0_jprb
    ENDIF
  ENDDO
  DO j = 1, nchannels
    IF (solar(j)) THEN
      DO i = 1, nlayers
        IF (opdpsun_ref(i, j) > 0.0_JPRB) THEN
          opticaldepth_k(i, j) = 0.0_JPRB
        ENDIF
      ENDDO
    ENDIF
  ENDDO
!---------------------------------------------------------------------------------------
!1.8 add CH4
!---------------------------------------------------------------------------------------
  IF (coef%nch4 > 0) THEN
    DO j = 1, nchannels
      chan = chanprof(j)%chan
      IF (solar(j)) THEN
        DO lay = nlayers, 1,  - 1
          predictors_k%ch4(:, lay, j) =      &
            & predictors_k%ch4(:, lay, j) + fast_coef%ch4(lay, chan, :) * opticaldepth_k(lay, j)
        ENDDO
      ENDIF
    ENDDO
  ENDIF
!---------------------------------------------------------------------------------------
!1.7 add CO
!---------------------------------------------------------------------------------------
  IF (coef%nco > 0) THEN
    DO j = 1, nchannels
      chan  = chanprof(j)%chan
      IF (solar(j)) THEN
        DO lay = nlayers, 1,  - 1
          predictors_k%co(1:10, lay, j) =      &
            & predictors_k%co(1:10, lay, j) + fast_coef%co(lay, chan, 1:10) * opticaldepth_k(lay, j)
          predictors_k%co(12, lay, j)   = predictors_k%co(12, lay, j) + fast_coef%co(lay, chan, 11) * opticaldepth_k(lay, j)
          predictors_k%co(13, lay, j)   = predictors_k%co(13, lay, j) + fast_coef%co(lay, chan, 12) * opticaldepth_k(lay, j)
        ENDDO
      ENDIF
    ENDDO
  ENDIF
!---------------------------------------------------------------------------------------
!1.6 add N2O
!---------------------------------------------------------------------------------------
  IF (coef%nn2o > 0) THEN
    DO j = 1, nchannels
      chan  = chanprof(j)%chan
      chanx = coef%ff_cwn(chan)
      prof  = chanprof(j)%prof
      IF (solar(j)) THEN
        IF (chanx >= rttov9_wv2000_00 .AND. chanx < rttov9_wv2250_00) THEN
          DO lay = nlayers, 1,  - 1
            predictors_k%n2o(13, lay, j) = predictors_k%n2o(13, lay, j) + &
              & fast_coef%n2o(lay, chan, 14) * opticaldepth_k(lay, j)
            predictors_k%n2o(12, lay, j) = predictors_k%n2o(12, lay, j) + &
              & fast_coef%n2o(lay, chan, 13) * opticaldepth_k(lay, j)
            IF (coef%nco > 0) THEN
              predictors_k%co(8, lay, j) = predictors_k%co(8, lay, j) -                                  &
                & fast_coef%n2o(lay, chan, 12) * opticaldepth_k(lay, j) * predictors%co(1, lay, prof) ** 3 /  &
                & predictors%co(8, lay, prof) ** 2
              predictors_k%co(1, lay, j) = predictors_k%co(1, lay, j) +                                      &
                & fast_coef%n2o(lay, chan, 12) * opticaldepth_k(lay, j) * 3 * predictors%co(1, lay, prof) ** 2 /  &
                & predictors%co(8, lay, prof)
              predictors_k%co(1, lay, j) = predictors_k%co(1, lay, j) + &
                & fast_coef%n2o(lay, chan, 11) * opticaldepth_k(lay, j)
            ENDIF
            predictors_k%n2o(10, lay, j)  =      &
              & predictors_k%n2o(10, lay, j) + fast_coef%n2o(lay, chan, 10) * opticaldepth_k(lay, j)
            predictors_k%n2o(11, lay, j)  = predictors_k%n2o(11, lay, j) + &
              & fast_coef%n2o(lay, chan, 9) * opticaldepth_k(lay, j)
            predictors_k%n2o(1:8, lay, j) =      &
              & predictors_k%n2o(1:8, lay, j) + fast_coef%n2o(lay, chan, 1:8) * opticaldepth_k(lay, j)
          ENDDO
        ELSE
          DO lay = nlayers, 1,  - 1
            predictors_k%n2o(13, lay, j)  =      &
              & predictors_k%n2o(13, lay, j) + fast_coef%n2o(lay, chan, 12) * opticaldepth_k(lay, j)
            predictors_k%n2o(12, lay, j)  =      &
              & predictors_k%n2o(12, lay, j) + fast_coef%n2o(lay, chan, 11) * opticaldepth_k(lay, j)
            predictors_k%n2o(10, lay, j)  =      &
              & predictors_k%n2o(10, lay, j) + fast_coef%n2o(lay, chan, 10) * opticaldepth_k(lay, j)
            predictors_k%n2o(11, lay, j)  = predictors_k%n2o(11, lay, j) + &
              & fast_coef%n2o(lay, chan, 9) * opticaldepth_k(lay, j)
            predictors_k%n2o(1:8, lay, j) =      &
              & predictors_k%n2o(1:8, lay, j) + fast_coef%n2o(lay, chan, 1:8) * opticaldepth_k(lay, j)
          ENDDO
        ENDIF
      ENDIF
    ENDDO
  ENDIF
!---------------------------------------------------------------------------------------
!1.5 add CO2
!---------------------------------------------------------------------------------------
  IF (coef%nco2 > 0) THEN
    DO j = 1, nchannels
      chan  = chanprof(j)%chan
      chanx = coef%ff_cwn(chan)
      IF (solar(j)) THEN
        IF (chanx >= rttov9_wv2000_00 .AND. chanx < rttov9_wv2250_00) THEN
          DO lay = nlayers, 1,  - 1
            predictors_k%co2(15, lay, j) = predictors_k%co2(15, lay, j) + &
              & fast_coef%co2(lay, chan, 14) * opticaldepth_k(lay, j)
            predictors_k%co2(14, lay, j) = predictors_k%co2(14, lay, j) + &
              & fast_coef%co2(lay, chan, 13) * opticaldepth_k(lay, j)
            predictors_k%co2(13, lay, j) = predictors_k%co2(13, lay, j) + &
              & fast_coef%co2(lay, chan, 12) * opticaldepth_k(lay, j)
            predictors_k%co2(12, lay, j) = predictors_k%co2(12, lay, j) + &
              & fast_coef%co2(lay, chan, 11) * opticaldepth_k(lay, j)
            predictors_k%co2(11, lay, j) = predictors_k%co2(11, lay, j) + &
              & fast_coef%co2(lay, chan, 10) * opticaldepth_k(lay, j)
            predictors_k%co2(10, lay, j) = predictors_k%co2(10, lay, j) + &
              & fast_coef%co2(lay, chan, 9) * opticaldepth_k(lay, j)
            IF (coef%nco > 0) THEN
              predictors_k%co(1, lay, j) = predictors_k%co(1, lay, j) + &
              & fast_coef%co2(lay, chan, 8) * opticaldepth_k(lay, j)
            ENDIF
            predictors_k%co2(8, lay, j)   = predictors_k%co2(8, lay, j) + &
              & fast_coef%co2(lay, chan, 7) * opticaldepth_k(lay, j)
            predictors_k%co2(7, lay, j)   = predictors_k%co2(7, lay, j) + &
              & fast_coef%co2(lay, chan, 6) * opticaldepth_k(lay, j)
            predictors_k%co2(1:5, lay, j) =      &
              & predictors_k%co2(1:5, lay, j) + fast_coef%co2(lay, chan, 1:5) * opticaldepth_k(lay, j)
          ENDDO
        ELSE
          DO lay = nlayers, 1,  - 1
            predictors_k%co2(15, lay, j)  =      &
              & predictors_k%co2(15, lay, j) + fast_coef%co2(lay, chan, 13) * opticaldepth_k(lay, j)
            predictors_k%co2(14, lay, j)  =      &
              & predictors_k%co2(14, lay, j) + fast_coef%co2(lay, chan, 12) * opticaldepth_k(lay, j)
            predictors_k%co2(13, lay, j)  =      &
              & predictors_k%co2(13, lay, j) + fast_coef%co2(lay, chan, 11) * opticaldepth_k(lay, j)
            predictors_k%co2(12, lay, j)  =      &
              & predictors_k%co2(12, lay, j) + fast_coef%co2(lay, chan, 10) * opticaldepth_k(lay, j)
            predictors_k%co2(11, lay, j)  = predictors_k%co2(11, lay, j) + &
              & fast_coef%co2(lay, chan, 9) * opticaldepth_k(lay, j)
            predictors_k%co2(10, lay, j)  = predictors_k%co2(10, lay, j) + &
              & fast_coef%co2(lay, chan, 8) * opticaldepth_k(lay, j)
            predictors_k%co2(8, lay, j)   = predictors_k%co2(8, lay, j) + &
              & fast_coef%co2(lay, chan, 7) * opticaldepth_k(lay, j)
            predictors_k%co2(7, lay, j)   = predictors_k%co2(7, lay, j) + &
              & fast_coef%co2(lay, chan, 6) * opticaldepth_k(lay, j)
            predictors_k%co2(1:5, lay, j) =      &
              & predictors_k%co2(1:5, lay, j) + fast_coef%co2(lay, chan, 1:5) * opticaldepth_k(lay, j)
          ENDDO
        ENDIF
      ENDIF
    ENDDO
  ENDIF
!---------------------------------------------------------------------------------------
!1.4 add Water Vapour Continuum
!---------------------------------------------------------------------------------------
  IF (coef%nwvcont > 0) THEN
    DO j = 1, nchannels
      chan = chanprof(j)%chan
      IF (solar(j)) THEN
        DO lay = nlayers, 1,  - 1
          predictors_k%wvcont(:, lay, j) =      &
            & predictors_k%wvcont(:, lay, j) + fast_coef%wvcont(lay, chan, :) * opticaldepth_k(lay, j)
        ENDDO
      ENDIF
    ENDDO
  ENDIF
!---------------------------------------------------------------------------------------
!1.3 add ozone
!---------------------------------------------------------------------------------------
  IF (coef%nozone > 0) THEN
    DO j = 1, nchannels
      chan  = chanprof(j)%chan
      IF (solar(j)) THEN
        DO lay = nlayers, 1,  - 1
          predictors_k%ozone(15, lay, j) =      &
            & predictors_k%ozone(15, lay, j) + fast_coef%ozone(lay, chan, 13) * opticaldepth_k(lay, j)
          predictors_k%ozone(14, lay, j) =      &
            & predictors_k%ozone(14, lay, j) + fast_coef%ozone(lay, chan, 12) * opticaldepth_k(lay, j)
          predictors_k%ozone(11, lay, j) =      &
            & predictors_k%ozone(11, lay, j) + fast_coef%ozone(lay, chan, 11) * opticaldepth_k(lay, j)
          predictors_k%ozone(10, lay, j) =      &
            & predictors_k%ozone(10, lay, j) + fast_coef%ozone(lay, chan, 10) * opticaldepth_k(lay, j)
          predictors_k%ozone(9, lay, j)  =      &
            & predictors_k%ozone(9, lay, j) + fast_coef%ozone(lay, chan, 9) * opticaldepth_k(lay, j)
          predictors_k%ozone(13, lay, j) =      &
            & predictors_k%ozone(13, lay, j) + fast_coef%ozone(lay, chan, 8) * opticaldepth_k(lay, j)
          predictors_k%ozone(7, lay, j)  =      &
            & predictors_k%ozone(7, lay, j) + fast_coef%ozone(lay, chan, 7) * opticaldepth_k(lay, j)
          predictors_k%ozone(6, lay, j)  =      &
            & predictors_k%ozone(6, lay, j) + fast_coef%ozone(lay, chan, 6) * opticaldepth_k(lay, j)
          predictors_k%ozone(5, lay, j)  =      &
            & predictors_k%ozone(5, lay, j) + fast_coef%ozone(lay, chan, 5) * opticaldepth_k(lay, j)
          predictors_k%ozone(4, lay, j)  =      &
            & predictors_k%ozone(4, lay, j) + fast_coef%ozone(lay, chan, 4) * opticaldepth_k(lay, j)
          predictors_k%ozone(12, lay, j) =      &
            & predictors_k%ozone(12, lay, j) + fast_coef%ozone(lay, chan, 3) * opticaldepth_k(lay, j)
          predictors_k%ozone(2, lay, j)  =      &
            & predictors_k%ozone(2, lay, j) + fast_coef%ozone(lay, chan, 2) * opticaldepth_k(lay, j)
          predictors_k%ozone(1, lay, j)  =      &
            & predictors_k%ozone(1, lay, j) + fast_coef%ozone(lay, chan, 1) * opticaldepth_k(lay, j)
        ENDDO
      ENDIF
    ENDDO
  ENDIF
!---------------------------------------------------------------------------------------
!1.2 add water vapour
!---------------------------------------------------------------------------------------
  DO j = 1, nchannels
    chan  = chanprof(j)%chan
    chanx = coef%ff_cwn(chan)
    prof  = chanprof(j)%prof
    IF (solar(j)) THEN
      IF (chanx >= rttov9_wv2000_00 .AND. chanx < rttov9_wv2250_00) THEN
        DO lay = nlayers, 1,  - 1
          IF (coef%nco > 0) THEN
            predictors_k%co(1, lay, j) =      &
              & predictors_k%co(1, lay, j) + fast_coef%watervapour(lay, chan, 15) * opticaldepth_k(lay, j)
          ENDIF
          IF (coef%nco2 > 0) THEN
            predictors_k%co2(1, lay, j) =      &
              & predictors_k%co2(1, lay, j) + fast_coef%watervapour(lay, chan, 14) * opticaldepth_k(lay, j)
          ENDIF
          predictors_k%watervapour(17, lay, j) =      &
            & predictors_k%watervapour(17, lay, j) + fast_coef%watervapour(lay, chan, 13) * opticaldepth_k(lay, j)
          predictors_k%watervapour(16, lay, j) =      &
            & predictors_k%watervapour(16, lay, j) + fast_coef%watervapour(lay, chan, 12) * opticaldepth_k(lay, j)
          predictors_k%watervapour(11, lay, j) =      &
            & predictors_k%watervapour(11, lay, j) + fast_coef%watervapour(lay, chan, 11) * opticaldepth_k(lay, j)
          predictors_k%watervapour(10, lay, j) =      &
            & predictors_k%watervapour(10, lay, j) + fast_coef%watervapour(lay, chan, 10) * opticaldepth_k(lay, j)
          predictors_k%watervapour(15, lay, j) =      &
            & predictors_k%watervapour(15, lay, j) + fast_coef%watervapour(lay, chan, 9) * opticaldepth_k(lay, j)
          predictors_k%watervapour(14, lay, j) =      &
            & predictors_k%watervapour(14, lay, j) + fast_coef%watervapour(lay, chan, 8) * opticaldepth_k(lay, j)
          DO ii = 1, 7
            predictors_k%watervapour(ii, lay, j) =      &
              & predictors_k%watervapour(ii, lay, j) + fast_coef%watervapour(lay, chan, ii) * opticaldepth_k(lay, j)
          ENDDO
        ENDDO
      ELSE
        DO lay = nlayers, 1,  - 1
          IF (coef%nch4 > 0) THEN
            predictors_k%ch4(3, lay, j) = predictors_k%ch4(3, lay, j) +      &
              & fast_coef%watervapour(lay, chan, 15) * predictors%ch4(1, lay, prof) ** 0.25 * opticaldepth_k(lay, j)
            predictors_k%ch4(1, lay, j) = predictors_k%ch4(1, lay, j) +                               &
              & fast_coef%watervapour(lay, chan, 15) * 0.25 * predictors%ch4(1, lay, prof) ** ( - 0.75) *  &
              & predictors%ch4(3, lay, prof) * opticaldepth_k(lay, j)
            predictors_k%ch4(1, lay, j) = predictors_k%ch4(1, lay, j) +      &
              & fast_coef%watervapour(lay, chan, 14) * 1.25 * predictors%ch4(1, lay, prof) ** 0.25 * &
              & opticaldepth_k(lay, j)
          ENDIF
          predictors_k%watervapour(19, lay, j) =      &
            & predictors_k%watervapour(19, lay, j) + fast_coef%watervapour(lay, chan, 13) * opticaldepth_k(lay, j)
          predictors_k%watervapour(16, lay, j) =      &
            & predictors_k%watervapour(16, lay, j) + fast_coef%watervapour(lay, chan, 12) * opticaldepth_k(lay, j)
          predictors_k%watervapour(11, lay, j) =      &
            & predictors_k%watervapour(11, lay, j) + fast_coef%watervapour(lay, chan, 11) * opticaldepth_k(lay, j)
          predictors_k%watervapour(18, lay, j) =      &
            & predictors_k%watervapour(18, lay, j) + fast_coef%watervapour(lay, chan, 10) * opticaldepth_k(lay, j)
          predictors_k%watervapour(15, lay, j) =      &
            & predictors_k%watervapour(15, lay, j) + fast_coef%watervapour(lay, chan, 9) * opticaldepth_k(lay, j)
          predictors_k%watervapour(14, lay, j) =      &
            & predictors_k%watervapour(14, lay, j) + fast_coef%watervapour(lay, chan, 8) * opticaldepth_k(lay, j)
          DO ii = 1, 7
            predictors_k%watervapour(ii, lay, j) =      &
              & predictors_k%watervapour(ii, lay, j) + fast_coef%watervapour(lay, chan, ii) * opticaldepth_k(lay, j)
          ENDDO
        ENDDO
      ENDIF
    ENDIF
  ENDDO
!---------------------------------------------------------------------------------------
!1.1 start with mixed gases
!---------------------------------------------------------------------------------------
  DO j = 1, nchannels
    chan  = chanprof(j)%chan
    IF (solar(j)) THEN
      DO lay = nlayers, 1,  - 1
        predictors_k%mixedgas(10, lay, j) =      &
          & predictors_k%mixedgas(10, lay, j) + fast_coef%mixedgas(lay, chan, 10) * opticaldepth_k(lay, j)
        predictors_k%mixedgas(9, lay, j)  =      &
          & predictors_k%mixedgas(9, lay, j) + fast_coef%mixedgas(lay, chan, 9) * opticaldepth_k(lay, j)
        DO ii = 2, 8
          predictors_k%mixedgas(ii, lay, j) =      &
            & predictors_k%mixedgas(ii, lay, j) + fast_coef%mixedgas(lay, chan, ii) * opticaldepth_k(lay, j)
        ENDDO
        predictors_k%mixedgas(1, lay, j) =      &
          & predictors_k%mixedgas(1, lay, j) + fast_coef%mixedgas(lay, chan, 1) * opticaldepth_k(lay, j)
      ENDDO
    ENDIF
  ENDDO
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_9_SOLAR_K', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_opdep_9_solar_k
