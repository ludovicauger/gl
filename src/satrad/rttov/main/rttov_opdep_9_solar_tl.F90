SUBROUTINE rttov_opdep_9_solar_tl( &
            & nlayers,       &
            & chanprof,      &
            & solar,         &
            & predictors,    &
            & predictors_tl, &
            & coef,          &
            & fast_coef,     &
            & opdp_path,     &
            & opdp_path_tl,  &
            & opdpsun_ref)
! Description:
! Tangent linear of rttov_transmit
!  To calculate optical depths for a number of channels
!  and profiles from every pressure level to space.
! To interpolate optical depths on to levels of radiative transfer model
! (which, at present, entails only surface transmittance, as
! other optical depths are on *rt* levels) and to convert
! optical depths to transmittances.
!
! Code based on OPDEPTL and RTTAUTL from previous versions of RTTOV
! Only one profile per call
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
!    Copyright 2002, EUMETSAT, All Rights Reserved.
!
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
!  1.0    01/06/2005  Marco Matricardi (ECMWF):
!            --       New routine based on rttov_transmit_tl.F90.
!                     Variable trace gases, CO2, N2O,CO and CH4
!                     have been introduced for AIRS and IASI
!  1.1    06/02/2007  Modified to remove polarisation (R Saunders)
!  1.2    15/07/2009  User defined ToA. Layers distinct from levels (P.Rayer)
!  1.3    30/06/2009  Use rttov9 constant intervals from rttov_const
!                     and change test on upper bounds from <= to <
!                     Philippe Marguinaud
!  1.4    03/11/2009  Transmittances / optical depths on levels (A Geer)
!  1.5    05/07/2010  Remove addsolar flag from profiles structure (J Hocking)
!  1.6    04/08/2010  Move addsolar check to calling routine (J Hocking)
!  1.7    14/12/2010  Use traj0_sta%solar array to flag channels for which solar calculations
!                     should be performed (J Hocking)
!
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
! Imported Parameters:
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
  TYPE(rttov_chanprof) , INTENT(IN)    :: chanprof(:)
  LOGICAL(KIND=jplm)   , INTENT(IN)    :: solar(size(chanprof))
  INTEGER(KIND=jpim)   , INTENT(IN)    :: nlayers
  TYPE(rttov_path_pred), INTENT(IN)    :: predictors
  TYPE(rttov_path_pred), INTENT(INOUT) :: predictors_tl
  TYPE(opdp_path_Type ), INTENT(INOUT) :: opdp_path
  TYPE(opdp_path_Type ), INTENT(INOUT) :: opdp_path_tl
  TYPE(rttov_coef     ), INTENT(IN)    :: coef
  TYPE(rttov_fast_coef), INTENT(IN)    :: fast_coef
  REAL(KIND=jprb)      , INTENT(IN)    :: opdpsun_ref(nlayers, size(chanprof))
!INTF_END
!local variables:
  REAL   (KIND=jprb) :: opticaldepth_tl(nlayers, size(chanprof))
  REAL   (KIND=jprb) :: chanx
  INTEGER(KIND=jpim) :: lev         , lay, chan, j, nlevels
  INTEGER(KIND=jpim) :: prof
  INTEGER(KIND=jpim) :: ii
  REAL   (KIND=JPRB) :: t1, t2
  INTEGER(KIND=jpim) :: nchannels                               ! Number of radiances computed (channels used * profiles)
  REAL   (KIND=JPRB) :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_9_SOLAR_TL', 0_jpim, ZHOOK_HANDLE)
  nchannels = size(chanprof)
  nlevels   = nlayers + 1
!-----------------------------------------
!1. calculate layer gaseous optical depths
!-----------------------------------------
!--------------------------
!1.1 start with mixed gases
!--------------------------
  DO j = 1, nchannels
    chan  = chanprof(j)%chan
    prof  = chanprof(j)%prof
    IF (solar(j)) THEN
      DO lay = 1, nlayers
        opticaldepth_tl(lay, j) = fast_coef%mixedgas(lay, chan, 1) * predictors_tl%mixedgas(1, lay, prof)
        DO ii = 2, 8
          opticaldepth_tl(lay, j) =      &
            & opticaldepth_tl(lay, j) + fast_coef%mixedgas(lay, chan, ii) * predictors_tl%mixedgas(ii, lay, prof)
        ENDDO
        opticaldepth_tl(lay, j) =      &
          & opticaldepth_tl(lay, j) + fast_coef%mixedgas(lay, chan, 9) * predictors_tl%mixedgas(9, lay, prof)
        opticaldepth_tl(lay, j) =      &
          & opticaldepth_tl(lay, j) + fast_coef%mixedgas(lay, chan, 10) * predictors_tl%mixedgas(10, lay, prof)
      ENDDO
    ENDIF
  ENDDO
!--------------------
!1.2 add water vapour
!--------------------
  DO j = 1, nchannels
    chan  = chanprof(j)%chan
    chanx = coef%ff_cwn(chan)
    prof  = chanprof(j)%prof
    IF (solar(j)) THEN
      IF (chanx >= rttov9_wv2000_00 .AND. chanx < rttov9_wv2250_00) THEN
        DO lay = 1, nlayers
          t1 = fast_coef%watervapour(lay, chan, 1) * predictors_tl%watervapour(1, lay, prof) +      &
            & fast_coef%watervapour(lay, chan, 2) * predictors_tl%watervapour(2, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 3) * predictors_tl%watervapour(3, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 4) * predictors_tl%watervapour(4, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 5) * predictors_tl%watervapour(5, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 6) * predictors_tl%watervapour(6, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 7) * predictors_tl%watervapour(7, lay, prof)
          t2 = fast_coef%watervapour(lay, chan, 8) * predictors_tl%watervapour(14, lay, prof) +      &
            & fast_coef%watervapour(lay, chan, 9) * predictors_tl%watervapour(15, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 10) * predictors_tl%watervapour(10, lay, prof) +      &
            & fast_coef%watervapour(lay, chan, 11) * predictors_tl%watervapour(11, lay, prof) +      &
            & fast_coef%watervapour(lay, chan, 12) * predictors_tl%watervapour(16, lay, prof) +      &
            & fast_coef%watervapour(lay, chan, 13) * predictors_tl%watervapour(17, lay, prof)
          IF (coef%nco2 > 0) THEN
            t2 = t2 + fast_coef%watervapour(lay, chan, 14) * predictors_tl%co2(1, lay, prof)
          ENDIF
          IF (coef%nco > 0) THEN
            t2 = t2 + fast_coef%watervapour(lay, chan, 15) * predictors_tl%co(1, lay, prof)
          ENDIF
          opticaldepth_tl(lay, j) = opticaldepth_tl(lay, j) + t1 + t2
        ENDDO
      ELSE
        DO lay = 1, nlayers
          t1 = fast_coef%watervapour(lay, chan, 1) * predictors_tl%watervapour(1, lay, prof) +      &
            & fast_coef%watervapour(lay, chan, 2) * predictors_tl%watervapour(2, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 3) * predictors_tl%watervapour(3, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 4) * predictors_tl%watervapour(4, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 5) * predictors_tl%watervapour(5, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 6) * predictors_tl%watervapour(6, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 7) * predictors_tl%watervapour(7, lay, prof)
          t2 = fast_coef%watervapour(lay, chan, 8) * predictors_tl%watervapour(14, lay, prof) +      &
            & fast_coef%watervapour(lay, chan, 9) * predictors_tl%watervapour(15, lay, prof) +       &
            & fast_coef%watervapour(lay, chan, 10) * predictors_tl%watervapour(18, lay, prof) +      &
            & fast_coef%watervapour(lay, chan, 11) * predictors_tl%watervapour(11, lay, prof) +      &
            & fast_coef%watervapour(lay, chan, 12) * predictors_tl%watervapour(16, lay, prof) +      &
            & fast_coef%watervapour(lay, chan, 13) * predictors_tl%watervapour(19, lay, prof)
          IF (coef%nch4 > 0) THEN
            t2 = t2 + fast_coef%watervapour(lay, chan, 14) * 1.25 * predictors%ch4(1, lay, prof) ** 0.25 *      &
              & predictors_tl%ch4(1, lay, prof) + fast_coef%watervapour(lay, chan, 15) * (                      &
              & predictors_tl%ch4(1, lay, prof) * 0.25 * predictors%ch4(1, lay, prof) ** ( - 0.75) *       &
              & predictors%ch4(3, lay, prof) + predictors%ch4(1, lay, prof) ** 0.25 * predictors_tl%ch4(3, lay, prof))
          ENDIF
          opticaldepth_tl(lay, j) = opticaldepth_tl(lay, j) + t1 + t2
        ENDDO
      ENDIF
    ENDIF
  ENDDO
!-------------
!1.3 add ozone
!-------------
  IF (coef%nozone > 0) THEN
    DO j = 1, nchannels
      chan  = chanprof(j)%chan
      prof  = chanprof(j)%prof
      IF (solar(j)) THEN
        DO lay = 1, nlayers
          t1 = fast_coef%ozone(lay, chan, 1) * predictors_tl%ozone(1, lay, prof) +      &
            & fast_coef%ozone(lay, chan, 2) * predictors_tl%ozone(2, lay, prof) +       &
            & fast_coef%ozone(lay, chan, 3) * predictors_tl%ozone(12, lay, prof) +      &
            & fast_coef%ozone(lay, chan, 4) * predictors_tl%ozone(4, lay, prof) +       &
            & fast_coef%ozone(lay, chan, 5) * predictors_tl%ozone(5, lay, prof) +       &
            & fast_coef%ozone(lay, chan, 6) * predictors_tl%ozone(6, lay, prof)
          t2 = fast_coef%ozone(lay, chan, 7) * predictors_tl%ozone(7, lay, prof) +      &
            & fast_coef%ozone(lay, chan, 8) * predictors_tl%ozone(13, lay, prof) +      &
            & fast_coef%ozone(lay, chan, 9) * predictors_tl%ozone(9, lay, prof) +       &
            & fast_coef%ozone(lay, chan, 10) * predictors_tl%ozone(10, lay, prof) +     &
            & fast_coef%ozone(lay, chan, 11) * predictors_tl%ozone(11, lay, prof) +     &
            & fast_coef%ozone(lay, chan, 12) * predictors_tl%ozone(14, lay, prof) +     &
            & fast_coef%ozone(lay, chan, 13) * predictors_tl%ozone(15, lay, prof)
          opticaldepth_tl(lay, j) = opticaldepth_tl(lay, j) + t1 + t2
        ENDDO
      ENDIF
    ENDDO
  ENDIF
!------------------------------
!1.4 add Water Vapour Continuum
!------------------------------
  IF (coef%nwvcont > 0) THEN
    DO j = 1, nchannels
      chan = chanprof(j)%chan
      prof = chanprof(j)%prof
      IF (solar(j)) THEN
        DO lay = 1, nlayers
          DO ii = 1, coef%nwvcont
            opticaldepth_tl(lay, j) =      &
              & opticaldepth_tl(lay, j) + fast_coef%wvcont(lay, chan, ii) * predictors_tl%wvcont(ii, lay, prof)
          ENDDO
        ENDDO
      ENDIF
    ENDDO
  ENDIF
!-----------
!1.5 add CO2
!-----------
  IF (coef%nco2 > 0) THEN
    DO j = 1, nchannels
      chan  = chanprof(j)%chan
      chanx = coef%ff_cwn(chan)
      prof  = chanprof(j)%prof
      IF (solar(j)) THEN
        IF (chanx >= rttov9_wv2000_00 .AND. chanx < rttov9_wv2250_00) THEN
          DO lay = 1, nlayers
            t1 = fast_coef%co2(lay, chan, 1) * predictors_tl%co2(1, lay, prof) +      &
              & fast_coef%co2(lay, chan, 2) * predictors_tl%co2(2, lay, prof) +       &
              & fast_coef%co2(lay, chan, 3) * predictors_tl%co2(3, lay, prof) +       &
              & fast_coef%co2(lay, chan, 4) * predictors_tl%co2(4, lay, prof) +       &
              & fast_coef%co2(lay, chan, 5) * predictors_tl%co2(5, lay, prof) +       &
              & fast_coef%co2(lay, chan, 6) * predictors_tl%co2(7, lay, prof) +       &
              & fast_coef%co2(lay, chan, 7) * predictors_tl%co2(8, lay, prof)
            t2 = 0._Jprb
            IF (coef%nco > 0) THEN
              t2 = t2 + fast_coef%co2(lay, chan, 8) * predictors_tl%co(1, lay, prof)
            ENDIF
            t2 = t2 + fast_coef%co2(lay, chan, 9) * predictors_tl%co2(10, lay, prof) +      &
              & fast_coef%co2(lay, chan, 10) * predictors_tl%co2(11, lay, prof) +           &
              & fast_coef%co2(lay, chan, 11) * predictors_tl%co2(12, lay, prof) +           &
              & fast_coef%co2(lay, chan, 12) * predictors_tl%co2(13, lay, prof) +           &
              & fast_coef%co2(lay, chan, 13) * predictors_tl%co2(14, lay, prof) +           &
              & fast_coef%co2(lay, chan, 14) * predictors_tl%co2(15, lay, prof)
            opticaldepth_tl(lay, j) = opticaldepth_tl(lay, j) + t1 + t2
          ENDDO
        ELSE
          DO lay = 1, nlayers
            t1 = fast_coef%co2(lay, chan, 1) * predictors_tl%co2(1, lay, prof) +      &
              & fast_coef%co2(lay, chan, 2) * predictors_tl%co2(2, lay, prof) +       &
              & fast_coef%co2(lay, chan, 3) * predictors_tl%co2(3, lay, prof) +       &
              & fast_coef%co2(lay, chan, 4) * predictors_tl%co2(4, lay, prof) +       &
              & fast_coef%co2(lay, chan, 5) * predictors_tl%co2(5, lay, prof) +       &
              & fast_coef%co2(lay, chan, 6) * predictors_tl%co2(7, lay, prof)
            t2 = fast_coef%co2(lay, chan, 7) * predictors_tl%co2(8, lay, prof) +      &
              & fast_coef%co2(lay, chan, 8) * predictors_tl%co2(10, lay, prof) +      &
              & fast_coef%co2(lay, chan, 9) * predictors_tl%co2(11, lay, prof) +      &
              & fast_coef%co2(lay, chan, 10) * predictors_tl%co2(12, lay, prof) +     &
              & fast_coef%co2(lay, chan, 11) * predictors_tl%co2(13, lay, prof) +     &
              & fast_coef%co2(lay, chan, 12) * predictors_tl%co2(14, lay, prof) +     &
              & fast_coef%co2(lay, chan, 13) * predictors_tl%co2(15, lay, prof)
            opticaldepth_tl(lay, j) = opticaldepth_tl(lay, j) + t1 + t2
          ENDDO
        ENDIF
      ENDIF
    ENDDO
  ENDIF
!-----------
!1.6 add N2O
!-----------
  IF (coef%nn2o > 0) THEN
    DO j = 1, nchannels
      chan  = chanprof(j)%chan
      chanx = coef%ff_cwn(chan)
      prof  = chanprof(j)%prof
      IF (solar(j)) THEN
        IF (chanx >= rttov9_wv2000_00 .AND. chanx < rttov9_wv2250_00) THEN
          DO lay = 1, nlayers
            t1 = fast_coef%n2o(lay, chan, 1) * predictors_tl%n2o(1, lay, prof) +      &
              & fast_coef%n2o(lay, chan, 2) * predictors_tl%n2o(2, lay, prof) +       &
              & fast_coef%n2o(lay, chan, 3) * predictors_tl%n2o(3, lay, prof) +       &
              & fast_coef%n2o(lay, chan, 4) * predictors_tl%n2o(4, lay, prof) +       &
              & fast_coef%n2o(lay, chan, 5) * predictors_tl%n2o(5, lay, prof) +       &
              & fast_coef%n2o(lay, chan, 6) * predictors_tl%n2o(6, lay, prof) +       &
              & fast_coef%n2o(lay, chan, 7) * predictors_tl%n2o(7, lay, prof)
            t2 = fast_coef%n2o(lay, chan, 8) * predictors_tl%n2o(8, lay, prof) +      &
              & fast_coef%n2o(lay, chan, 9) * predictors_tl%n2o(11, lay, prof) +      &
              & fast_coef%n2o(lay, chan, 10) * predictors_tl%n2o(10, lay, prof)
            IF (coef%nco > 0) THEN
              t2 = t2 + fast_coef%n2o(lay, chan, 11) * predictors_tl%co(1, lay, prof) + fast_coef%n2o(lay, chan, 12) * ( &
                & 3 * predictors%co(1, lay, prof) ** 2 * predictors_tl%co(1, lay, prof) / &
                & predictors%co(8, lay, prof) -  &
                & predictors%co(1, lay, prof) ** 3 * predictors_tl%co(8, lay, prof) / &
                & predictors%co(8, lay, prof) ** 2)
            ENDIF
            t2 = t2 + fast_coef%n2o(lay, chan, 13) * predictors_tl%n2o(12, lay, prof) +      &
              & fast_coef%n2o(lay, chan, 14) * predictors_tl%n2o(13, lay, prof)
            opticaldepth_tl(lay, j) = opticaldepth_tl(lay, j) + t1 + t2
          ENDDO
        ELSE
          DO lay = 1, nlayers
            t1 = fast_coef%n2o(lay, chan, 1) * predictors_tl%n2o(1, lay, prof) +      &
              & fast_coef%n2o(lay, chan, 2) * predictors_tl%n2o(2, lay, prof) +       &
              & fast_coef%n2o(lay, chan, 3) * predictors_tl%n2o(3, lay, prof) +       &
              & fast_coef%n2o(lay, chan, 4) * predictors_tl%n2o(4, lay, prof) +       &
              & fast_coef%n2o(lay, chan, 5) * predictors_tl%n2o(5, lay, prof) +       &
              & fast_coef%n2o(lay, chan, 6) * predictors_tl%n2o(6, lay, prof) +       &
              & fast_coef%n2o(lay, chan, 7) * predictors_tl%n2o(7, lay, prof)
            t2 = fast_coef%n2o(lay, chan, 8) * predictors_tl%n2o(8, lay, prof) +      &
              & fast_coef%n2o(lay, chan, 9) * predictors_tl%n2o(11, lay, prof) +      &
              & fast_coef%n2o(lay, chan, 10) * predictors_tl%n2o(10, lay, prof) +     &
              & fast_coef%n2o(lay, chan, 11) * predictors_tl%n2o(12, lay, prof) +     &
              & fast_coef%n2o(lay, chan, 12) * predictors_tl%n2o(13, lay, prof)
            opticaldepth_tl(lay, j) = opticaldepth_tl(lay, j) + t1 + t2
          ENDDO
        ENDIF
      ENDIF
    ENDDO
  ENDIF
!-----------
!1.7 add CO
!-----------
  IF (coef%nco > 0) THEN
    DO j = 1, nchannels
      chan  = chanprof(j)%chan
      prof  = chanprof(j)%prof
      IF (solar(j)) THEN
        DO lay = 1, nlayers
          t1 = fast_coef%co(lay, chan, 1) * predictors_tl%co(1, lay, prof) +      &
            & fast_coef%co(lay, chan, 2) * predictors_tl%co(2, lay, prof) +       &
            & fast_coef%co(lay, chan, 3) * predictors_tl%co(3, lay, prof) +       &
            & fast_coef%co(lay, chan, 4) * predictors_tl%co(4, lay, prof) +       &
            & fast_coef%co(lay, chan, 5) * predictors_tl%co(5, lay, prof) +       &
            & fast_coef%co(lay, chan, 6) * predictors_tl%co(6, lay, prof)
          t2 = fast_coef%co(lay, chan, 7) * predictors_tl%co(7, lay, prof) +      &
            & fast_coef%co(lay, chan, 8) * predictors_tl%co(8, lay, prof) +       &
            & fast_coef%co(lay, chan, 9) * predictors_tl%co(9, lay, prof) +       &
            & fast_coef%co(lay, chan, 10) * predictors_tl%co(10, lay, prof) +     &
            & fast_coef%co(lay, chan, 11) * predictors_tl%co(12, lay, prof) +     &
            & fast_coef%co(lay, chan, 12) * predictors_tl%co(13, lay, prof)
          opticaldepth_tl(lay, j) = opticaldepth_tl(lay, j) + t1 + t2
        ENDDO
      ENDIF
    ENDDO
  ENDIF
!-----------
!1.8 add CH4
!-----------
  IF (coef%nch4 > 0) THEN
    DO j = 1, nchannels
      chan = chanprof(j)%chan
      prof = chanprof(j)%prof
      IF (solar(j)) THEN
        DO lay = 1, nlayers
          DO ii = 1, coef%nch4
            opticaldepth_tl(lay, j) =      &
              & opticaldepth_tl(lay, j) + fast_coef%ch4(lay, chan, ii) * predictors_tl%ch4(ii, lay, prof)
          ENDDO
        ENDDO
      ENDIF
    ENDDO
  ENDIF
!----------------------------------------
!2. Assemble layer optical depths
!----------------------------------------
! note that optical depth in the calculations is negative
! gamma correction done in rttov_transmit_9_solar
! check value is sensible and constrain if necessary.
  DO j = 1, nchannels
    IF (solar(j)) THEN
      DO lay = 1, nlayers
        IF (opdpsun_ref(lay, j) > 0.0_JPRB) THEN
          opticaldepth_tl(lay, j) = 0.0_JPRB
        ENDIF
      ENDDO
    ENDIF
  ENDDO
  DO j = 1, nchannels
    IF (solar(j)) THEN
      opdp_path_tl%sun_level_path2(1, j) = 0.0_jprb
      DO lev = 2, nlevels
        lay = lev - 1
        opdp_path_tl%sun_level_path2(lev, j) = opdp_path_tl%sun_level_path2(lev - 1, j) + opticaldepth_tl(lay, j)
      ENDDO
    ENDIF
  ENDDO
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_9_SOLAR_TL', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_opdep_9_solar_tl
