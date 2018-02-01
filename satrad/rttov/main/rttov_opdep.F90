! Description:
!> @file
!!   Calculates level-to-space optical profiles for each channel by
!!   applying the optical depth regression.
!!
!> @brief
!!   Calculates level-to-space optical profiles for each channel by
!!   applying the optical depth regression.
!!
!! @details
!!   This subroutine calculates optical depths for v7 and v8 predictors
!!   including mixed gases, water vapour, water vapour continuum,
!!   O3 and CO2. A scheme for absorption by cloud liquid water for MW
!!   sensors is also implemented.
!!
!!   Predictors (calculated previously) are multiplied by coefficients
!!   to obtain layer optical depths which are summed to obtain the
!!   profiles.
!!
!!   This subroutine operates on coefficient layers/levels.
!!
!!   NB The output optical depths are NEGATIVE numbers.
!!
!! @param[in]     nlayers         number of coefficient layers
!! @param[in]     chanprof        specifies channels and profiles to simulate
!! @param[in]     pred_info       top level predictors structure
!! @param[in]     predictors      pre-calculated predictors
!! @param[in]     aux             RTTOV profile_aux structure
!! @param[in]     coef            rttov_coef structure
!! @param[in]     fast_coef       coefficients
!! @param[in,out] opdp_path       calculated optical depth profiles
!! @param[out]    opdp_ref        reference layer optical depths (may include positive values)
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
SUBROUTINE rttov_opdep(  &
             nlayers,    &
             chanprof,   &
             pred_info,  &
             predictors, &
             aux,        &
             coef,       &
             fast_coef,  &
             opdp_path,  &
             opdp_ref)

  USE rttov_types, ONLY : &
        rttov_chanprof,   &
        rttov_coef,       &
        rttov_fast_coef,  &
        rttov_predictors, &
        rttov_path_pred,  &
        rttov_opdp_path,  &
        rttov_profile_aux
  USE parkind1, ONLY : jpim, jprb
!INTF_OFF
  USE rttov_const, ONLY : sensor_id_mw
  USE yomhook, ONLY : LHOOK, DR_HOOK
!INTF_ON
  IMPLICIT NONE

  INTEGER(KIND=jpim)      , INTENT(IN)         :: nlayers
  TYPE(rttov_chanprof)    , INTENT(IN)         :: chanprof(:)
  TYPE(rttov_predictors)  , INTENT(IN)         :: pred_info
  TYPE(rttov_path_pred)   , INTENT(IN), TARGET :: predictors(:)
  TYPE(rttov_coef)        , INTENT(IN)         :: coef
  TYPE(rttov_fast_coef)   , INTENT(IN), TARGET :: fast_coef(:)
  TYPE(rttov_profile_aux) , INTENT(IN)         :: aux
  TYPE(rttov_opdp_path)   , INTENT(INOUT)      :: opdp_path
  REAL(KIND=jprb)         , INTENT(OUT)        :: opdp_ref(nlayers,SIZE(chanprof))
!INTF_END

  REAL(KIND=jprb) :: od(nlayers) ! layer optical depths
  REAL(KIND=jprb), POINTER :: debye_prof(:,:)
  INTEGER(KIND=jpim) :: lev, lay, j, chan, prof, nlevels, ii, nchanprof
  ! cloud liquid water variables
  REAL   (KIND=jprb) :: zf, zf_sq, z34_dif, z45_dif, z1_sq, z2_sq, z1_div, z2_div
  REAL   (KIND=jprb) :: z1_den, z2_den, zastar, z1_prod, z2_prod, z3_prod, z4_prod
  REAL   (KIND=jprb) :: zbstar, zbstar_sq, za2star, za2star_sq, zdiv, zgstar
  REAL   (KIND=jprb) :: z1f_sq_z1_sq, z2f_sq_z2_sq

  REAL   (KIND=jprb) :: ZHOOK_HANDLE

  REAL(KIND=jprb) :: t(4), ztemp
  REAL(KIND=jprb), POINTER :: p(:,:), c(:,:)
!- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP', 0_jpim, ZHOOK_HANDLE)
  nchanprof = SIZE(chanprof)
  nlevels   = nlayers + 1

!-----------------------------------------
! Calculate layer gaseous optical depths
!-----------------------------------------

  DO j = 1, nchanprof
    chan = chanprof(j)%chan
    prof = chanprof(j)%prof

    t = 0._jprb
!-----------------------------
! Water vapour contribution
!-----------------------------
    IF (ASSOCIATED(fast_coef(chan)%watervapour)) THEN

      p => predictors(prof)%watervapour
      c => fast_coef(chan)%watervapour

      IF (coef%ncwater == 15) THEN ! support v8 WV predictors (12 instead of 15)
        DO lay = 1, nlayers
          t(1) = c(1, lay) * p(1, lay) +    &
                 c(2, lay) * p(2, lay) +    &
                 c(3, lay) * p(3, lay) +    &
                 c(4, lay) * p(4, lay)

          t(2) = c(5, lay) * p(5, lay) +    &
                 c(6, lay) * p(6, lay) +    &
                 c(7, lay) * p(7, lay) +    &
                 c(8, lay) * p(8, lay)

          t(3) = c(9, lay) * p(9, lay) +    &
                 c(10, lay) * p(10, lay) +  &
                 c(11, lay) * p(11, lay) +  &
                 c(12, lay) * p(12, lay)

          t(4) = c(13, lay) * p(13, lay) +  &
                 c(14, lay) * p(14, lay) +  &
                 c(15, lay) * p(15, lay)

          od(lay) = SUM(t(1:4))

        ENDDO
      ELSE ! SIZE(c ==12) for support v8 WV predictors (12 instead of 15)
        DO lay = 1, nlayers
          t(1) = c(1, lay) * p(1, lay) +   &
                 c(2, lay) * p(2, lay) +   &
                 c(3, lay) * p(3, lay) +   &
                 c(4, lay) * p(4, lay)

          t(2) = c(5, lay) * p(5, lay) +   &
                 c(6, lay) * p(6, lay) +   &
                 c(7, lay) * p(7, lay) +   &
                 c(8, lay) * p(8, lay)

          t(3) = c(9, lay)  * p(9, lay)  + &
                 c(10, lay) * p(10, lay) + &
                 c(11, lay) * p(11, lay) + &
                 c(12, lay) * p(12, lay)

          od(lay) = SUM(t(1:3))
        ENDDO
      ENDIF
    ELSE
      od = 0._jprb
    ENDIF

!--------------------------
! Mixed gases
!--------------------------
    IF (ASSOCIATED(fast_coef(chan)%mixedgas)) THEN
      p => predictors(prof)%mixedgas
      c => fast_coef(chan)%mixedgas

      IF (coef%nmixed == 10) THEN
        DO lay = 1, nlayers
          t(1) = c(1, lay) * p(1, lay) +     &
                 c(2, lay) * p(2, lay) +     &
                 c(3, lay) * p(3, lay) +     &
                 c(4, lay) * p(4, lay)

          t(2) = c(5, lay) * p(5, lay) +     &
                 c(6, lay) * p(6, lay) +     &
                 c(7, lay) * p(7, lay) +     &
                 c(8, lay) * p(8, lay)

          od(lay) = od(lay) +                &
                    t(1) + t(2) +            &
                    c(9, lay)  * p(9, lay) + &
                    c(10, lay) * p(10, lay)
        ENDDO
      ELSE
        DO lay = 1, nlayers
          od(lay) = od(lay) + DOT_PRODUCT(c(:,lay), p(:,lay))
        ENDDO
      ENDIF
    ENDIF

!-------------
! Ozone
!-------------
    IF (coef%nozone > 0) THEN
      IF (ASSOCIATED(fast_coef(chan)%ozone)) THEN
        p => predictors(prof)%ozone
        c => fast_coef(chan)%ozone

        DO lay = 1, nlayers
          t(1) = c(1, lay) * p(1, lay) +      &
                 c(2, lay) * p(2, lay) +      &
                 c(3, lay) * p(3, lay) +      &
                 c(4, lay) * p(4, lay)

          t(2) = c(5, lay) * p(5, lay) +      &
                 c(6, lay) * p(6, lay) +      &
                 c(7, lay) * p(7, lay) +      &
                 c(8, lay) * p(8, lay)

          od(lay) = od(lay) + t(1) + t(2) +   &
                    c(9, lay) * p(9, lay)   + &
                    c(10, lay) * p(10, lay) + &
                    c(11, lay) * p(11, lay)
        ENDDO
      ENDIF
    ENDIF

!------------------------------
! Water Vapour Continuum (v8 predictors)
!------------------------------
    IF (coef%nwvcont > 0) THEN
      IF (ASSOCIATED(fast_coef(chan)%wvcont)) THEN
        p => predictors(prof)%wvcont
        c => fast_coef(chan)%wvcont

        DO lay = 1, nlayers
          od(lay) = od(lay) + &
            DOT_PRODUCT(c(:, lay), p(:, lay))
        ENDDO
      ENDIF
    ENDIF

!-----------
! CO2 (v8 predictors)
!-----------
    IF (coef%nco2 > 0) THEN
      IF (ASSOCIATED(fast_coef(chan)%co2)) THEN
        p => predictors(prof)%co2
        c => fast_coef(chan)%co2

        DO lay = 1, nlayers
          od(lay) = od(lay) + &
            DOT_PRODUCT(c(:, lay), p(:, lay))
        ENDDO
      ENDIF
    ENDIF

!--------------------
! Cloud liquid water (MW only)
!--------------------
  IF (coef%id_sensor == sensor_id_mw) THEN
    IF (pred_info%ncloud > 0) THEN
        debye_prof => aux%debye_prof(:, :, prof)
        DO lay = 1, nlayers
          lev = lay + 1
          IF (lev >= coef%mwcldtop) THEN
            zf = coef%frequency_ghz(chan)
            zf_sq                = zf * zf
            z1_sq                = debye_prof(1, lev) * debye_prof(1, lev)
            z2_sq                = debye_prof(2, lev) * debye_prof(2, lev)
            z34_dif              = debye_prof(3, lev) - debye_prof(4, lev)
            z45_dif              = debye_prof(4, lev) - debye_prof(5, lev)
            z1f_sq_z1_sq         = zf_sq + z1_sq
            z2f_sq_z2_sq         = zf_sq + z2_sq
            z1_div               = 1.0_jprb / z1f_sq_z1_sq
            z2_div               = 1.0_jprb / z2f_sq_z2_sq
            z1_den               = z34_dif * z1_div
            z2_den               = z45_dif * z2_div
            zastar               = debye_prof(3, lev) - zf_sq * (z1_den + z2_den)
            z1_prod              = z34_dif * debye_prof(1, lev)
            z2_prod              = z1_prod * z1_div
            z3_prod              = z45_dif * debye_prof(2, lev)
            z4_prod              = z3_prod * z2_div
            zbstar               =  - zf * (z2_prod + z4_prod)
            zbstar_sq            = zbstar * zbstar
            za2star              = zastar + 2.0_jprb
            za2star_sq           = za2star * za2star
            zdiv = za2star_sq + zbstar_sq
            zgstar               =  - 3.0_jprb * zbstar / zdiv
            od(lay) = od(lay) - 1.5_jprb * zf * zgstar * predictors(prof)%clw(lay)
          ENDIF
        ENDDO
      ENDIF
    ENDIF

!------------------------------------------
! Pressure-modulated cell (pmc) sensors
!------------------------------------------
    IF (coef%pmc_shift) THEN
      DO ii = 1, coef%pmc_nvar
        DO lay = 1, coef%pmc_nlay
          od(lay) = od(lay) + &
            coef%pmc_coef(lay, chan, ii) * predictors(prof)%pmc(ii, lay, chan)
        ENDDO
      ENDDO
    ENDIF

!----------------------------------------
! Assemble layer optical depths
!----------------------------------------

    opdp_ref(:,j) = od(:)
! level to space optical depths
    opdp_path%atm_level(1, j) = 0.0_jprb
! Introduce ztemp to stop store followed by load in this recursive loop (DJS)
    ztemp = 0.0_jprb
    DO lev = 2, nlevels
      lay = lev - 1
      IF (od(lay) < 0._jprb) THEN
        ztemp = ztemp + od(lay)
        opdp_path%atm_level(lev, j) = ztemp
      ELSE
        opdp_path%atm_level(lev, j) = opdp_path%atm_level(lev-1, j)
      ENDIF
    ENDDO
  ENDDO

  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_opdep
