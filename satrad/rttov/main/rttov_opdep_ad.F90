! Description:
!> @file
!!   AD of optical depth calculation (v7 and v8 predictors).
!!
!> @brief
!!   AD of optical depth calculation (v7 and v8 predictors).
!!
!! @param[in]     nlayers         number of coefficient layers
!! @param[in]     chanprof        specifies channels and profiles to simulate
!! @param[in]     pred_info       top level predictors structure
!! @param[in]     predictors      pre-calculated predictors
!! @param[in,out] predictors_ad   increments in predictors
!! @param[in]     aux             RTTOV profile_aux structure
!! @param[in,out] aux_ad          increments in RTTOV profile_aux structure
!! @param[in]     coef            rttov_coef structure
!! @param[in]     fast_coef       coefficients
!! @param[in,out] opdp_path_ad    optical depth profile increments
!! @param[in]     opdp_ref        reference layer optical depths from direct call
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
SUBROUTINE rttov_opdep_ad( &
             nlayers,       &
             chanprof,      &
             pred_info,     &
             predictors,    &
             predictors_ad, &
             aux,           &
             aux_ad,        &
             coef,          &
             fast_coef,     &
             opdp_path_ad,  &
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

  INTEGER(KIND=jpim)     , INTENT(IN)    :: nlayers
  TYPE(rttov_chanprof)   , INTENT(IN)    :: chanprof(:)
  TYPE(rttov_predictors) , INTENT(IN)    :: pred_info
  TYPE(rttov_path_pred)  , INTENT(IN)    :: predictors(:)
  TYPE(rttov_path_pred)  , INTENT(INOUT) :: predictors_ad(:)
  TYPE(rttov_coef)       , INTENT(IN)    :: coef
  TYPE(rttov_fast_coef)  , INTENT(IN)    :: fast_coef(:)
  TYPE(rttov_profile_aux), INTENT(IN)    :: aux
  TYPE(rttov_profile_aux), INTENT(INOUT) :: aux_ad
  TYPE(rttov_opdp_path)  , INTENT(INOUT) :: opdp_path_ad
  REAL(KIND=jprb)        , INTENT(IN)    :: opdp_ref(nlayers,SIZE(chanprof))
!INTF_END

  REAL(KIND=jprb) :: od_ad(nlayers)
  REAL(KIND=jprb), POINTER :: p_ad(:,:), c(:,:)
  REAL(KIND=jprb), POINTER :: debye_prof(:,:)
  REAL(KIND=jprb), POINTER :: debye_prof_ad(:,:)
  INTEGER(KIND=jpim) :: lev, lay, chan, prof, j, nlevels, ii, nchanprof
  ! cloud liquid water variables
  REAL   (KIND=jprb) :: zf, zf_sq, z34_dif, z45_dif, z1_sq, z2_sq, z1_div, z2_div
  REAL   (KIND=jprb) :: z1_den, z2_den, zastar, z1_prod, z2_prod, z3_prod, z4_prod
  REAL   (KIND=jprb) :: zbstar, zbstar_sq, za2star, za2star_sq, zdiv, zgstar
  REAL   (KIND=jprb) :: z1f_sq_z1_sq, z2f_sq_z2_sq
  REAL   (KIND=jprb) :: z34_dif_ad, z45_dif_ad, z1_sq_ad, z2_sq_ad, z1_div_ad, z2_div_ad
  REAL   (KIND=jprb) :: z1_den_ad, z2_den_ad, zastar_ad, z1_prod_ad, z2_prod_ad, z3_prod_ad, z4_prod_ad
  REAL   (KIND=jprb) :: zbstar_ad, zbstar_sq_ad, za2star_ad, za2star_sq_ad, zdiv_ad, zgstar_ad
  REAL   (KIND=jprb) :: z1f_sq_z1_sq_ad, z2f_sq_z2_sq_ad, ztemp

  REAL   (KIND=jprb) :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_AD', 0_jpim, ZHOOK_HANDLE)
  nchanprof = SIZE(chanprof)
  nlevels   = nlayers + 1

!----------------------------------------
! Assemble layer optical depths
!----------------------------------------
! note that optical depth in the calculations is negative
  DO j = 1, nchanprof
    chan = chanprof(j)%chan
    prof = chanprof(j)%prof

    ztemp = opdp_path_ad%atm_level(nlevels, j)
    DO lev = nlevels, 2,  - 1
      lay = lev - 1
      IF (opdp_ref(lay,j) < 0._jprb) THEN
        od_ad(lay) = ztemp
        ztemp = ztemp + opdp_path_ad%atm_level(lev - 1, j)
      ELSE
        ztemp = ztemp + opdp_path_ad%atm_level(lev - 1, j)
        od_ad(lay) = 0.0_jprb
      ENDIF
    ENDDO
    opdp_path_ad%atm_level(1, j) = 0.0_jprb

!DAR need this again?
    opdp_path_ad%atm_level(2:, j) = 0.0_jprb

!------------------------------------------
! Pressure-modulated cell (pmc) sensors
!------------------------------------------
    IF (coef%pmc_shift) THEN
      DO ii = 1, coef%pmc_nvar
        DO lay = 1, coef%pmc_nlay
          predictors_ad(prof)%pmc(ii, lay, chan) = &
            predictors_ad(prof)%pmc(ii, lay, chan) +              &
            od_ad(lay) * coef%pmc_coef(lay, chan, ii)
        ENDDO
      ENDDO
    ENDIF

!--------------------
! Cloud liquid water (MW only)
!--------------------
    IF (coef%id_sensor == sensor_id_mw) THEN
      IF (pred_info%ncloud > 0) THEN
        debye_prof => aux%debye_prof(:, :, prof)
        debye_prof_ad => aux_ad%debye_prof(:, :, prof)
!cdir nodep
        DO lay = nlayers, 1,  - 1
          lev = lay + 1
          IF (lev >= coef%mwcldtop) THEN
! Repeat direct code
            zf = coef%frequency_ghz(chan)
            zf_sq = zf * zf
            z1_sq = debye_prof(1, lev) * debye_prof(1, lev)
            z2_sq = debye_prof(2, lev) * debye_prof(2, lev)
            z34_dif                      = debye_prof(3, lev) - debye_prof(4, lev)
            z45_dif                      = debye_prof(4, lev) - debye_prof(5, lev)
            z1f_sq_z1_sq                 = zf_sq + z1_sq
            z2f_sq_z2_sq                 = zf_sq + z2_sq
            z1_div = 1.0_jprb / z1f_sq_z1_sq
            z2_div = 1.0_jprb / z2f_sq_z2_sq
            z1_den = z34_dif * z1_div
            z2_den = z45_dif * z2_div
            zastar = debye_prof(3, lev) - zf_sq * (z1_den + z2_den)
            z1_prod                      = z34_dif * debye_prof(1, lev)
            z2_prod                      = z1_prod * z1_div
            z3_prod                      = z45_dif * debye_prof(2, lev)
            z4_prod                      = z3_prod * z2_div
            zbstar =  - zf * (z2_prod + z4_prod)
            zbstar_sq                    = zbstar * zbstar
            za2star                      = zastar + 2.0_jprb
            za2star_sq                   = za2star * za2star
            zdiv = za2star_sq + zbstar_sq
            zgstar =  - 3.0_jprb * zbstar / zdiv
! Now compute Adjoint code
!opticaldepth_ad(lay,j)= opticaldepth_ad(lay,j)
            zgstar_ad                    = od_ad(lay) * ( - 1.5_jprb * zf * predictors(prof)%clw(lay))
            predictors_ad(prof)%clw(lay) =      &
               predictors_ad(prof)%clw(lay) + od_ad(lay) * ( - 1.5_jprb * zf * zgstar)
            zbstar_ad                    =  - 3.0_jprb * zgstar_ad / zdiv
            zdiv_ad                      = 3.0_jprb * zgstar_ad * zbstar / (zdiv * zdiv)
!zgstar_ad =  0.
            za2star_sq_ad                = zdiv_ad
            zbstar_sq_ad                 = zdiv_ad
!zdiv_ad       = 0.
            za2star_ad                   = 2.0_jprb * za2star * za2star_sq_ad
!za2star_sq_ad = 0.
            zastar_ad                    = za2star_ad
!za2star_ad    = 0.
            zbstar_ad                    = zbstar_ad + 2.0_jprb * zbstar * zbstar_sq_ad
!zbstar_sq_ad  = 0.
            z2_prod_ad                   =  - zf * zbstar_ad
            z4_prod_ad                   =  - zf * zbstar_ad
!zbstar_ad     = 0.
            z3_prod_ad                   = z2_div * z4_prod_ad
            z2_div_ad                    = z3_prod * z4_prod_ad
!z4_prod_ad    = 0.
            z45_dif_ad                   = debye_prof(2, lev) * z3_prod_ad
            debye_prof_ad(2, lev)        = debye_prof_ad(2, lev) + z45_dif * z3_prod_ad
!z3_prod_ad           = 0.
            z1_prod_ad                   = z1_div * z2_prod_ad
            z1_div_ad                    = z1_prod * z2_prod_ad
!z2_prod_ad    = 0.
            z34_dif_ad                   = debye_prof(1, lev) * z1_prod_ad
            debye_prof_ad(1, lev)        = debye_prof_ad(1, lev) + z34_dif * z1_prod_ad
!z1_prod_ad           = 0.
            debye_prof_ad(3, lev)        = debye_prof_ad(3, lev) + zastar_ad
            z1_den_ad                    =  - zf_sq * zastar_ad
            z2_den_ad                    =  - zf_sq * zastar_ad
!zastar_ad            = 0.
            z2_div_ad                    = z2_div_ad + z45_dif * z2_den_ad
            z45_dif_ad                   = z45_dif_ad + z2_div * z2_den_ad
!z2_den_ad     = 0.
            z1_div_ad                    = z1_div_ad + z34_dif * z1_den_ad
            z34_dif_ad                   = z34_dif_ad + z1_div * z1_den_ad
!z1_den_ad     = 0.
            z2f_sq_z2_sq_ad              =  - z2_div_ad / (z2f_sq_z2_sq * z2f_sq_z2_sq)
!z2_div_ad       = 0.
            z1f_sq_z1_sq_ad              =  - z1_div_ad / (z1f_sq_z1_sq * z1f_sq_z1_sq)
!z1_div_ad       = 0.
            z2_sq_ad                     = z2f_sq_z2_sq_ad
!z2f_sq_z2_sq_ad = 0.
            z1_sq_ad                     = z1f_sq_z1_sq_ad
!z1f_sq_z1_sq_ad = 0.
            debye_prof_ad(4, lev)        = debye_prof_ad(4, lev) + z45_dif_ad
            debye_prof_ad(5, lev)        = debye_prof_ad(5, lev) - z45_dif_ad
!z45_dif_ad           = 0.
            debye_prof_ad(3, lev)        = debye_prof_ad(3, lev) + z34_dif_ad
            debye_prof_ad(4, lev)        = debye_prof_ad(4, lev) - z34_dif_ad
!z34_dif_ad           = 0.
            debye_prof_ad(2, lev)        = debye_prof_ad(2, lev) + z2_sq_ad * 2.0_jprb * debye_prof(2, lev)
!z2_sq_ad             = 0.
            debye_prof_ad(1, lev)        = debye_prof_ad(1, lev) + z1_sq_ad * 2.0_jprb * debye_prof(1, lev)
!z1_sq_ad             = 0.
          ENDIF
        ENDDO
      ENDIF
    ENDIF

!-----------
! CO2 (v8 predictors)
!-----------
    IF (coef%nco2 > 0) THEN
      IF (ASSOCIATED(fast_coef(chan)%co2)) THEN
        p_ad => predictors_ad(prof)%co2
        c => fast_coef(chan)%co2

        DO lay = 1, nlayers
          p_ad(:, lay) = p_ad(:, lay) + c(:, lay) * od_ad(lay)
        ENDDO
      ENDIF
    ENDIF

!------------------------------
! Water Vapour Continuum (v8 predictors)
!------------------------------
    IF (coef%nwvcont > 0) THEN
      IF (ASSOCIATED(fast_coef(chan)%wvcont)) THEN
        p_ad => predictors_ad(prof)%wvcont
        c => fast_coef(chan)%wvcont

        DO lay = 1, nlayers
          p_ad(:, lay) = p_ad(:, lay) + c(:, lay) * od_ad(lay)
        ENDDO
      ENDIF
    ENDIF

!-------------
! Ozone
!-------------
    IF (coef%nozone > 0) THEN
      IF (ASSOCIATED(fast_coef(chan)%ozone)) THEN
        p_ad => predictors_ad(prof)%ozone
        c => fast_coef(chan)%ozone

        DO lay = 1, nlayers
          p_ad(:, lay) = p_ad(:, lay) + c(:, lay) * od_ad(lay)
        ENDDO
      ENDIF
    ENDIF

!--------------------------
! Mixed gases
!--------------------------
    IF (ASSOCIATED(fast_coef(chan)%mixedgas)) THEN
      p_ad => predictors_ad(prof)%mixedgas
      c => fast_coef(chan)%mixedgas

      DO lay = 1, nlayers
        p_ad(:, lay) = p_ad(:, lay) + c(:, lay) * od_ad(lay)
      ENDDO
    ENDIF

!--------------------
! Water vapour
!--------------------
    IF (ASSOCIATED(fast_coef(chan)%watervapour)) THEN
      p_ad => predictors_ad(prof)%watervapour
      c => fast_coef(chan)%watervapour

      DO lay = 1, nlayers
        p_ad(:, lay) = p_ad(:, lay) + c(:, lay) * od_ad(lay)
      ENDDO
    ENDIF
  ENDDO

  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_AD', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_opdep_ad
