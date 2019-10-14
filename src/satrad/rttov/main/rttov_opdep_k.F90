! Description:
!> @file
!!   Jacobian of optical depth calculation (v7 and v8 predictors).
!!
!> @brief
!!   Jacobian of optical depth calculation (v7 and v8 predictors).
!!
!! @param[in]     nlayers         number of coefficient layers
!! @param[in]     chanprof        specifies channels and profiles to simulate
!! @param[in]     pred_info       top level predictors structure
!! @param[in]     predictors      pre-calculated predictors
!! @param[in,out] predictors_k    increments in predictors
!! @param[in]     aux             RTTOV profile_aux structure
!! @param[in,out] aux_k           increments in RTTOV profile_aux structure
!! @param[in]     coef            rttov_coef structure
!! @param[in]     fast_coef       coefficients
!! @param[in,out] opdp_path_k     optical depth profile increments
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
SUBROUTINE rttov_opdep_k( &
             nlayers,      &
             chanprof,     &
             pred_info,    &
             predictors,   &
             predictors_k, &
             aux,          &
             aux_k,        &
             coef,         &
             fast_coef,    &
             opdp_path_k,  &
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

  INTEGER(KIND=jpim)      , INTENT(IN)    :: nlayers
  TYPE(rttov_chanprof)    , INTENT(IN)    :: chanprof(:)
  TYPE(rttov_predictors)  , INTENT(IN)    :: pred_info
  TYPE(rttov_path_pred)   , INTENT(IN)    :: predictors(:)
  TYPE(rttov_path_pred)   , INTENT(INOUT) :: predictors_k(:)
  TYPE(rttov_coef)        , INTENT(IN)    :: coef
  TYPE(rttov_fast_coef)   , INTENT(IN)    :: fast_coef(:)
  TYPE(rttov_profile_aux) , INTENT(IN)    :: aux
  TYPE(rttov_profile_aux) , INTENT(INOUT) :: aux_k
  TYPE(rttov_opdp_path)   , INTENT(INOUT) :: opdp_path_k
  REAL(KIND=jprb)         , INTENT(IN)    :: opdp_ref(nlayers,SIZE(chanprof))
!INTF_END

  REAL(KIND=jprb)          :: od_k(nlayers)
  REAL(KIND=jprb), POINTER :: p_k(:,:), c(:,:)
  REAL(KIND=jprb), POINTER :: debye_prof(:,:)
  REAL(KIND=jprb), POINTER :: debye_prof_k(:,:)
  INTEGER(KIND=jpim)       :: lev, lay, chan, prof, j, nlevels, ii, nchanprof

  ! cloud liquid water variables
  REAL   (KIND=jprb) :: zf, zf_sq, z34_dif, z45_dif, z1_sq, z2_sq, z1_div, z2_div
  REAL   (KIND=jprb) :: z1_den, z2_den, zastar, z1_prod, z2_prod, z3_prod, z4_prod
  REAL   (KIND=jprb) :: zbstar, zbstar_sq, za2star, za2star_sq, zdiv, zgstar
  REAL   (KIND=jprb) :: z1f_sq_z1_sq, z2f_sq_z2_sq
  REAL   (KIND=jprb) :: z34_dif_k, z45_dif_k, z1_sq_k, z2_sq_k, z1_div_k, z2_div_k
  REAL   (KIND=jprb) :: z1_den_k, z2_den_k, zastar_k, z1_prod_k, z2_prod_k, z3_prod_k, z4_prod_k
  REAL   (KIND=jprb) :: zbstar_k, zbstar_sq_k, za2star_k, za2star_sq_k, zdiv_k, zgstar_k
  REAL   (KIND=jprb) :: z1f_sq_z1_sq_k, z2f_sq_z2_sq_k, ztemp

  REAL   (KIND=jprb) :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_K', 0_jpim, ZHOOK_HANDLE)
  nchanprof = SIZE(chanprof)
  nlevels   = nlayers + 1

!----------------------------------------
! Assemble layer optical depths
!----------------------------------------
! note that optical depth in the calculations is negative
  DO j = 1, nchanprof
    chan = chanprof(j)%chan
    prof = chanprof(j)%prof

    ztemp = opdp_path_k%atm_level(nlevels, j)

    DO lev = nlevels, 2,  - 1
      lay = lev - 1
      IF (opdp_ref(lay,j) < 0._jprb) THEN
        od_k(lay) = ztemp
        ztemp = ztemp + opdp_path_k%atm_level(lev - 1, j)
      ELSE
        ztemp = ztemp + opdp_path_k%atm_level(lev - 1, j)
        od_k(lay) = 0.0_jprb
      ENDIF
    ENDDO
    opdp_path_k%atm_level(1, j) = 0.0_jprb
!
!!DAR need this again?
    opdp_path_k%atm_level(2:, j) = 0.0_jprb

!------------------------------------------
! Pressure-modulated cell (pmc) sensors
!------------------------------------------
    IF (coef%pmc_shift) THEN
      DO ii = 1, coef%pmc_nvar
        DO lay = 1, coef%pmc_nlay
          predictors_k(j)%pmc(ii, lay, chan) = &
!            predictors_k(j)%pmc(ii, lay, chan) +              &
            od_k(lay) * coef%pmc_coef(lay, chan, ii)
        ENDDO
      ENDDO
    ENDIF

!--------------------
!1.9 add liquid water (MW only)
!--------------------
    IF (coef%id_sensor == sensor_id_mw) THEN
      IF (pred_info%ncloud > 0) THEN
        debye_prof => aux%debye_prof(:, :, prof)
        debye_prof_k => aux_k%debye_prof(:, :, j)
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
!opticaldepth_k(lay,j)= opticaldepth_k(lay,j)
            zgstar_k                    = od_k(lay) * ( - 1.5_jprb * zf * predictors(prof)%clw(lay))
            predictors_k(j)%clw(lay) = & ! predictors_k(j)%clw(lay) +
               od_k(lay) * ( - 1.5_jprb * zf * zgstar)
            zbstar_k                    =  - 3.0_jprb * zgstar_k / zdiv
            zdiv_k                      = 3.0_jprb * zgstar_k * zbstar / (zdiv * zdiv)
!zgstar_k =  0.
            za2star_sq_k                = zdiv_k
            zbstar_sq_k                 = zdiv_k
!zdiv_k       = 0.
            za2star_k                   = 2.0_jprb * za2star * za2star_sq_k
!za2star_sq_k = 0.
            zastar_k                    = za2star_k
!za2star_k    = 0.
            zbstar_k                    = zbstar_k + 2.0_jprb * zbstar * zbstar_sq_k
!zbstar_sq_k  = 0.
            z2_prod_k                   =  - zf * zbstar_k
            z4_prod_k                   =  - zf * zbstar_k
!zbstar_k     = 0.
            z3_prod_k                   = z2_div * z4_prod_k
            z2_div_k                    = z3_prod * z4_prod_k
!z4_prod_k    = 0.
            z45_dif_k                   = debye_prof(2, lev) * z3_prod_k
            debye_prof_k(2, lev)        = debye_prof_k(2, lev) + z45_dif * z3_prod_k
!z3_prod_k           = 0.
            z1_prod_k                   = z1_div * z2_prod_k
            z1_div_k                    = z1_prod * z2_prod_k
!z2_prod_k    = 0.
            z34_dif_k                   = debye_prof(1, lev) * z1_prod_k
            debye_prof_k(1, lev)        = debye_prof_k(1, lev) + z34_dif * z1_prod_k
!z1_prod_k           = 0.
            debye_prof_k(3, lev)        = debye_prof_k(3, lev) + zastar_k
            z1_den_k                    =  - zf_sq * zastar_k
            z2_den_k                    =  - zf_sq * zastar_k
!zastar_k            = 0.
            z2_div_k                    = z2_div_k + z45_dif * z2_den_k
            z45_dif_k                   = z45_dif_k + z2_div * z2_den_k
!z2_den_k     = 0.
            z1_div_k                    = z1_div_k + z34_dif * z1_den_k
            z34_dif_k                   = z34_dif_k + z1_div * z1_den_k
!z1_den_k     = 0.
            z2f_sq_z2_sq_k              =  - z2_div_k / (z2f_sq_z2_sq * z2f_sq_z2_sq)
!z2_div_k       = 0.
            z1f_sq_z1_sq_k              =  - z1_div_k / (z1f_sq_z1_sq * z1f_sq_z1_sq)
!z1_div_k       = 0.
            z2_sq_k                     = z2f_sq_z2_sq_k
!z2f_sq_z2_sq_k = 0.
            z1_sq_k                     = z1f_sq_z1_sq_k
!z1f_sq_z1_sq_k = 0.
            debye_prof_k(4, lev)        = debye_prof_k(4, lev) + z45_dif_k
            debye_prof_k(5, lev)        = debye_prof_k(5, lev) - z45_dif_k
!z45_dif_k           = 0.
            debye_prof_k(3, lev)        = debye_prof_k(3, lev) + z34_dif_k
            debye_prof_k(4, lev)        = debye_prof_k(4, lev) - z34_dif_k
!z34_dif_k           = 0.
            debye_prof_k(2, lev)        = debye_prof_k(2, lev) + z2_sq_k * 2.0_jprb * debye_prof(2, lev)
!z2_sq_k             = 0.
            debye_prof_k(1, lev)        = debye_prof_k(1, lev) + z1_sq_k * 2.0_jprb * debye_prof(1, lev)
!z1_sq_k             = 0.
          ELSE
            predictors_k(j)%clw(lay) = 0._jprb ! initialisation moved to here from init_predictors
          ENDIF
        ENDDO
      ENDIF
    ENDIF

!-----------
! CO2 (v8 predictors)
!-----------
    IF (coef%nco2 > 0) THEN
      IF (ASSOCIATED(fast_coef(chan)%co2)) THEN
        p_k => predictors_k(j)%co2
        c => fast_coef(chan)%co2

        DO lay = 1, nlayers
          p_k(:, lay) = c(:, lay) * od_k(lay)
        ENDDO
      ENDIF
    ENDIF

!------------------------------
! Water Vapour Continuum (v8 predictors)
!------------------------------
    IF (coef%nwvcont > 0) THEN
      IF (ASSOCIATED(fast_coef(chan)%wvcont)) THEN
        p_k => predictors_k(j)%wvcont
        c => fast_coef(chan)%wvcont

        DO lay = 1, nlayers
          p_k(:, lay) = c(:, lay) * od_k(lay)
        ENDDO
      ENDIF
    ENDIF

!-------------
! Ozone
!-------------
    IF (coef%nozone > 0) THEN
      IF (ASSOCIATED(fast_coef(chan)%ozone)) THEN
        p_k => predictors_k(j)%ozone
        c => fast_coef(chan)%ozone
        DO lay = 1, nlayers
          p_k(:, lay) = c(:, lay) * od_k(lay)
        ENDDO
      ELSE
        predictors_k(j)%ozone = 0._jprb
      ENDIF
    ENDIF
!--------------------------
! Mixed gases
!--------------------------
    IF (ASSOCIATED(fast_coef(chan)%mixedgas)) THEN
      p_k => predictors_k(j)%mixedgas
      c => fast_coef(chan)%mixedgas

      DO lay = 1, nlayers
        p_k(:, lay) = c(:, lay) * od_k(lay)
      ENDDO
    ELSE
      predictors_k(j)%mixedgas = 0._jprb
    ENDIF
!--------------------
! Water vapour
!--------------------
    IF (ASSOCIATED(fast_coef(chan)%watervapour)) THEN
      p_k => predictors_k(j)%watervapour
      c => fast_coef(chan)%watervapour
      DO lay = 1, nlayers
        p_k(:, lay) = c(:, lay) * od_k(lay)
      ENDDO
    ELSE
      predictors_k(j)%watervapour = 0._jprb
    ENDIF
  ENDDO

  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_K', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_opdep_k
