! Description:
!> @file
!!   AD of combined optical properties of aerosols and/or clouds.
!
!> @brief
!!   AD of combined optical properties of aerosols and/or clouds.
!!
!! @details
!!   AD of combined optical properties of aerosols and/or clouds.
!!
!! @param[in]     nlayers                          number of layers in input profile
!! @param[in]     chanprof                         specifies channels and profiles to simulate
!! @param[in]     opts                             options to configure the simulations
!! @param[in]     dom_nstr                         number of DOM streams
!! @param[in]     aux                              additional internal profile variables
!! @param[in,out] aux_ad                           additional internal profile variable increments
!! @param[in]     ircld                            computed cloud column data
!! @param[in]     profiles                         input atmospheric profiles and surface variables
!! @param[in,out] profiles_ad                      atmospheric profiles and surface variable increments
!! @param[in]     profiles_int                     profiles in internal units
!! @param[in,out] profiles_int_ad                  profile increments in internal units
!! @param[in]     aer_opt_param                    explicit aerosol optical properties per channel (optional)
!! @param[in]     cld_opt_param                    explicit cloud optical properties per channel (optional)
!! @param[in]     do_thermal                       flag to indicate if any thermal (emissive) simulations are being performed
!! @param[in]     thermal                          per-channel flag to indicate if thermal (emissive) simulations are being
!!                                                 performed
!! @param[in]     do_solar                         flag to indicate if any solar simulations are being performed
!! @param[in]     solar                            per-channel flag to indicate if any solar simulations are being performed
!! @param[in]     coef                             optical depth coefficients structure
!! @param[in]     coef_scatt_ir                    IR scattering coefficients structure
!! @param[in]     optp                             optical properties coefficients structure
!! @param[in]     raytracing                       raytracing structure
!! @param[in,out] raytracing_ad                    AD of raytracing structure
!! @param[in]     transmission_scatt_ir            computed optical depths
!! @param[in,out] transmission_scatt_ir_ad         computed optical depth increments
!! @param[in,out] transmission_scatt_ir_dyn        computed optical depths per cloud column and phase functions
!! @param[in,out] transmission_scatt_ir_dyn_ad     computed optical depth increments per cloud column and phase function
!!                                                 increments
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
SUBROUTINE rttov_opdpscattir_ad( &
              nlayers,                         &
              chanprof,                        &
              opts,                            &
              dom_nstr,                        &
              aux,                             &
              aux_ad,                          &
              ircld,                           &
              profiles,                        &
              profiles_ad,                     &
              profiles_int,                    &
              profiles_int_ad,                 &
              aer_opt_param,                   &
              cld_opt_param,                   &
              do_thermal,                      &
              thermal,                         &
              do_solar,                        &
              solar,                           &
              coef,                            &
              coef_scatt_ir,                   &
              optp,                            &
              raytracing,                      &
              raytracing_ad,                   &
              transmission_scatt_ir,           &
              transmission_scatt_ir_ad,        &
              transmission_scatt_ir_dyn,       &
              transmission_scatt_ir_dyn_ad)

  USE rttov_types, ONLY :  &
       rttov_chanprof,              &
       rttov_options,               &
       rttov_coef,                  &
       rttov_profile,               &
       rttov_opt_param,             &
       rttov_raytracing,            &
       rttov_transmission_scatt_ir, &
       rttov_coef_scatt_ir,         &
       rttov_optpar_ir,             &
       rttov_profile_aux,           &
       rttov_ircld
  USE parkind1, ONLY : jpim, jplm
!INTF_OFF
  USE yomhook, ONLY : LHOOK, DR_HOOK
  USE parkind1, ONLY : jprb
  USE rttov_const, ONLY :  &
       deg2rad,          &
       ncldtyp,          &
       vis_scatt_dom,    &
       vis_scatt_single, &
       ir_scatt_dom,     &
       ir_scatt_chou,    &
       nphangle_lores,   &
       phangle_lores,    &
       nphangle_hires,   &
       phangle_hires,    &
       baran_ngauss
  USE rttov_scattering_mod, ONLY :  &
!        aer_interp_relhum,           &
!        aer_interp_relhum_ad,        &
       spline_interp,               &
       normalise,                   &
       calc_legendre_coef_gauss,    &
       spline_interp_ad,            &
       normalise_ad,                &
       calc_legendre_coef_gauss_ad
!INTF_ON
  IMPLICIT NONE
  INTEGER(KIND=jpim),                INTENT(IN)    :: nlayers
  TYPE(rttov_chanprof),              INTENT(IN)    :: chanprof(:)
  TYPE(rttov_options),               INTENT(IN)    :: opts
  INTEGER(KIND=jpim),                INTENT(IN)    :: dom_nstr
  TYPE(rttov_profile_aux),           INTENT(IN)    :: aux
  TYPE(rttov_profile_aux),           INTENT(INOUT) :: aux_ad
  TYPE(rttov_ircld),                 INTENT(IN)    :: ircld
  TYPE(rttov_profile),               INTENT(IN)    :: profiles(:)
  TYPE(rttov_profile),               INTENT(INOUT) :: profiles_ad(SIZE(profiles))
  TYPE(rttov_profile),               INTENT(IN)    :: profiles_int(SIZE(profiles))
  TYPE(rttov_profile),               INTENT(INOUT) :: profiles_int_ad(SIZE(profiles))
  TYPE(rttov_opt_param),   OPTIONAL, INTENT(IN)    :: aer_opt_param
  TYPE(rttov_opt_param),   OPTIONAL, INTENT(IN)    :: cld_opt_param
  LOGICAL(KIND=jplm),                INTENT(IN)    :: do_thermal
  LOGICAL(KIND=jplm),                INTENT(IN)    :: thermal(SIZE(chanprof))
  LOGICAL(KIND=jplm),                INTENT(IN)    :: do_solar
  LOGICAL(KIND=jplm),                INTENT(IN)    :: solar(SIZE(chanprof))
  TYPE(rttov_coef),                  INTENT(IN)    :: coef
  TYPE(rttov_coef_scatt_ir),         INTENT(IN)    :: coef_scatt_ir
  TYPE(rttov_optpar_ir),             INTENT(IN)    :: optp
  TYPE(rttov_raytracing),            INTENT(IN)    :: raytracing
  TYPE(rttov_raytracing),            INTENT(INOUT) :: raytracing_ad
  TYPE(rttov_transmission_scatt_ir), INTENT(IN)    :: transmission_scatt_ir
  TYPE(rttov_transmission_scatt_ir), INTENT(INOUT) :: transmission_scatt_ir_ad
  TYPE(rttov_transmission_scatt_ir), INTENT(IN)    :: transmission_scatt_ir_dyn
  TYPE(rttov_transmission_scatt_ir), INTENT(INOUT) :: transmission_scatt_ir_dyn_ad
!INTF_END

#include "rttov_baran2014_calc_optpar.intfb.h"
#include "rttov_baran2014_calc_optpar_ad.intfb.h"
#include "rttov_baran_calc_phase.intfb.h"
#include "rttov_baran_calc_phase_ad.intfb.h"

!   LOGICAL(KIND=jplm) :: do_dom, do_chou_scaling, do_single_scatt
  LOGICAL(KIND=jplm) :: do_dom_chan, do_chou_scaling_chan, do_single_scatt_chan
  INTEGER(KIND=jpim) :: nchanprof
  INTEGER(KIND=jpim) :: i, j, k, k1, k2
  INTEGER(KIND=jpim) :: prof, chan, phchan
  INTEGER(KIND=jpim) :: ice_scheme, ist, isti, iaer, icld
  INTEGER(KIND=jpim) :: lev, lay
  REAL(KIND=jprb)    :: opd_ad, opdsun_ad
  REAL(KIND=jprb)    :: dgfrac, dgfrac_ad
  REAL(KIND=jprb)    :: abso, abso_ad
  REAL(KIND=jprb)    :: sca, sca_ad
  REAL(KIND=jprb)    :: sumsca, sumsca_ad
  REAL(KIND=jprb)    :: bpr, bpr_ad
  REAL(KIND=jprb)    :: asym, asym_ad
  REAL(KIND=jprb)    :: tmpval, tmpval2
  REAL(KIND=jprb)    :: afac, sfac, gfac, frach, frach_ad
  REAL(KIND=jprb)    :: pfac1(0:dom_nstr)
  REAL(KIND=jprb)    :: pfac2(coef_scatt_ir%aer_nphangle)

  INTEGER(KIND=jpim) :: nmom
  REAL(KIND=jprb)    :: legcoef(0:dom_nstr), thislegcoef(0:dom_nstr)
  REAL(KIND=jprb)    :: legcoefcld(0:dom_nstr)
  REAL(KIND=jprb)    :: legcoef_ad(0:dom_nstr), thislegcoef_ad(0:dom_nstr)
  REAL(KIND=jprb)    :: legcoefcld_ad(0:dom_nstr)
  REAL(KIND=jprb)    :: aer_phfn(coef_scatt_ir%aer_nphangle)
  REAL(KIND=jprb)    :: aer_phfn_ad(coef_scatt_ir%aer_nphangle)
  REAL(KIND=jprb)    :: icl_phfn(coef_scatt_ir%icl_nphangle)
  REAL(KIND=jprb)    :: icl_phfn_ad(coef_scatt_ir%icl_nphangle)
  REAL(KIND=jprb)    :: zminphadiff
  REAL(KIND=jprb)    :: relazi, musat, musun
  REAL(KIND=jprb)    :: musat_ad, musun_ad, phasint_ad
  INTEGER(KIND=jpim) :: thisnphangle
  REAL(KIND=jprb)    :: thisphangle(nphangle_hires), thiscosphangle(nphangle_hires)
  REAL(KIND=jprb)    :: baran_phfn(1:nphangle_hires), baran_phfn_ad(1:nphangle_hires)
  REAL(KIND=jprb)    :: baran_phfn_interp(baran_ngauss), baran_phfn_interp_unnorm(baran_ngauss)
  REAL(KIND=jprb)    :: baran_phfn_interp_ad(baran_ngauss)

  REAL(KIND=jprb)    :: ZHOOK_HANDLE
!-----End of header-----------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_AD', 0_jpim, ZHOOK_HANDLE)

  nchanprof = SIZE(chanprof)

!   do_dom = (do_solar .AND. opts%rt_ir%vis_scatt_model == vis_scatt_dom) .OR. &
!            (do_thermal .AND. opts%rt_ir%ir_scatt_model == ir_scatt_dom)
!   do_chou_scaling = do_thermal .AND. opts%rt_ir%ir_scatt_model == ir_scatt_chou
!   do_single_scatt = do_solar .AND. opts%rt_ir%vis_scatt_model == vis_scatt_single

  ! transmission_scatt_ir_ad and transmission_scatt_ir_dyn_ad are initialised in rttov_ad


  !----------------------------------------------------------------------------
  ! CALCULATE TOTAL OPTICAL DEPTHS AND PARAMETERS FOR EACH CLOUD STREAM
  !----------------------------------------------------------------------------
  DO j = 1, nchanprof
    chan = chanprof(j)%chan
    prof = chanprof(j)%prof

    do_dom_chan = (solar(j) .AND. opts%rt_ir%vis_scatt_model == vis_scatt_dom) .OR. &
                  (thermal(j) .AND. opts%rt_ir%ir_scatt_model == ir_scatt_dom)
    do_chou_scaling_chan = thermal(j) .AND. opts%rt_ir%ir_scatt_model == ir_scatt_chou
    do_single_scatt_chan = solar(j) .AND. opts%rt_ir%vis_scatt_model == vis_scatt_single

    DO ist = ircld%nstream(prof), 0, -1
      opd_ad = 0._jprb
      opdsun_ad = 0._jprb
      IF (ist == 0) THEN
        IF (opts%rt_ir%addaerosl) THEN
          DO lay = nlayers, 1, -1
            lev = lay + 1
            IF (solar(j)) THEN
              opdsun_ad = opdsun_ad + transmission_scatt_ir_dyn_ad%OPDPACSUN(lev,ist,j)
              transmission_scatt_ir_ad%OPDPACLSUN(0,lay,j) = &
                  transmission_scatt_ir_ad%OPDPACLSUN(0,lay,j) + opdsun_ad
            ENDIF
            IF (thermal(j)) THEN
              opd_ad = opd_ad + transmission_scatt_ir_dyn_ad%OPDPAC(lev,ist,j)
              transmission_scatt_ir_ad%OPDPACL(0,lay,j) = &
                  transmission_scatt_ir_ad%OPDPACL(0,lay,j) + opd_ad
            ENDIF
          ENDDO ! layers
        ELSE
          IF (solar(j)) transmission_scatt_ir_dyn_ad%OPDPACSUN(:,ist,j) = 0._jprb
          IF (thermal(j)) transmission_scatt_ir_dyn_ad%OPDPAC(:,ist,j) = 0._jprb
        ENDIF
      ELSE
        DO lay = nlayers, 1, -1
          lev = lay + 1
          isti = ircld%icldarr(ist,lay,prof) ! This is 0 or 1 for clear(+aer)/cloud(+aer)
          IF (solar(j)) THEN
            opdsun_ad = opdsun_ad + transmission_scatt_ir_dyn_ad%OPDPACSUN(lev,ist,j)
            transmission_scatt_ir_ad%OPDPACLSUN(isti,lay,j) = &
                transmission_scatt_ir_ad%OPDPACLSUN(isti,lay,j) + opdsun_ad
          ENDIF
          IF (thermal(j)) THEN
            opd_ad = opd_ad + transmission_scatt_ir_dyn_ad%OPDPAC(lev,ist,j)
            transmission_scatt_ir_ad%OPDPACL(isti,lay,j) = &
                transmission_scatt_ir_ad%OPDPACL(isti,lay,j) + opd_ad
          ENDIF
        ENDDO ! layers
      ENDIF ! istream == 0

!       IF (solar(j)) THEN
!         opdsun_ad = 0._jprb
!         transmission_scatt_ir_dyn_ad%OPDPACSUN(1,ist,j) = 0._jprb
!       ENDIF
!       IF (thermal(j)) THEN
!         opd_ad = 0._jprb
!         transmission_scatt_ir_dyn_ad%OPDPAC(1,ist,j) = 0._jprb
!       ENDIF
    ENDDO ! istream

    IF (do_dom_chan .OR. do_single_scatt_chan) THEN

      DO lay = nlayers, 1, -1

        IF (solar(j)) THEN
          IF (opts%rt_ir%addclouds) THEN
            IF (transmission_scatt_ir%OPDPSCLD(lay,j) + transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
              tmpval = 1._jprb / (transmission_scatt_ir%OPDPSCLD(lay,j) + transmission_scatt_ir%OPDPSAER(lay,j))

              IF (do_single_scatt_chan) THEN
                transmission_scatt_ir_ad%AZPHACDO(0,lay,j) = transmission_scatt_ir_ad%AZPHACDO(0,lay,j) + &
                  transmission_scatt_ir_ad%AZPHACDO(1,lay,j) * transmission_scatt_ir%OPDPSAER(lay,j) * tmpval

                transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) + &
                  transmission_scatt_ir_ad%AZPHACDO(1,lay,j) * transmission_scatt_ir%AZPHACDO(0,lay,j) * tmpval

                transmission_scatt_ir_ad%AZPHCLDDOLA(lay,j) = transmission_scatt_ir_ad%AZPHCLDDOLA(lay,j) + &
                  transmission_scatt_ir_ad%AZPHACDO(1,lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j) * tmpval

                transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) + &
                  transmission_scatt_ir_ad%AZPHACDO(1,lay,j) * transmission_scatt_ir%AZPHCLDDOLA(lay,j) * tmpval

                tmpval2 = (transmission_scatt_ir%AZPHACDO(0,lay,j) * transmission_scatt_ir%OPDPSAER(lay,j) + &
                           transmission_scatt_ir%AZPHCLDDOLA(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j)) * tmpval**2
                transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) - &
                  transmission_scatt_ir_ad%AZPHACDO(1,lay,j) * tmpval2
                transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) - &
                  transmission_scatt_ir_ad%AZPHACDO(1,lay,j) * tmpval2
              ENDIF

              transmission_scatt_ir_ad%AZPHACUP(0,lay,j) = transmission_scatt_ir_ad%AZPHACUP(0,lay,j) + &
                transmission_scatt_ir_ad%AZPHACUP(1,lay,j) * transmission_scatt_ir%OPDPSAER(lay,j) * tmpval

              transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) + &
                transmission_scatt_ir_ad%AZPHACUP(1,lay,j) * transmission_scatt_ir%AZPHACUP(0,lay,j) * tmpval

              transmission_scatt_ir_ad%AZPHCLDUPLA(lay,j) = transmission_scatt_ir_ad%AZPHCLDUPLA(lay,j) + &
                transmission_scatt_ir_ad%AZPHACUP(1,lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j) * tmpval

              transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) + &
                transmission_scatt_ir_ad%AZPHACUP(1,lay,j) * transmission_scatt_ir%AZPHCLDUPLA(lay,j) * tmpval

              tmpval2 = (transmission_scatt_ir%AZPHACUP(0,lay,j) * transmission_scatt_ir%OPDPSAER(lay,j) + &
                         transmission_scatt_ir%AZPHCLDUPLA(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j)) * tmpval**2
              transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) - &
                transmission_scatt_ir_ad%AZPHACUP(1,lay,j) * tmpval2
              transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) - &
                transmission_scatt_ir_ad%AZPHACUP(1,lay,j) * tmpval2

            ELSE
              transmission_scatt_ir_ad%AZPHACUP(1,lay,j) = 0._jprb
              IF (do_single_scatt_chan) &
                transmission_scatt_ir_ad%AZPHACDO(1,lay,j) = 0._jprb
            ENDIF
          ENDIF
        ENDIF

        ! Determine combined phase functions for aer+cld case
        IF (do_dom_chan) THEN
          IF (opts%rt_ir%addaerosl .AND. opts%rt_ir%addclouds) THEN
            IF (transmission_scatt_ir%scaaer(lay,j) +       &
                transmission_scatt_ir%scacld(lay,j) > 0._jprb) THEN

              ! NB In the direct model transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,1,lay) initially contains
              !    just the cloud phase fn. If aerosols are also present then it is overwritten
              !    with the combined phase function. We need to be careful about this in the AD/K.
              !    We don't want to store the cloud phase fn in this case because the phase fns take
              !    a lot of memory.
              IF (transmission_scatt_ir%scacld(lay,j) > 0._jprb) THEN
                legcoefcld = (transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,1,lay) * &
                              (transmission_scatt_ir%scaaer(lay,j) + &
                               transmission_scatt_ir%scacld(lay,j)) - &
                              transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,0,lay) * &
                              transmission_scatt_ir%scaaer(lay,j)) / &
                             transmission_scatt_ir%scacld(lay,j)
              ELSE
                legcoefcld = 0._jprb
              ENDIF
              legcoefcld_ad = 0._jprb

              transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,0,lay) = &
                  transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,0,lay) + &
                  transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,1,lay) * transmission_scatt_ir%scaaer(lay,j) / &
                  (transmission_scatt_ir%scaaer(lay,j) + transmission_scatt_ir%scacld(lay,j))

              transmission_scatt_ir_ad%scaaer(lay,j) = transmission_scatt_ir_ad%scaaer(lay,j) + &
                  SUM(transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,1,lay) * &
                      transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,0,lay)) / &
                  (transmission_scatt_ir%scaaer(lay,j) + transmission_scatt_ir%scacld(lay,j))

              legcoefcld_ad(:) = legcoefcld_ad(:) + &
                  transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,1,lay) * transmission_scatt_ir%scacld(lay,j) / &
                  (transmission_scatt_ir%scaaer(lay,j) + transmission_scatt_ir%scacld(lay,j))

              transmission_scatt_ir_ad%scacld(lay,j) = transmission_scatt_ir_ad%scacld(lay,j) + &
                  SUM(transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,1,lay) * legcoefcld(:)) / &
                  (transmission_scatt_ir%scaaer(lay,j) + transmission_scatt_ir%scacld(lay,j))

              tmpval = SUM(transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,1,lay) * &
                           transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,1,lay)) / &
                       (transmission_scatt_ir%scaaer(lay,j) + transmission_scatt_ir%scacld(lay,j))
              transmission_scatt_ir_ad%scaaer(lay,j) = transmission_scatt_ir_ad%scaaer(lay,j) - tmpval
              transmission_scatt_ir_ad%scacld(lay,j) = transmission_scatt_ir_ad%scacld(lay,j) - tmpval

              ! Overwrite the combined phase fn AD with just the cloud phase fn AD
              transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,1,lay) = legcoefcld_ad(:)
            ENDIF
          ENDIF
        ENDIF

        ! Determine final layer *nadir* absorption and scattering optical depths
        IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) + &
              coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPSCA(1,lay,j)
          transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) + &
              coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPSCA(1,lay,j)
          transmission_scatt_ir_ad%OPDPAAER(lay,j) = transmission_scatt_ir_ad%OPDPAAER(lay,j) + &
              coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPABS(1,lay,j)
          transmission_scatt_ir_ad%OPDPACLD(lay,j) = transmission_scatt_ir_ad%OPDPACLD(lay,j) + &
              coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPABS(1,lay,j)
        ENDIF

        transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) + &
            coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPSCA(0,lay,j)
        transmission_scatt_ir_ad%OPDPAAER(lay,j) = transmission_scatt_ir_ad%OPDPAAER(lay,j) + &
            coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPABS(0,lay,j)

      ENDDO ! layers
    ENDIF ! do dom or do single_scatt


    ! For layer-specific quantities store just the non-cloudy and cloudy values
    ! When used later the code looks up the appropriate value for each cloud stream

    ! Determine layer total aerosol/cloud optical depths
    IF (solar(j)) THEN
      DO lay = nlayers, 1, -1
        IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir_ad%OPDPCLDLASUN(lay,j) = transmission_scatt_ir_ad%OPDPCLDLASUN(lay,j) + &
            coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPACLSUN(1,lay,j) * raytracing%patheff(lay,prof)
          raytracing_ad%patheff(lay,prof) = raytracing_ad%patheff(lay,prof) + &
            coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPACLSUN(1,lay,j) * transmission_scatt_ir%OPDPCLDLASUN(lay,j)
          transmission_scatt_ir_ad%OPDPACLSUN(0,lay,j) = transmission_scatt_ir_ad%OPDPACLSUN(0,lay,j) + &
            transmission_scatt_ir_ad%OPDPACLSUN(1,lay,j)
        ENDIF
        IF (opts%rt_ir%addaerosl) THEN
          transmission_scatt_ir_ad%OPDPAERLASUN(lay,j) = transmission_scatt_ir_ad%OPDPAERLASUN(lay,j) + &
            coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPACLSUN(0,lay,j) * raytracing%patheff(lay,prof)
          raytracing_ad%patheff(lay,prof) = raytracing_ad%patheff(lay,prof) + &
            coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPACLSUN(0,lay,j) * transmission_scatt_ir%OPDPAERLASUN(lay,j)
        ENDIF
      ENDDO
    ENDIF
    IF (thermal(j)) THEN
      DO lay = nlayers, 1, -1
        IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir_ad%OPDPCLDLA(lay,j) = transmission_scatt_ir_ad%OPDPCLDLA(lay,j) + &
            coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPACL(1,lay,j) * raytracing%pathsat(lay,prof)
          raytracing_ad%pathsat(lay,prof) = raytracing_ad%pathsat(lay,prof) + &
            coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPACL(1,lay,j) * transmission_scatt_ir%OPDPCLDLA(lay,j)
          transmission_scatt_ir_ad%OPDPACL(0,lay,j) = transmission_scatt_ir_ad%OPDPACL(0,lay,j) + &
            transmission_scatt_ir_ad%OPDPACL(1,lay,j)
        ENDIF
        IF (opts%rt_ir%addaerosl) THEN
          transmission_scatt_ir_ad%OPDPAERLA(lay,j) = transmission_scatt_ir_ad%OPDPAERLA(lay,j) + &
            coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPACL(0,lay,j) * raytracing%pathsat(lay,prof)
          raytracing_ad%pathsat(lay,prof) = raytracing_ad%pathsat(lay,prof) + &
            coef%ff_gam(chan) * transmission_scatt_ir_ad%OPDPACL(0,lay,j) * transmission_scatt_ir%OPDPAERLA(lay,j)
        ENDIF
      ENDDO
    ENDIF

  ENDDO ! channels



  !----------------------------------------------------------------------------
  ! CALCULATE OPTICAL DEPTHS OF CLOUDS
  !----------------------------------------------------------------------------
  IF (opts%rt_ir%addclouds) THEN
    DO j = 1, nchanprof
      chan = chanprof(j)%chan
      prof = chanprof(j)%prof
      ice_scheme  = profiles(prof)%ice_scheme
      relazi = profiles(prof)%azangle - profiles(prof)%sunazangle

      do_dom_chan = (solar(j) .AND. opts%rt_ir%vis_scatt_model == vis_scatt_dom) .OR. &
                    (thermal(j) .AND. opts%rt_ir%ir_scatt_model == ir_scatt_dom)
      do_chou_scaling_chan = thermal(j) .AND. opts%rt_ir%ir_scatt_model == ir_scatt_chou
      do_single_scatt_chan = solar(j) .AND. opts%rt_ir%vis_scatt_model == vis_scatt_single

      DO lay = nlayers, 1, -1

        !------------------------------------------------------------------------
        ! Calculate total cloud optical depths
        !------------------------------------------------------------------------
        IF (solar(j)) THEN
          ! Full optical depth for solar channels
          transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) + &
            transmission_scatt_ir_ad%OPDPCLDLASUN(lay,j)
          transmission_scatt_ir_ad%OPDPACLD(lay,j) = transmission_scatt_ir_ad%OPDPACLD(lay,j) + &
            transmission_scatt_ir_ad%OPDPCLDLASUN(lay,j)

          IF (do_single_scatt_chan) THEN
            IF (transmission_scatt_ir%OPDPSCLD(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir_ad%AZPHCLDDO(lay,j) = transmission_scatt_ir_ad%AZPHCLDDO(lay,j) + &
                transmission_scatt_ir_ad%AZPHCLDDOLA(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j)
              transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) - &
                transmission_scatt_ir_ad%AZPHCLDDOLA(lay,j) * &
                transmission_scatt_ir%AZPHCLDDO(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j)**2
            ENDIF
          ENDIF
          IF (transmission_scatt_ir%OPDPSCLD(lay,j) /= 0._jprb) THEN
            transmission_scatt_ir_ad%AZPHCLDUP(lay,j) = transmission_scatt_ir_ad%AZPHCLDUP(lay,j) + &
              transmission_scatt_ir_ad%AZPHCLDUPLA(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j)
            transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) - &
              transmission_scatt_ir_ad%AZPHCLDUPLA(lay,j) * &
              transmission_scatt_ir%AZPHCLDUP(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j)**2
          ENDIF
        ENDIF

        IF (thermal(j)) THEN
          IF (do_chou_scaling_chan) THEN
            ! Chou-scaled optical depth for thermal channels
            transmission_scatt_ir_ad%OPDPACLD(lay,j) = transmission_scatt_ir_ad%OPDPACLD(lay,j) + &
                transmission_scatt_ir_ad%OPDPCLDLA(lay,j)
            transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) + &
                transmission_scatt_ir_ad%OPDPCLDLA(lay,j) * transmission_scatt_ir%GPARCLDLA(lay,j)
            transmission_scatt_ir_ad%GPARCLDLA(lay,j) = transmission_scatt_ir_ad%GPARCLDLA(lay,j) + &
                transmission_scatt_ir_ad%OPDPCLDLA(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j)

            IF (transmission_scatt_ir%OPDPSCLD(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) - &
                  transmission_scatt_ir_ad%GPARCLDLA(lay,j) * transmission_scatt_ir%GPARCLD(lay,j) / &
                  transmission_scatt_ir%OPDPSCLD(lay,j) ** 2_jpim
              transmission_scatt_ir_ad%GPARCLD(lay,j) = transmission_scatt_ir_ad%GPARCLD(lay,j) + &
                  transmission_scatt_ir_ad%GPARCLDLA(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j)
            ENDIF
          ELSE
            ! Full optical depth for thermal channels
            transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) + &
              transmission_scatt_ir_ad%OPDPCLDLA(lay,j)
            transmission_scatt_ir_ad%OPDPACLD(lay,j) = transmission_scatt_ir_ad%OPDPACLD(lay,j) + &
              transmission_scatt_ir_ad%OPDPCLDLA(lay,j)
          ENDIF
        ENDIF

        IF (opts%rt_ir%user_cld_opt_param) THEN

          IF (solar(j)) THEN
            musat = -1._jprb / raytracing%pathsat(lay,prof)
            musun = -1._jprb / raytracing%pathsun(lay,prof)
            zminphadiff = cld_opt_param%phasefn_int%zminphadiff / deg2rad

            musat_ad = 0._jprb
            musun_ad = 0._jprb

            IF (do_single_scatt_chan) THEN
              phasint_ad = transmission_scatt_ir_ad%AZPHCLDDO(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j)
              transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) + &
                transmission_scatt_ir_ad%AZPHCLDDO(lay,j) * transmission_scatt_ir%PHASINTDOCLD(1,lay,j)

              CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, relazi, zminphadiff, &
                                   cld_opt_param%pha(:,lay,j), cld_opt_param%phasefn_int%cosphangle, &
                                   cld_opt_param%phasefn_int%iphangle, phasint_ad)

              musat_ad = -musat_ad
            ENDIF

            musat = -musat

            phasint_ad = transmission_scatt_ir_ad%AZPHCLDUP(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j)
            transmission_scatt_ir_ad%OPDPSCLD(lay,j) = transmission_scatt_ir_ad%OPDPSCLD(lay,j) + &
              transmission_scatt_ir_ad%AZPHCLDUP(lay,j) * transmission_scatt_ir%PHASINTUPCLD(1,lay,j)

            CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, 180.0_jprb - relazi, zminphadiff, &
                                 cld_opt_param%pha(:,lay,j), cld_opt_param%phasefn_int%cosphangle, &
                                 cld_opt_param%phasefn_int%iphangle, phasint_ad)

            raytracing_ad%pathsun(lay,prof) = raytracing_ad%pathsun(lay,prof) + musun_ad * musun**2
            raytracing_ad%pathsat(lay,prof) = raytracing_ad%pathsat(lay,prof) - musat_ad * musat**2
          ENDIF

          IF (do_dom_chan) THEN
            transmission_scatt_ir_ad%scacld(lay,j) = 0._jprb
!             transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,1,lay) = 0._jprb
          ENDIF

          IF (do_chou_scaling_chan) THEN
            raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                                            cld_opt_param%sca(lay,j) * &
                                            cld_opt_param%bpr(lay,j) * &
                                            transmission_scatt_ir_ad%GPARCLD(lay,j)
          ENDIF

          raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                                          cld_opt_param%sca(lay,j) * &
                                          transmission_scatt_ir_ad%OPDPSCLD(lay,j)
          raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                                          cld_opt_param%abs(lay,j) * &
                                          transmission_scatt_ir_ad%OPDPACLD(lay,j)
        ELSE


          !------------------------------------------------------------------
          ! Calculate final phase function Leg. coefs for all cloud types
          !------------------------------------------------------------------
          IF (do_dom_chan) THEN

            ! Retrieve direct model results (avoid recomputing)
            sumsca = transmission_scatt_ir%scacld(lay,j)
            IF (opts%rt_ir%addaerosl) THEN
              ! We want just the cloud phase fn not cloud+aerosol combined
              legcoef(:) = transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,1,lay) * &
                          (transmission_scatt_ir%scaaer(lay,j) + &
                           transmission_scatt_ir%scacld(lay,j)) - &
                          transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,0,lay) * &
                          transmission_scatt_ir%scaaer(lay,j)
            ELSE
              legcoef(:) = sumsca * transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,1,lay)
            ENDIF

            sumsca_ad = 0._jprb
            legcoef_ad = 0._jprb

            IF (sumsca /= 0._jprb) THEN
              sumsca_ad = sumsca_ad - &
                SUM(transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,1,lay) * legcoef(:)) / sumsca ** 2_jpim
              legcoef_ad(:) = & !legcoef_ad(:) + &
                transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,1,lay) / sumsca
              sumsca_ad = sumsca_ad + transmission_scatt_ir_ad%scacld(lay,j)
            ENDIF
          ENDIF

          DO i = 1, ncldtyp
            IF (ircld%cldtyp(i,lay,prof) /= 0) THEN
              icld = ircld%cldtyp(i,lay,prof)
              IF (do_dom_chan) THEN
                thislegcoef(:) = 0._jprb
                thislegcoef_ad(:) = 0._jprb
              ENDIF

              sca_ad = 0._jprb

              IF (icld <= 5_jpim) THEN
                !--------------------------------------------------------------
                ! Water clouds - use stored optical parameters
                !--------------------------------------------------------------

                ! Direct model results for this cloud type

                IF (do_dom_chan) THEN
                  sca = optp%optpwcl(icld)%sca(chan,1) * &
                          profiles_int(prof)%cloud(icld,lay) * coef_scatt_ir%confac(icld)
                  nmom = MIN(optp%optpwcl(icld)%nmom(chan,1), dom_nstr)
!                   legcoef(0:nmom) = legcoef(0:nmom) + optp%optpwcl(icld)%legcoef(1:nmom+1,chan,1) * sca
                ENDIF


                ! Adjoint calculation

                IF (solar(j)) THEN
                  musat = -1._jprb / raytracing%pathsat(lay,prof)
                  musun = -1._jprb / raytracing%pathsun(lay,prof)
                  zminphadiff = coef_scatt_ir%wcl_phfn_int%zminphadiff / deg2rad

                  musat_ad = 0._jprb
                  musun_ad = 0._jprb

                  phchan = coef_scatt_ir%wcl_pha_index(chan)

                  IF (do_single_scatt_chan) THEN
                    phasint_ad = transmission_scatt_ir_ad%AZPHCLDDO(lay,j) * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
                    transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + &
                      transmission_scatt_ir_ad%AZPHCLDDO(lay,j) * transmission_scatt_ir%PHASINTDOCLD(i,lay,j)

                    CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, relazi, zminphadiff, &
                                         optp%optpwcl(icld)%pha(:,phchan,1), coef_scatt_ir%wcl_phfn_int%cosphangle, &
                                         coef_scatt_ir%wcl_phfn_int%iphangle, phasint_ad)

                    musat_ad = -musat_ad
                  ENDIF

                  musat = -musat

                  phasint_ad = transmission_scatt_ir_ad%AZPHCLDUP(lay,j) * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
                  transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + &
                    transmission_scatt_ir_ad%AZPHCLDUP(lay,j) * transmission_scatt_ir%PHASINTUPCLD(i,lay,j)

                  CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, 180.0_jprb - relazi, zminphadiff, &
                                       optp%optpwcl(icld)%pha(:,phchan,1), coef_scatt_ir%wcl_phfn_int%cosphangle, &
                                       coef_scatt_ir%wcl_phfn_int%iphangle, phasint_ad)

                  raytracing_ad%pathsun(lay,prof) = raytracing_ad%pathsun(lay,prof) + musun_ad * musun**2
                  raytracing_ad%pathsat(lay,prof) = raytracing_ad%pathsat(lay,prof) - musat_ad * musat**2
                ENDIF

                IF (do_dom_chan) THEN
                  sca_ad = sca_ad + SUM(legcoef_ad(0:nmom) * optp%optpwcl(icld)%legcoef(1:nmom+1,chan,1))
                  sca_ad = sca_ad + sumsca_ad
                  profiles_int_ad(prof)%cloud(icld,lay) = profiles_int_ad(prof)%cloud(icld,lay) + &
                      optp%optpwcl(icld)%sca(chan,1) * sca_ad * coef_scatt_ir%confac(icld)
                ENDIF

                IF (do_chou_scaling_chan) THEN
                  transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + &
                    transmission_scatt_ir%GPARCLS(icld,lay,j) * transmission_scatt_ir_ad%GPARCLD(lay,j)
                  transmission_scatt_ir_ad%GPARCLS(icld,lay,j) = 0._jprb
                ENDIF

                transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + &
                    transmission_scatt_ir_ad%OPDPSCLD(lay,j)
                raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                    coef_scatt_ir%confac(icld) * optp%optpwcl(icld)%sca(chan,1) * &
                    profiles_int(prof)%cloud(icld,lay) * transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j)
                profiles_int_ad(prof)%cloud(icld,lay) = profiles_int_ad(prof)%cloud(icld,lay) + &
                    coef_scatt_ir%confac(icld) * optp%optpwcl(icld)%sca(chan,1) * &
                    raytracing%ltick(lay,prof) * transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j)
!                 transmission_scatt_ir_ad%OPDPACLS(icld,lay,j) = transmission_scatt_ir_ad%OPDPACLS(icld,lay,j) + &
!                     transmission_scatt_ir_ad%OPDPACLD(lay,j)
                raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                    coef_scatt_ir%confac(icld) * optp%optpwcl(icld)%abs(chan,1) * &
                    profiles_int(prof)%cloud(icld,lay) * transmission_scatt_ir_ad%OPDPACLD(lay,j)
                profiles_int_ad(prof)%cloud(icld,lay) = profiles_int_ad(prof)%cloud(icld,lay) + &
                    coef_scatt_ir%confac(icld) * optp%optpwcl(icld)%abs(chan,1) * &
                    raytracing%ltick(lay,prof) * transmission_scatt_ir_ad%OPDPACLD(lay,j)

              ELSE
                !--------------------------------------------------------------
                ! Ice clouds
                !--------------------------------------------------------------
                IF (ice_scheme == 1_jpim) THEN
                  !--------------------------------------------------------------
                  ! Optical parameters from SSEC database
                  !--------------------------------------------------------------

                  ! Direct model results

                  ! Interpolate optical parameters based on aux%dg
                  IF (aux%dg(lay,prof) >= optp%optpicl%fmv_icl_deff(1) .AND. &
                      aux%dg(lay,prof) < optp%optpicl%fmv_icl_deff(coef_scatt_ir%fmv_icl_ndeff)) THEN
                    ! Find deff index below this channel
                    DO k1 = 1, coef_scatt_ir%fmv_icl_ndeff - 1
                      IF (optp%optpicl%fmv_icl_deff(k1+1) > aux%dg(lay,prof)) EXIT
                    ENDDO
                    k2 = k1 + 1
                    dgfrac = (aux%dg(lay,prof) - optp%optpicl%fmv_icl_deff(k1)) / &
                             (optp%optpicl%fmv_icl_deff(k2) - optp%optpicl%fmv_icl_deff(k1))
                  ELSE
                    ! Take first or last value if deff lies beyond data range
                    IF (aux%dg(lay,prof) < optp%optpicl%fmv_icl_deff(1)) THEN
                      k1 = 1
                      k2 = 1
                    ELSE
                      k1 = coef_scatt_ir%fmv_icl_ndeff
                      k2 = coef_scatt_ir%fmv_icl_ndeff
                    ENDIF
                    dgfrac = 0._jprb
                  ENDIF

                  IF (do_dom_chan) THEN
                    nmom = MIN(optp%optpicl%nmom(1,chan), dom_nstr)
                    thislegcoef(0:nmom) = &
                      optp%optpicl%legcoef(1:nmom+1,k1,chan) + dgfrac * &
                      (optp%optpicl%legcoef(1:nmom+1,k2,chan) - optp%optpicl%legcoef(1:nmom+1,k1,chan))
                  ENDIF

                  IF (solar(j)) THEN
                    phchan = coef_scatt_ir%icl_pha_index(chan)
                    icl_phfn(:) = &
                      optp%optpicl%pha(:,k1,phchan) + dgfrac * &
                      (optp%optpicl%pha(:,k2,phchan) - optp%optpicl%pha(:,k1,phchan))
                  ENDIF

                  sca = (optp%optpicl%sca(k1,chan) + dgfrac * &
                    (optp%optpicl%sca(k2,chan) - optp%optpicl%sca(k1,chan))) * profiles_int(prof)%cloud(icld,lay)


                  ! Adjoint calculations

                  dgfrac_ad = 0._jprb

                  IF (solar(j)) THEN
                    musat = -1._jprb / raytracing%pathsat(lay,prof)
                    musun = -1._jprb / raytracing%pathsun(lay,prof)
                    zminphadiff = coef_scatt_ir%icl_phfn_int%zminphadiff / deg2rad

                    musat_ad = 0._jprb
                    musun_ad = 0._jprb
                    icl_phfn_ad = 0._jprb

                    phchan = coef_scatt_ir%icl_pha_index(chan)

                    IF (do_single_scatt_chan) THEN
                      phasint_ad = transmission_scatt_ir_ad%AZPHCLDDO(lay,j) * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
                      transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + &
                        transmission_scatt_ir_ad%AZPHCLDDO(lay,j) * transmission_scatt_ir%PHASINTDOCLD(i,lay,j)

                      CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, relazi, zminphadiff, &
                                           icl_phfn, coef_scatt_ir%icl_phfn_int%cosphangle, &
                                           coef_scatt_ir%icl_phfn_int%iphangle, phasint_ad, icl_phfn_ad)

                      musat_ad = -musat_ad
                    ENDIF

                    musat = -musat

                    phasint_ad = transmission_scatt_ir_ad%AZPHCLDUP(lay,j) * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
                    transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + &
                      transmission_scatt_ir_ad%AZPHCLDUP(lay,j) * transmission_scatt_ir%PHASINTUPCLD(i,lay,j)

                    CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, 180.0_jprb - relazi, zminphadiff, &
                                         icl_phfn, coef_scatt_ir%icl_phfn_int%cosphangle, &
                                         coef_scatt_ir%icl_phfn_int%iphangle, phasint_ad, icl_phfn_ad)

                    dgfrac_ad = dgfrac_ad + SUM(icl_phfn_ad * &
                        (optp%optpicl%pha(:,k2,phchan) - optp%optpicl%pha(:,k1,phchan)))

                    raytracing_ad%pathsun(lay,prof) = raytracing_ad%pathsun(lay,prof) + musun_ad * musun**2
                    raytracing_ad%pathsat(lay,prof) = raytracing_ad%pathsat(lay,prof) - musat_ad * musat**2
                  ENDIF

                  IF (do_dom_chan) THEN
                    sca_ad = sca_ad + SUM(thislegcoef(:) * legcoef_ad(:))
                    thislegcoef_ad(:) = thislegcoef_ad(:) + legcoef_ad(:) * sca
                    dgfrac_ad = dgfrac_ad + SUM(thislegcoef_ad(0:nmom) * &
                        (optp%optpicl%legcoef(1:nmom+1,k2,chan) - optp%optpicl%legcoef(1:nmom+1,k1,chan)))
                    sca_ad = sca_ad + sumsca_ad
                  ENDIF

                  IF (do_chou_scaling_chan) THEN
                    transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + &
                      transmission_scatt_ir%GPARCLS(icld,lay,j) * transmission_scatt_ir_ad%GPARCLD(lay,j)
                    transmission_scatt_ir_ad%GPARCLS(icld,lay,j) = transmission_scatt_ir_ad%GPARCLS(icld,lay,j) + &
                      transmission_scatt_ir%OPDPSCLS(icld,lay,j) * transmission_scatt_ir_ad%GPARCLD(lay,j)
                    dgfrac_ad = dgfrac_ad + transmission_scatt_ir_ad%GPARCLS(icld,lay,j) * &
                        (optp%optpicl%bpr(k2,chan) - optp%optpicl%bpr(k1,chan))
                  ENDIF

                  transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = &
                      transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + transmission_scatt_ir_ad%OPDPSCLD(lay,j)
                  raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                      sca * transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j)
                  sca_ad = sca_ad + raytracing%ltick(lay,prof) * transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j)
                  profiles_int_ad(prof)%cloud(icld,lay) = profiles_int_ad(prof)%cloud(icld,lay) + &
                      sca_ad * (optp%optpicl%sca(k1,chan) + dgfrac * &
                      (optp%optpicl%sca(k2,chan) - optp%optpicl%sca(k1,chan)))
                  dgfrac_ad = dgfrac_ad + sca_ad * (optp%optpicl%sca(k2,chan) - optp%optpicl%sca(k1,chan)) * &
                      profiles_int(prof)%cloud(icld,lay)

!                   transmission_scatt_ir_ad%OPDPACLS(icld,lay,j) = &
!                       transmission_scatt_ir_ad%OPDPACLS(icld,lay,j) + transmission_scatt_ir_ad%OPDPACLD(lay,j)
                  dgfrac_ad = dgfrac_ad + transmission_scatt_ir_ad%OPDPACLD(lay,j) * &
                      profiles_int(prof)%cloud(icld,lay) * raytracing%ltick(lay,prof) * &
                      (optp%optpicl%abs(k2,chan) - optp%optpicl%abs(k1,chan))
                  raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                      transmission_scatt_ir_ad%OPDPACLD(lay,j) * profiles_int(prof)%cloud(icld,lay) * &
                      (optp%optpicl%abs(k1,chan) + dgfrac * &
                      (optp%optpicl%abs(k2,chan) - optp%optpicl%abs(k1,chan)))
                  profiles_int_ad(prof)%cloud(icld,lay) = profiles_int_ad(prof)%cloud(icld,lay) + &
                      transmission_scatt_ir_ad%OPDPACLD(lay,j) * raytracing%ltick(lay,prof) * &
                      (optp%optpicl%abs(k1,chan) + dgfrac * &
                      (optp%optpicl%abs(k2,chan) - optp%optpicl%abs(k1,chan)))

                  IF (aux%dg(lay,prof) >= optp%optpicl%fmv_icl_deff(1) .AND. &
                      aux%dg(lay,prof) < optp%optpicl%fmv_icl_deff(coef_scatt_ir%fmv_icl_ndeff)) THEN
                    aux_ad%dg(lay,prof) = aux_ad%dg(lay,prof) + &
                        dgfrac_ad / (optp%optpicl%fmv_icl_deff(k2) - optp%optpicl%fmv_icl_deff(k1))
!                   ELSE
!                     dgfrac_ad = 0._jprb
                  ENDIF

                ELSE
                  !--------------------------------------------------------------
                  ! Optical parameters computed using Baran scheme
                  !--------------------------------------------------------------

                  ! Direct model results

                  CALL rttov_baran2014_calc_optpar(optp, chan, &
                      profiles(prof)%t(lay), profiles_int(prof)%cloud(icld,lay), &
                      abso, sca, bpr, asym)

                  ! Baran phase function
                  IF (do_single_scatt_chan .OR. do_dom_chan) THEN

                    ! Set up angular grid for Baran phase fn
                    IF (solar(j)) THEN
                      thisnphangle = nphangle_hires
                      thisphangle = phangle_hires
                      thiscosphangle = optp%optpiclb%baran_phfn_int%cosphangle
                    ELSE
                      thisnphangle = nphangle_lores
                      thisphangle(1:nphangle_lores) = phangle_lores
                      thiscosphangle(1:nphangle_lores) = COS(phangle_lores * deg2rad)
                    ENDIF

                    ! Compute Baran phase fn
                    CALL rttov_baran_calc_phase(asym, thisphangle(1:thisnphangle), baran_phfn(1:thisnphangle))

                    ! Compute Legendre coefficients
                    IF (do_dom_chan) THEN
                      thislegcoef(:) = 0._jprb
                      sumsca = sumsca + sca
                      nmom = dom_nstr

                      CALL spline_interp(thisnphangle, thiscosphangle(thisnphangle:1:-1), &
                                         baran_phfn(thisnphangle:1:-1), baran_ngauss, &
                                         optp%optpiclb%q, baran_phfn_interp)
                      baran_phfn_interp_unnorm = baran_phfn_interp
                      CALL normalise(baran_ngauss, optp%optpiclb%w, baran_phfn_interp)
                      CALL calc_legendre_coef_gauss(optp%optpiclb%q, optp%optpiclb%w, &
                                                    baran_phfn_interp, dom_nstr, dom_nstr, nmom, thislegcoef(:))

!                       legcoef(:) = legcoef(:) + thislegcoef(:) * sca
                    ENDIF
                  ENDIF

                  ! Adjoint calculations

                  abso_ad = 0._jprb
                  bpr_ad = 0._jprb
                  asym_ad = 0._jprb

                  ! Baran phase function
                  IF (do_single_scatt_chan .OR. do_dom_chan) THEN

                    baran_phfn_ad = 0._jprb

                    IF (solar(j)) THEN
                      musat = -1._jprb / raytracing%pathsat(lay,prof)
                      musun = -1._jprb / raytracing%pathsun(lay,prof)
                      zminphadiff = optp%optpiclb%baran_phfn_int%zminphadiff / deg2rad

                      musat_ad = 0._jprb
                      musun_ad = 0._jprb

                      IF (do_single_scatt_chan) THEN
                        phasint_ad = transmission_scatt_ir_ad%AZPHCLDDO(lay,j) * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
                        transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + &
                          transmission_scatt_ir_ad%AZPHCLDDO(lay,j) * transmission_scatt_ir%PHASINTDOCLD(i,lay,j)

                        CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, relazi, zminphadiff, &
                                             baran_phfn, optp%optpiclb%baran_phfn_int%cosphangle, &
                                             optp%optpiclb%baran_phfn_int%iphangle, phasint_ad, baran_phfn_ad)

                        musat_ad = -musat_ad
                      ENDIF

                      musat = -musat

                      phasint_ad = transmission_scatt_ir_ad%AZPHCLDUP(lay,j) * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
                      transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + &
                        transmission_scatt_ir_ad%AZPHCLDUP(lay,j) * transmission_scatt_ir%PHASINTUPCLD(i,lay,j)

                      CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, 180.0_jprb - relazi, zminphadiff, &
                                           baran_phfn, optp%optpiclb%baran_phfn_int%cosphangle, &
                                           optp%optpiclb%baran_phfn_int%iphangle, phasint_ad, baran_phfn_ad)

                      raytracing_ad%pathsun(lay,prof) = raytracing_ad%pathsun(lay,prof) + musun_ad * musun**2
                      raytracing_ad%pathsat(lay,prof) = raytracing_ad%pathsat(lay,prof) - musat_ad * musat**2
                    ENDIF

                    ! Compute Legendre coefficients
                    IF (do_dom_chan) THEN
                      sca_ad = sca_ad + SUM(thislegcoef(:) * legcoef_ad(:))
                      thislegcoef_ad(:) = thislegcoef_ad(:) + legcoef_ad(:) * sca

                      baran_phfn_interp_ad = 0._jprb
                      CALL calc_legendre_coef_gauss_ad(optp%optpiclb%q, optp%optpiclb%w, &
                                                       baran_phfn_interp, baran_phfn_interp_ad, dom_nstr, &
                                                       thislegcoef_ad(:))

                      CALL normalise_ad(baran_ngauss, optp%optpiclb%w, baran_phfn_interp_unnorm, baran_phfn_interp_ad)

                      CALL spline_interp_ad(thisnphangle, thiscosphangle(thisnphangle:1:-1), &
                                            baran_phfn(thisnphangle:1:-1), baran_phfn_ad(thisnphangle:1:-1), &
                                            baran_ngauss, optp%optpiclb%q, baran_phfn_interp_ad)

                      sca_ad = sca_ad + sumsca_ad
                    ENDIF

                    ! Compute Baran phase fn
                    CALL rttov_baran_calc_phase_ad(asym, asym_ad, thisphangle(1:thisnphangle), &
                          baran_phfn_ad(1:thisnphangle))
                  ENDIF

                  IF (do_chou_scaling_chan) THEN
                    transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + &
                        transmission_scatt_ir%GPARCLS(icld,lay,j) * transmission_scatt_ir_ad%GPARCLD(lay,j)
                    transmission_scatt_ir_ad%GPARCLS(icld,lay,j) = transmission_scatt_ir_ad%GPARCLS(icld,lay,j) + &
                        transmission_scatt_ir%OPDPSCLS(icld,lay,j) * transmission_scatt_ir_ad%GPARCLD(lay,j)
                    bpr_ad = bpr_ad + transmission_scatt_ir_ad%GPARCLS(icld,lay,j)
                  ENDIF

                  transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) = &
                      transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j) + transmission_scatt_ir_ad%OPDPSCLD(lay,j)
                  raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                      sca * transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j)
                  sca_ad = sca_ad + raytracing%ltick(lay,prof) * transmission_scatt_ir_ad%OPDPSCLS(icld,lay,j)
!                   transmission_scatt_ir_ad%OPDPACLS(icld,lay,j) = &
!                       transmission_scatt_ir_ad%OPDPACLS(icld,lay,j) + transmission_scatt_ir_ad%OPDPACLD(lay,j)
                  raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                      abso * transmission_scatt_ir_ad%OPDPACLD(lay,j)
                  abso_ad = abso_ad + raytracing%ltick(lay,prof) * transmission_scatt_ir_ad%OPDPACLD(lay,j)

                  CALL rttov_baran2014_calc_optpar_ad(optp, chan, &
                          profiles(prof)%t(lay), profiles_int(prof)%cloud(icld,lay), &
                          profiles_ad(prof)%t(lay), profiles_int_ad(prof)%cloud(icld,lay), &
                          abso_ad, sca_ad, bpr_ad, asym_ad)
                ENDIF ! ice_scheme
              ENDIF ! water or ice
            ENDIF ! cloud type present in layer
          ENDDO ! cloud types

!           IF (do_dom_chan) THEN
!             sumsca_ad = 0._jprb
!             legcoef_ad = 0._jprb
!           ENDIF

        ENDIF ! user_cld_opt_param or sccld coef file
      ENDDO ! layers
    ENDDO ! channels

!     IF (do_solar) THEN
!       transmission_scatt_ir_ad%AZPHCLDUP = 0._jprb
!       transmission_scatt_ir_ad%AZPHCLDUPLA = 0._jprb
!     ENDIF
! 
!     IF (do_single_scatt) THEN
!       transmission_scatt_ir_ad%AZPHCLDDO = 0._jprb
!       transmission_scatt_ir_ad%AZPHCLDDOLA = 0._jprb
!     ENDIF

!     IF (do_chou_scaling) THEN
!       transmission_scatt_ir_ad%GPARCLD = 0._jprb
!       transmission_scatt_ir_ad%GPARCLDLA = 0._jprb
!     ENDIF

!     transmission_scatt_ir_ad%OPDPACLD = 0._jprb
!     transmission_scatt_ir_ad%OPDPSCLD = 0._jprb
  ENDIF ! addclouds



  !----------------------------------------------------------------------------
  ! CALCULATE OPTICAL DEPTHS OF AEROSOLS
  !----------------------------------------------------------------------------
  IF (opts%rt_ir%addaerosl) THEN
    DO j = nchanprof, 1, -1
      chan = chanprof(j)%chan
      prof = chanprof(j)%prof
      relazi = profiles(prof)%azangle - profiles(prof)%sunazangle

      do_dom_chan = (solar(j) .AND. opts%rt_ir%vis_scatt_model == vis_scatt_dom) .OR. &
                    (thermal(j) .AND. opts%rt_ir%ir_scatt_model == ir_scatt_dom)
      do_chou_scaling_chan = thermal(j) .AND. opts%rt_ir%ir_scatt_model == ir_scatt_chou
      do_single_scatt_chan = solar(j) .AND. opts%rt_ir%vis_scatt_model == vis_scatt_single

      DO lay = nlayers, 1, -1

        !------------------------------------------------------------------------
        ! Calculate total aerosol optical depths
        !------------------------------------------------------------------------
        IF (solar(j)) THEN
          ! Full optical depth for solar channels
          transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) + &
            transmission_scatt_ir_ad%OPDPAERLASUN(lay,j)
          transmission_scatt_ir_ad%OPDPAAER(lay,j) = transmission_scatt_ir_ad%OPDPAAER(lay,j) + &
            transmission_scatt_ir_ad%OPDPAERLASUN(lay,j)

          IF (do_single_scatt_chan) THEN
            IF (transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir_ad%AZPHAERDO(lay,j) = transmission_scatt_ir_ad%AZPHAERDO(lay,j) + &
                transmission_scatt_ir_ad%AZPHACDO(0,lay,j) / transmission_scatt_ir%OPDPSAER(lay,j)
              transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) - &
                transmission_scatt_ir_ad%AZPHACDO(0,lay,j) * &
                transmission_scatt_ir%AZPHAERDO(lay,j) / transmission_scatt_ir%OPDPSAER(lay,j)**2
            ENDIF
          ENDIF
          IF (transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
            transmission_scatt_ir_ad%AZPHAERUP(lay,j) = transmission_scatt_ir_ad%AZPHAERUP(lay,j) + &
              transmission_scatt_ir_ad%AZPHACUP(0,lay,j) / transmission_scatt_ir%OPDPSAER(lay,j)
            transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) - &
              transmission_scatt_ir_ad%AZPHACUP(0,lay,j) * &
              transmission_scatt_ir%AZPHAERUP(lay,j) / transmission_scatt_ir%OPDPSAER(lay,j)**2
          ENDIF
        ENDIF

        IF (thermal(j)) THEN
          IF (do_chou_scaling_chan) THEN
            ! Chou-scaled optical depth for thermal channels
            transmission_scatt_ir_ad%OPDPAAER(lay,j) = transmission_scatt_ir_ad%OPDPAAER(lay,j) + &
              transmission_scatt_ir_ad%OPDPAERLA(lay,j)
            transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) + &
              transmission_scatt_ir_ad%OPDPAERLA(lay,j) * transmission_scatt_ir%GPARAERLA(lay,j)
            transmission_scatt_ir_ad%GPARAERLA(lay,j) = transmission_scatt_ir_ad%GPARAERLA(lay,j) + &
              transmission_scatt_ir_ad%OPDPAERLA(lay,j) * transmission_scatt_ir%OPDPSAER(lay,j)

            IF (transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir_ad%GPARAER(lay,j) = transmission_scatt_ir_ad%GPARAER(lay,j) + &
                transmission_scatt_ir_ad%GPARAERLA(lay,j) / transmission_scatt_ir%OPDPSAER(lay,j)
              transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) - &
                transmission_scatt_ir%GPARAER(lay,j) * transmission_scatt_ir_ad%GPARAERLA(lay,j) / &
                transmission_scatt_ir%OPDPSAER(lay,j) ** 2_jpim
            ENDIF
          ELSE
            ! Full optical depth for thermal channels
            transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) + &
              transmission_scatt_ir_ad%OPDPAERLA(lay,j)
            transmission_scatt_ir_ad%OPDPAAER(lay,j) = transmission_scatt_ir_ad%OPDPAAER(lay,j) + &
              transmission_scatt_ir_ad%OPDPAERLA(lay,j)
          ENDIF
        ENDIF

        !----------------------------------------------------------------------
        ! Calculate combined aerosol parameters for layer
        !----------------------------------------------------------------------
        IF (opts%rt_ir%user_aer_opt_param) THEN

          IF (solar(j)) THEN
            musat = -1._jprb / raytracing%pathsat(lay,prof)
            musun = -1._jprb / raytracing%pathsun(lay,prof)
            zminphadiff = aer_opt_param%phasefn_int%zminphadiff / deg2rad

            musat_ad = 0._jprb
            musun_ad = 0._jprb

            IF (do_single_scatt_chan) THEN
              phasint_ad = transmission_scatt_ir_ad%AZPHAERDO(lay,j) * transmission_scatt_ir%OPDPSAER(lay,j)
              transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) + &
                transmission_scatt_ir_ad%AZPHAERDO(lay,j) * transmission_scatt_ir%PHASINTDOAER(1,lay,j)

              CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, relazi, zminphadiff, &
                                   aer_opt_param%pha(:,lay,j), aer_opt_param%phasefn_int%cosphangle, &
                                   aer_opt_param%phasefn_int%iphangle, phasint_ad)

              musat_ad = -musat_ad
            ENDIF

            musat = -musat

            phasint_ad = transmission_scatt_ir_ad%AZPHAERUP(lay,j) * transmission_scatt_ir%OPDPSAER(lay,j)
            transmission_scatt_ir_ad%OPDPSAER(lay,j) = transmission_scatt_ir_ad%OPDPSAER(lay,j) + &
              transmission_scatt_ir_ad%AZPHAERUP(lay,j) * transmission_scatt_ir%PHASINTUPAER(1,lay,j)

            CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, 180._jprb - relazi, zminphadiff, &
                                 aer_opt_param%pha(:,lay,j), aer_opt_param%phasefn_int%cosphangle, &
                                 aer_opt_param%phasefn_int%iphangle, phasint_ad)

            raytracing_ad%pathsun(lay,prof) = raytracing_ad%pathsun(lay,prof) + musun_ad * musun**2
            raytracing_ad%pathsat(lay,prof) = raytracing_ad%pathsat(lay,prof) - musat_ad * musat**2
          ENDIF

          IF (do_dom_chan) THEN
            transmission_scatt_ir_ad%scaaer(lay,j) = 0._jprb
!             transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,0,lay) = 0._jprb
          ENDIF

          IF (do_chou_scaling_chan) THEN
            raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                                            aer_opt_param%sca(lay,j) * &
                                            aer_opt_param%bpr(lay,j) * &
                                            transmission_scatt_ir_ad%GPARAER(lay,j)
          ENDIF

          raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                                          aer_opt_param%sca(lay,j) * &
                                          transmission_scatt_ir_ad%OPDPSAER(lay,j)
          raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                                          aer_opt_param%abs(lay,j) * &
                                          transmission_scatt_ir_ad%OPDPAAER(lay,j)
        ELSE

          !------------------------------------------------------------------
          ! Calculate final phase function Leg. coefs for all aerosol types
          !------------------------------------------------------------------
          IF (do_dom_chan) THEN

            ! Retrieve direct model results (avoid recomputing)
            sumsca = transmission_scatt_ir%scaaer(lay,j)
            legcoef(:) = sumsca * transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,0,lay)

            sumsca_ad = 0._jprb
            legcoef_ad = 0._jprb

            IF (sumsca /= 0._jprb) THEN
              sumsca_ad = sumsca_ad - &
                SUM(transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,0,lay) * legcoef(:)) / sumsca ** 2_jpim
              legcoef_ad(:) = &!legcoef_ad(:) + &
                transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef(:,0,lay) / sumsca
              sumsca_ad = sumsca_ad + transmission_scatt_ir_ad%scaaer(lay,j)
            ENDIF
          ENDIF


          DO i = 1, aux%iaernum(lay,prof)
            iaer = aux%iaertyp(i,lay,prof)

            ! Direct model results for this aerosol type
            IF (do_dom_chan .OR. do_single_scatt_chan) thislegcoef(:) = 0._jprb

            ! Subroutine call was much slower than inlining
!             CALL aer_interp_relhum(opts, chan, dom_nstr, iaer, thermal(j), solar(j), &
!                                    coef_scatt_ir, optp, aux%relhum(lay,prof), &
!                                    abso, sca, bpr, thislegcoef, aer_phfn)

            IF (coef_scatt_ir%fmv_aer_rh(iaer) /= 1) THEN
              ! Interpolate scattering parameters to actual value of relative humidity
              DO k = 1, coef_scatt_ir%fmv_aer_rh(iaer) - 1
                IF (aux%relhum(lay,prof) >= optp%optpaer(iaer)%fmv_aer_rh_val(k) .AND. &
                    aux%relhum(lay,prof) <= optp%optpaer(iaer)%fmv_aer_rh_val(k+1)) THEN

                  frach = (aux%relhum(lay,prof) - optp%optpaer(iaer)%fmv_aer_rh_val(k)) / &
                          (optp%optpaer(iaer)%fmv_aer_rh_val(k+1) - &
                           optp%optpaer(iaer)%fmv_aer_rh_val(k))
                  afac  = (optp%optpaer(iaer)%abs(chan,k+1) - optp%optpaer(iaer)%abs(chan,k))
                  abso  = optp%optpaer(iaer)%abs(chan,k) + afac * frach
                  sfac  = (optp%optpaer(iaer)%sca(chan,k+1) - optp%optpaer(iaer)%sca(chan,k))
                  sca   = optp%optpaer(iaer)%sca(chan,k) + sfac * frach

                  IF (do_chou_scaling_chan) THEN
                    gfac = (optp%optpaer(iaer)%bpr(chan,k+1) - optp%optpaer(iaer)%bpr(chan,k))
                    bpr  = optp%optpaer(iaer)%bpr(chan,k) + gfac * frach
                  ENDIF

                  IF (do_dom_chan) THEN
                    nmom = MIN(MAX(optp%optpaer(iaer)%nmom(chan,k), optp%optpaer(iaer)%nmom(chan,k+1)), dom_nstr)
                    pfac1(0:nmom) = (optp%optpaer(iaer)%legcoef(1:nmom+1,chan,k+1) - &
                                     optp%optpaer(iaer)%legcoef(1:nmom+1,chan,k))
                    thislegcoef(0:nmom) = optp%optpaer(iaer)%legcoef(1:nmom+1,chan,k) + pfac1(0:nmom) * frach
                  ENDIF

                  IF (solar(j)) THEN
                    phchan = coef_scatt_ir%aer_pha_index(chan)
                    pfac2(:) = (optp%optpaer(iaer)%pha(:,phchan,k+1) - &
                                optp%optpaer(iaer)%pha(:,phchan,k))
                    aer_phfn(:) = optp%optpaer(iaer)%pha(:,phchan,k) + pfac2(:) * frach
                  ENDIF
                  EXIT
                ENDIF
              ENDDO
            ELSE
              ! Particle doesn't change with rel. hum.
              abso = optp%optpaer(iaer)%abs(chan,1)
              sca  = optp%optpaer(iaer)%sca(chan,1)
              IF (do_chou_scaling_chan) THEN
                bpr = optp%optpaer(iaer)%bpr(chan,1)
              ENDIF
              IF (do_dom_chan) THEN
                nmom = MIN(optp%optpaer(iaer)%nmom(chan,1), dom_nstr)
                thislegcoef(0:nmom) = optp%optpaer(iaer)%legcoef(1:nmom+1,chan,1)
              ENDIF
              IF (solar(j)) THEN
                phchan = coef_scatt_ir%aer_pha_index(chan)
                aer_phfn(:) = optp%optpaer(iaer)%pha(:,phchan,1)
              ENDIF
            ENDIF


            ! Adjoint calculation

            !------------------------------------------------------------------
            ! Accumulate total aerosol optical parameters (all particles)
            !------------------------------------------------------------------
            ! For pre-defined particle types OD calculated as (aerosol amount in layer) *
            !   (aerosol ext coeff for given layer RH) * (layer thickness)
            ! OD is accumulated for each aerosol type - arrays are zeroed above.

            sca_ad = 0._jprb

            IF (solar(j)) THEN
              musat = -1._jprb / raytracing%pathsat(lay,prof)
              musun = -1._jprb / raytracing%pathsun(lay,prof)
              zminphadiff = coef_scatt_ir%aer_phfn_int%zminphadiff / deg2rad

              musat_ad = 0._jprb
              musun_ad = 0._jprb
              aer_phfn_ad = 0._jprb

              IF (do_single_scatt_chan) THEN
                profiles_int_ad(prof)%aerosols(iaer,lay) = profiles_int_ad(prof)%aerosols(iaer,lay) + &
                  transmission_scatt_ir_ad%AZPHAERDO(lay,j) * transmission_scatt_ir%PHASINTDOAER(i,lay,j) * &
                  sca * raytracing%ltick(lay,prof)
                phasint_ad = &
                  transmission_scatt_ir_ad%AZPHAERDO(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * &
                  sca * raytracing%ltick(lay,prof)
                sca_ad = sca_ad + &
                  transmission_scatt_ir_ad%AZPHAERDO(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * &
                  transmission_scatt_ir%PHASINTDOAER(i,lay,j) * raytracing%ltick(lay,prof)
                raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                  transmission_scatt_ir_ad%AZPHAERDO(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * &
                  transmission_scatt_ir%PHASINTDOAER(i,lay,j) * sca

                CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, relazi, zminphadiff, &
                                   aer_phfn, coef_scatt_ir%aer_phfn_int%cosphangle, &
                                   coef_scatt_ir%aer_phfn_int%iphangle, phasint_ad, aer_phfn_ad)

                musat_ad = -musat_ad
              ENDIF

              musat = -musat

              profiles_int_ad(prof)%aerosols(iaer,lay) = profiles_int_ad(prof)%aerosols(iaer,lay) + &
                transmission_scatt_ir_ad%AZPHAERUP(lay,j) * transmission_scatt_ir%PHASINTUPAER(i,lay,j) * &
                sca * raytracing%ltick(lay,prof)
              phasint_ad = &
                transmission_scatt_ir_ad%AZPHAERUP(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * &
                sca * raytracing%ltick(lay,prof)
              sca_ad = sca_ad + &
                transmission_scatt_ir_ad%AZPHAERUP(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * &
                transmission_scatt_ir%PHASINTUPAER(i,lay,j) * raytracing%ltick(lay,prof)
              raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                transmission_scatt_ir_ad%AZPHAERUP(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * &
                transmission_scatt_ir%PHASINTUPAER(i,lay,j) * sca

              CALL int_phase_fn_ad(musat, musat_ad, musun, musun_ad, 180._jprb - relazi, zminphadiff, &
                                 aer_phfn, coef_scatt_ir%aer_phfn_int%cosphangle, &
                                 coef_scatt_ir%aer_phfn_int%iphangle, phasint_ad, aer_phfn_ad)

              raytracing_ad%pathsun(lay,prof) = raytracing_ad%pathsun(lay,prof) + musun_ad * musun**2
              raytracing_ad%pathsat(lay,prof) = raytracing_ad%pathsat(lay,prof) - musat_ad * musat**2
            ENDIF

            IF (do_dom_chan) THEN
              thislegcoef_ad = 0._jprb
              sca_ad = sca_ad + &
                  SUM(legcoef_ad(:) * thislegcoef(:)) * profiles_int(prof)%aerosols(iaer,lay)
              profiles_int_ad(prof)%aerosols(iaer,lay) = profiles_int_ad(prof)%aerosols(iaer,lay) + &
                  SUM(legcoef_ad(:) * thislegcoef(:)) * sca
              thislegcoef_ad(:) = thislegcoef_ad(:) + &
                  legcoef_ad(:) * profiles_int(prof)%aerosols(iaer,lay) * sca

              sca_ad = sca_ad + sumsca_ad * profiles_int(prof)%aerosols(iaer,lay)
              profiles_int_ad(prof)%aerosols(iaer,lay) = profiles_int_ad(prof)%aerosols(iaer,lay) + sumsca_ad * sca
            ENDIF

            IF (do_chou_scaling_chan) THEN
!               bpr_ad = 0._jprb

              raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                  transmission_scatt_ir_ad%GPARAER(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * sca * bpr
              bpr_ad = & !bpr_ad + &
                  transmission_scatt_ir_ad%GPARAER(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * &
                  sca * raytracing%ltick(lay,prof)
              sca_ad = sca_ad + &
                  transmission_scatt_ir_ad%GPARAER(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * &
                  bpr * raytracing%ltick(lay,prof)
              profiles_int_ad(prof)%aerosols(iaer,lay) = profiles_int_ad(prof)%aerosols(iaer,lay) + &
                  transmission_scatt_ir_ad%GPARAER(lay,j) * sca * bpr * raytracing%ltick(lay,prof)
            ENDIF

            raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                transmission_scatt_ir_ad%OPDPSAER(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * sca
            sca_ad = sca_ad + &
                transmission_scatt_ir_ad%OPDPSAER(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * &
                raytracing%ltick(lay,prof)
            profiles_int_ad(prof)%aerosols(iaer,lay) = profiles_int_ad(prof)%aerosols(iaer,lay) + &
                transmission_scatt_ir_ad%OPDPSAER(lay,j) * sca * raytracing%ltick(lay,prof)

            raytracing_ad%ltick(lay,prof) = raytracing_ad%ltick(lay,prof) + &
                transmission_scatt_ir_ad%OPDPAAER(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * abso
            abso_ad = & !abso_ad + &
                transmission_scatt_ir_ad%OPDPAAER(lay,j) * profiles_int(prof)%aerosols(iaer,lay) * &
                raytracing%ltick(lay,prof)
            profiles_int_ad(prof)%aerosols(iaer,lay) = profiles_int_ad(prof)%aerosols(iaer,lay) + &
                transmission_scatt_ir_ad%OPDPAAER(lay,j) * abso * raytracing%ltick(lay,prof)

!             CALL aer_interp_relhum_ad(opts, chan, dom_nstr, iaer, thermal(j), solar(j), &
!                                       coef_scatt_ir, optp, aux%relhum(lay,prof), aux_ad%relhum(lay,prof), &
!                                       abso_ad, sca_ad, bpr_ad, thislegcoef_ad, aer_phfn_ad)

            IF (coef_scatt_ir%fmv_aer_rh(iaer) /= 1) THEN
              ! Interpolate scattering parameters to actual value of relative humidity
              DO k = 1, coef_scatt_ir%fmv_aer_rh(iaer) - 1
                IF (aux%relhum(lay,prof) >= optp%optpaer(iaer)%fmv_aer_rh_val(k) .AND. &
                    aux%relhum(lay,prof) <= optp%optpaer(iaer)%fmv_aer_rh_val(k+1)) THEN
                  afac  = (optp%optpaer(iaer)%abs(chan,k+1) - optp%optpaer(iaer)%abs(chan,k))
                  sfac  = (optp%optpaer(iaer)%sca(chan,k+1) - optp%optpaer(iaer)%sca(chan,k))

                  frach_ad = 0._jprb

                  IF (solar(j)) THEN
                    phchan = coef_scatt_ir%aer_pha_index(chan)
                    pfac2(:) = (optp%optpaer(iaer)%pha(:,phchan,k+1) - &
                                optp%optpaer(iaer)%pha(:,phchan,k))
                    frach_ad = frach_ad + SUM(pfac2(:) * aer_phfn_ad(:))
                  ENDIF

                  IF (do_dom_chan) THEN
                    nmom = MIN(MAX(optp%optpaer(iaer)%nmom(chan,k), optp%optpaer(iaer)%nmom(chan,k+1)), dom_nstr)
                    pfac1(0:nmom) = (optp%optpaer(iaer)%legcoef(1:nmom+1,chan,k+1) - &
                                     optp%optpaer(iaer)%legcoef(1:nmom+1,chan,k))
                    frach_ad = frach_ad + SUM(pfac1(0:nmom) * thislegcoef_ad(0:nmom))
                  ENDIF

                  IF (do_chou_scaling_chan) THEN
                    gfac  = (optp%optpaer(iaer)%bpr(chan,k+1) - optp%optpaer(iaer)%bpr(chan,k))
                    frach_ad = frach_ad + gfac * bpr_ad
                  ENDIF

                  frach_ad = frach_ad + sfac * sca_ad
                  frach_ad = frach_ad + afac * abso_ad
                  aux_ad%relhum(lay,prof) = aux_ad%relhum(lay,prof) + frach_ad / &
                                            (optp%optpaer(iaer)%fmv_aer_rh_val(k+1) - &
                                             optp%optpaer(iaer)%fmv_aer_rh_val(k))
                  EXIT
                ENDIF
              ENDDO
!             ELSE
              ! Particle doesn't change with rel. hum. - not strictly necessary to zero the variables
            ENDIF

          ENDDO ! aer types

!           IF (do_dom_chan) THEN
!             sumsca_ad = 0._jprb
!             legcoef_ad(:) = 0._jprb
!           ENDIF

        ENDIF ! user_aer_opt_param or scaer coef file
      ENDDO ! layers
    ENDDO ! channels

!     transmission_scatt_ir_ad%OPDPAERLA(:,:) = 0._jprb

!     IF (do_solar) transmission_scatt_ir_ad%AZPHAERUP = 0._jprb
!     IF (do_single_scatt) transmission_scatt_ir_ad%AZPHAERDO = 0._jprb

!     IF (do_chou_scaling) THEN
!       transmission_scatt_ir_ad%GPARAER = 0._jprb
!       transmission_scatt_ir_ad%GPARAERLA = 0._jprb
!     ENDIF

  ENDIF ! opts%rt_ir%addaerosl

!   IF (do_solar) transmission_scatt_ir_ad%AZPHACUP = 0._jprb
!   IF (do_single_scatt) transmission_scatt_ir_ad%AZPHACDO = 0._jprb

!   transmission_scatt_ir_ad%OPDPAAER = 0._jprb
!   transmission_scatt_ir_ad%OPDPSAER = 0._jprb

!   IF (do_dom) THEN
!     IF (opts%rt_ir%addaerosl) transmission_scatt_ir_ad%scaaer = 0
!     IF (opts%rt_ir%addclouds) transmission_scatt_ir_ad%scacld = 0
!     DO j = 1, nchanprof
!       IF (ASSOCIATED(transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef)) &
!           transmission_scatt_ir_dyn_ad%phasefn(j)%legcoef = 0._jprb
!     ENDDO
!   ENDIF

  IF (do_solar) THEN
!     transmission_scatt_ir_ad%OPDPACLSUN = 0._jprb
  ENDIF

  IF (do_thermal) THEN
!     transmission_scatt_ir_ad%OPDPACL = 0._jprb
  ENDIF

  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_AD', 1_jpim, ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE int_phase_fn_ad(musat, musat_ad, musun, musun_ad, relazi, zminphadiff, &
                             pha, cospha, ipha, phasint_ad, pha_ad)
    ! Interpolate phase function to scattering angle
    ! pha_ad may be omitted if the phase function is static
    REAL(KIND=jprb),           INTENT(IN)    :: musat, musun, relazi
    REAL(KIND=jprb),           INTENT(INOUT) :: musat_ad, musun_ad
    REAL(KIND=jprb),           INTENT(IN)    :: zminphadiff
    REAL(KIND=jprb),           INTENT(IN)    :: pha(:)
    REAL(KIND=jprb),           INTENT(IN)    :: cospha(:)
    INTEGER(KIND=jpim),        INTENT(IN)    :: ipha(:)
    REAL(KIND=jprb),           INTENT(IN)    :: phasint_ad
    REAL(KIND=jprb), OPTIONAL, INTENT(INOUT) :: pha_ad(:)

    INTEGER(KIND=jpim) :: ikk, kk
    REAL(KIND=jprb)    :: ztmpx, ztmpx_ad
    REAL(KIND=jprb)    :: scattangle, scattangle_ad, deltap, deltap_ad, delta

    ztmpx = SQRT((1._jprb - musat ** 2) * (1._jprb - musun ** 2))

    ztmpx_ad      = 0._jprb
    scattangle_ad = 0._jprb
    deltap_ad     = 0._jprb

    scattangle    = musat * musun + ztmpx * COS(relazi * deg2rad)
    ikk           = MAX(1_jpim, INT(ACOS(scattangle) * zminphadiff, jpim))
    kk            = ipha(ikk) - 1_jpim
    deltap        = pha(kk + 1) - pha(kk)
    delta         = cospha(kk) - cospha(kk + 1)

    IF (PRESENT(pha_ad)) THEN
      pha_ad(kk) = pha_ad(kk) + phasint_ad
      deltap_ad = deltap_ad + phasint_ad * (cospha(kk) - scattangle) / delta
      scattangle_ad = scattangle_ad - deltap * phasint_ad / delta
      pha_ad(kk + 1) = pha_ad(kk + 1) + deltap_ad
      pha_ad(kk) = pha_ad(kk) - deltap_ad
    ELSE
      scattangle_ad = scattangle_ad - deltap * phasint_ad / delta
    ENDIF

    musat_ad = musat_ad + scattangle_ad * musun
    musun_ad = musun_ad + scattangle_ad * musat
    ztmpx_ad = ztmpx_ad + scattangle_ad * COS(relazi * deg2rad)

    IF (ABS(musat) == 1._jprb .OR. ABS(musun) == 1._jprb) THEN
      ztmpx_ad = 0._jprb
    ELSE
      musat_ad = musat_ad - (1._jprb - musun ** 2) * musat * ztmpx_ad / ztmpx
      musun_ad = musun_ad - (1._jprb - musat ** 2) * musun * ztmpx_ad / ztmpx
    ENDIF

  END SUBROUTINE int_phase_fn_ad

END SUBROUTINE rttov_opdpscattir_ad
