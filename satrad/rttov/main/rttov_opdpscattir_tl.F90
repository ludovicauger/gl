! Description:
!> @file
!!   TL of combined optical properties of aerosols and/or clouds.
!
!> @brief
!!   TL of combined optical properties of aerosols and/or clouds.
!!
!! @details
!!   TL of combined optical properties of aerosols and/or clouds.
!!
!! @param[in]     nlayers                       number of layers in input profile
!! @param[in]     chanprof                      specifies channels and profiles to simulate
!! @param[in]     opts                          options to configure the simulations
!! @param[in]     dom_nstr                      number of DOM streams
!! @param[in]     aux                           additional internal profile variables
!! @param[in,out] aux_tl                        additional internal profile variable perturbations
!! @param[in]     ircld                         computed cloud column data
!! @param[in]     profiles                      input atmospheric profiles and surface variables
!! @param[in]     profiles_tl                   atmospheric profiles and surface variable perturbations
!! @param[in]     profiles_int                  profiles in internal units
!! @param[in]     profiles_int_tl               profile perturbations in internal units
!! @param[in]     aer_opt_param                 explicit aerosol optical properties per channel (optional)
!! @param[in]     cld_opt_param                 explicit cloud optical properties per channel (optional)
!! @param[in]     do_thermal                    flag to indicate if any thermal (emissive) simulations are being performed
!! @param[in]     thermal                       per-channel flag to indicate if thermal (emissive) simulations are being
!!                                              performed
!! @param[in]     do_solar                      flag to indicate if any solar simulations are being performed
!! @param[in]     solar                         per-channel flag to indicate if any solar simulations are being performed
!! @param[in]     coef                          optical depth coefficients structure
!! @param[in]     coef_scatt_ir                 IR scattering coefficients structure
!! @param[in]     optp                          optical properties coefficients structure
!! @param[in]     raytracing                    raytracing structure
!! @param[in]     raytracing_tl                 TL of raytracing structure
!! @param[in]     transmission_scatt_ir         computed optical depths
!! @param[in,out] transmission_scatt_ir_tl      computed optical depth perturbations
!! @param[in,out] transmission_scatt_ir_dyn     computed optical depths per cloud column and phase functions
!! @param[in,out] transmission_scatt_ir_dyn_tl  computed optical depth perturbations per cloud column and phase function
!!                                              perturbations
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
SUBROUTINE rttov_opdpscattir_tl( &
              nlayers,                         &
              chanprof,                        &
              opts,                            &
              dom_nstr,                        &
              aux,                             &
              aux_tl,                          &
              ircld,                           &
              profiles,                        &
              profiles_tl,                     &
              profiles_int,                    &
              profiles_int_tl,                 &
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
              raytracing_tl,                   &
              transmission_scatt_ir,           &
              transmission_scatt_ir_tl,        &
              transmission_scatt_ir_dyn,       &
              transmission_scatt_ir_dyn_tl)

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
!        aer_interp_relhum_tl,        &
       spline_interp_tl,            &
       normalise_tl,                &
       calc_legendre_coef_gauss_tl
!INTF_ON
  IMPLICIT NONE
  INTEGER(KIND=jpim),                INTENT(IN)    :: nlayers
  TYPE(rttov_chanprof),              INTENT(IN)    :: chanprof(:)
  TYPE(rttov_options),               INTENT(IN)    :: opts
  INTEGER(KIND=jpim),                INTENT(IN)    :: dom_nstr
  TYPE(rttov_profile_aux),           INTENT(IN)    :: aux
  TYPE(rttov_profile_aux),           INTENT(INOUT) :: aux_tl
  TYPE(rttov_ircld),                 INTENT(IN)    :: ircld
  TYPE(rttov_profile),               INTENT(IN)    :: profiles(:)
  TYPE(rttov_profile),               INTENT(IN)    :: profiles_tl(SIZE(profiles))
  TYPE(rttov_profile),               INTENT(IN)    :: profiles_int(SIZE(profiles))
  TYPE(rttov_profile),               INTENT(IN)    :: profiles_int_tl(SIZE(profiles))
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
  TYPE(rttov_raytracing),            INTENT(IN)    :: raytracing_tl
  TYPE(rttov_transmission_scatt_ir), INTENT(IN)    :: transmission_scatt_ir
  TYPE(rttov_transmission_scatt_ir), INTENT(INOUT) :: transmission_scatt_ir_tl
  TYPE(rttov_transmission_scatt_ir), INTENT(IN)    :: transmission_scatt_ir_dyn
  TYPE(rttov_transmission_scatt_ir), INTENT(INOUT) :: transmission_scatt_ir_dyn_tl
!INTF_END

#include "rttov_baran2014_calc_optpar_tl.intfb.h"
#include "rttov_baran_calc_phase_tl.intfb.h"

  LOGICAL(KIND=jplm) :: do_dom, do_chou_scaling, do_single_scatt
  LOGICAL(KIND=jplm) :: do_dom_chan, do_chou_scaling_chan, do_single_scatt_chan
  INTEGER(KIND=jpim) :: nchanprof
  INTEGER(KIND=jpim) :: i, j, k, k1, k2
  INTEGER(KIND=jpim) :: prof, chan, phchan
  INTEGER(KIND=jpim) :: ice_scheme, ist, isti, iaer, icld
  INTEGER(KIND=jpim) :: lev, lay
  REAL(KIND=jprb)    :: opd_tl, opdsun_tl
  REAL(KIND=jprb)    :: dgfrac, dgfrac_tl
  REAL(KIND=jprb)    :: abso, abso_tl
  REAL(KIND=jprb)    :: sca, sca_tl
  REAL(KIND=jprb)    :: sumsca, sumsca_tl
  REAL(KIND=jprb)    :: bpr, bpr_tl
  REAL(KIND=jprb)    :: asym, asym_tl
  REAL(KIND=jprb)    :: tmpval
  REAL(KIND=jprb)    :: afac, sfac, gfac, frach, frach_tl
  REAL(KIND=jprb)    :: pfac1(0:dom_nstr)
  REAL(KIND=jprb)    :: pfac2(coef_scatt_ir%aer_nphangle)

  INTEGER(KIND=jpim) :: nmom
  REAL(KIND=jprb)    :: legcoef(0:dom_nstr), thislegcoef(0:dom_nstr)
  REAL(KIND=jprb)    :: legcoefcld(0:dom_nstr)
  REAL(KIND=jprb)    :: legcoef_tl(0:dom_nstr), thislegcoef_tl(0:dom_nstr)
  REAL(KIND=jprb)    :: aer_phfn(coef_scatt_ir%aer_nphangle)
  REAL(KIND=jprb)    :: aer_phfn_tl(coef_scatt_ir%aer_nphangle)
  REAL(KIND=jprb)    :: icl_phfn(coef_scatt_ir%icl_nphangle)
  REAL(KIND=jprb)    :: icl_phfn_tl(coef_scatt_ir%icl_nphangle)
  REAL(KIND=jprb)    :: zminphadiff
  REAL(KIND=jprb)    :: relazi, musat, musun
  REAL(KIND=jprb)    :: musat_tl, musun_tl, phasint_tl
  INTEGER(KIND=jpim) :: thisnphangle
  REAL(KIND=jprb)    :: thisphangle(nphangle_hires), thiscosphangle(nphangle_hires)
  REAL(KIND=jprb)    :: baran_phfn(1:nphangle_hires), baran_phfn_tl(1:nphangle_hires)
  REAL(KIND=jprb)    :: baran_phfn_interp(baran_ngauss), baran_phfn_interp_tl(baran_ngauss)

  REAL   (KIND=JPRB) :: ZHOOK_HANDLE
!-----End of header-------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_TL', 0_jpim, ZHOOK_HANDLE)
  nchanprof = SIZE(chanprof)

  do_dom = (do_solar .AND. opts%rt_ir%vis_scatt_model == vis_scatt_dom) .OR. &
           (do_thermal .AND. opts%rt_ir%ir_scatt_model == ir_scatt_dom)
  do_chou_scaling = do_thermal .AND. opts%rt_ir%ir_scatt_model == ir_scatt_chou
  do_single_scatt = do_solar .AND. opts%rt_ir%vis_scatt_model == vis_scatt_single

  IF (do_thermal) transmission_scatt_ir_tl%OPDPACL = 0._jprb
  IF (do_solar) transmission_scatt_ir_tl%OPDPACLSUN = 0._jprb

  IF (do_dom) THEN
    IF (opts%rt_ir%addaerosl) transmission_scatt_ir_tl%scaaer = 0
    IF (opts%rt_ir%addclouds) transmission_scatt_ir_tl%scacld = 0
    DO j = 1, nchanprof
      IF (ASSOCIATED(transmission_scatt_ir_dyn_tl%phasefn(j)%legcoef)) &
          transmission_scatt_ir_dyn_tl%phasefn(j)%legcoef = 0._jprb
    ENDDO
  ENDIF

  !----------------------------------------------------------------------------
  ! CALCULATE OPTICAL DEPTHS OF AEROSOLS
  !----------------------------------------------------------------------------
  transmission_scatt_ir_tl%OPDPAAER = 0._jprb
  transmission_scatt_ir_tl%OPDPSAER = 0._jprb

  IF (do_solar) transmission_scatt_ir_tl%AZPHACUP = 0._jprb
  IF (do_single_scatt) transmission_scatt_ir_tl%AZPHACDO = 0._jprb

  IF (opts%rt_ir%addaerosl) THEN

    IF (do_chou_scaling) THEN
      transmission_scatt_ir_tl%GPARAER = 0._jprb
      transmission_scatt_ir_tl%GPARAERLA = 0._jprb
    ENDIF

    IF (do_solar) transmission_scatt_ir_tl%AZPHAERUP = 0._jprb
    IF (do_single_scatt) transmission_scatt_ir_tl%AZPHAERDO = 0._jprb

    DO j = 1, nchanprof
      chan = chanprof(j)%chan
      prof = chanprof(j)%prof
      relazi = profiles(prof)%azangle - profiles(prof)%sunazangle

      do_dom_chan = (solar(j) .AND. opts%rt_ir%vis_scatt_model == vis_scatt_dom) .OR. &
                    (thermal(j) .AND. opts%rt_ir%ir_scatt_model == ir_scatt_dom)
      do_chou_scaling_chan = thermal(j) .AND. opts%rt_ir%ir_scatt_model == ir_scatt_chou
      do_single_scatt_chan = solar(j) .AND. opts%rt_ir%vis_scatt_model == vis_scatt_single

      DO lay = 1, nlayers

        !----------------------------------------------------------------------
        ! Calculate combined aerosol parameters for layer
        !----------------------------------------------------------------------
        IF (opts%rt_ir%user_aer_opt_param) THEN
          transmission_scatt_ir_tl%OPDPAAER(lay,j) = aer_opt_param%abs(lay,j) * &
                                                     raytracing_tl%ltick(lay,prof)
          transmission_scatt_ir_tl%OPDPSAER(lay,j) = aer_opt_param%sca(lay,j) * &
                                                     raytracing_tl%ltick(lay,prof)
          IF (do_chou_scaling_chan) THEN
            transmission_scatt_ir_tl%GPARAER(lay,j) = aer_opt_param%sca(lay,j) * &
                                                      aer_opt_param%bpr(lay,j) * &
                                                      raytracing_tl%ltick(lay,prof)
          ENDIF

          IF (do_dom_chan) THEN
            transmission_scatt_ir_tl%scaaer(lay,j) = 0._jprb
            transmission_scatt_ir_dyn_tl%phasefn(j)%legcoef(:,0,lay) = 0._jprb
          ENDIF

          IF (solar(j)) THEN
            musat =  1._jprb / raytracing%pathsat(lay,prof)
            musat_tl = -raytracing_tl%pathsat(lay,prof) * musat**2
            musun = -1._jprb / raytracing%pathsun(lay,prof)
            musun_tl = raytracing_tl%pathsun(lay,prof) * musun**2
            zminphadiff = aer_opt_param%phasefn_int%zminphadiff / deg2rad

            CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, 180.0_jprb - relazi, zminphadiff, &
                                 aer_opt_param%pha(:,lay,j), aer_opt_param%phasefn_int%cosphangle, &
                                 aer_opt_param%phasefn_int%iphangle, phasint_tl)

            transmission_scatt_ir_tl%AZPHAERUP(lay,j) = transmission_scatt_ir_tl%AZPHAERUP(lay,j) + &
                                                        phasint_tl * transmission_scatt_ir%OPDPSAER(lay,j) + &
                                                        transmission_scatt_ir%PHASINTUPAER(1,lay,j) * &
                                                        transmission_scatt_ir_tl%OPDPSAER(lay,j)
            IF (do_single_scatt_chan) THEN
              musat = -musat
              musat_tl = -musat_tl

              CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, relazi, zminphadiff, &
                                   aer_opt_param%pha(:,lay,j), aer_opt_param%phasefn_int%cosphangle, &
                                   aer_opt_param%phasefn_int%iphangle, phasint_tl)

              transmission_scatt_ir_tl%AZPHAERDO(lay,j) = transmission_scatt_ir_tl%AZPHAERDO(lay,j) + &
                                                          phasint_tl * transmission_scatt_ir%OPDPSAER(lay,j) + &
                                                          transmission_scatt_ir%PHASINTDOAER(1,lay,j) * &
                                                          transmission_scatt_ir_tl%OPDPSAER(lay,j)
            ENDIF
          ENDIF
        ELSE
          IF (do_dom_chan) THEN
            sumsca = 0._jprb
            sumsca_tl = 0._jprb
            legcoef(:) = 0._jprb
            legcoef_tl(:) = 0._jprb
          ENDIF

          DO i = 1, aux%iaernum(lay,prof)
            iaer = aux%iaertyp(i,lay,prof)
            IF (do_dom_chan) THEN
              thislegcoef(:) = 0._jprb
              thislegcoef_tl(:) = 0._jprb
            ENDIF

            ! Subroutine call was much slower than inlining
!             CALL aer_interp_relhum_tl(opts, chan, dom_nstr, iaer, thermal(j), solar(j), &
!                                       coef_scatt_ir, optp, aux%relhum(lay,prof), aux_tl%relhum(lay,prof), &
!                                       abso, sca, bpr, thislegcoef, aer_phfn, &
!                                       abso_tl, sca_tl, bpr_tl, thislegcoef_tl, aer_phfn_tl)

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

                  frach_tl = aux_tl%relhum(lay,prof) / &
                             (optp%optpaer(iaer)%fmv_aer_rh_val(k+1) - &
                              optp%optpaer(iaer)%fmv_aer_rh_val(k))
                  abso_tl  = afac * frach_tl
                  sca_tl   = sfac * frach_tl

                  IF (do_chou_scaling_chan) THEN
                    gfac  = (optp%optpaer(iaer)%bpr(chan,k+1) - optp%optpaer(iaer)%bpr(chan,k))
                    bpr   = optp%optpaer(iaer)%bpr(chan,k) + gfac * frach
                    bpr_tl = gfac * frach_tl
                  ENDIF

                  IF (do_dom_chan) THEN
                    nmom = MIN(MAX(optp%optpaer(iaer)%nmom(chan,k), optp%optpaer(iaer)%nmom(chan,k+1)), dom_nstr)
                    pfac1(0:nmom) = (optp%optpaer(iaer)%legcoef(1:nmom+1,chan,k+1) - &
                                     optp%optpaer(iaer)%legcoef(1:nmom+1,chan,k))
                    thislegcoef(0:nmom) = optp%optpaer(iaer)%legcoef(1:nmom+1,chan,k) + pfac1(0:nmom) * frach
                    thislegcoef_tl(0:nmom) = pfac1(0:nmom) * frach_tl
                  ENDIF

                  IF (solar(j)) THEN
                    phchan = coef_scatt_ir%aer_pha_index(chan)
                    pfac2(:) = (optp%optpaer(iaer)%pha(:,phchan,k+1) - &
                                optp%optpaer(iaer)%pha(:,phchan,k))
                    aer_phfn(:) = optp%optpaer(iaer)%pha(:,phchan,k) + pfac2(:) * frach
                    aer_phfn_tl(:) = pfac2(:) * frach_tl
                  ENDIF

                  EXIT
                ENDIF
              ENDDO
            ELSE
              ! Particle doesn't change with rel. hum.
              abso = optp%optpaer(iaer)%abs(chan,1)
              sca  = optp%optpaer(iaer)%sca(chan,1)

              abso_tl = 0._jprb
              sca_tl  = 0._jprb

              IF (do_chou_scaling_chan) THEN
                bpr = optp%optpaer(iaer)%bpr(chan,1)
                bpr_tl = 0._jprb
              ENDIF

              IF (do_dom_chan) THEN
                nmom = MIN(optp%optpaer(iaer)%nmom(chan,1), dom_nstr)
                thislegcoef(0:nmom) = optp%optpaer(iaer)%legcoef(1:nmom+1,chan,1)
                thislegcoef_tl(0:nmom) = 0._jprb
              ENDIF

              IF (solar(j)) THEN
                phchan = coef_scatt_ir%aer_pha_index(chan)
                aer_phfn(:) = optp%optpaer(iaer)%pha(:,phchan,1)
                aer_phfn_tl(:) = 0._jprb
              ENDIF
            ENDIF


            !------------------------------------------------------------------
            ! Accumulate total aerosol optical parameters (all particles)
            !------------------------------------------------------------------
            ! For pre-defined particle types OD calculated as (aerosol amount in layer) *
            !   (aerosol ext coeff for given layer RH) * (layer thickness)
            ! OD is accumulated for each aerosol type - arrays are zeroed above.
            transmission_scatt_ir_tl%OPDPAAER(lay,j) = transmission_scatt_ir_tl%OPDPAAER(lay,j) + &
              profiles_int_tl(prof)%aerosols(iaer,lay) * abso * raytracing%ltick(lay,prof) + &
              profiles_int(prof)%aerosols(iaer,lay) * abso_tl * raytracing%ltick(lay,prof) + &
              profiles_int(prof)%aerosols(iaer,lay) * abso * raytracing_tl%ltick(lay,prof)

            transmission_scatt_ir_tl%OPDPSAER(lay,j) = transmission_scatt_ir_tl%OPDPSAER(lay,j) + &
              profiles_int_tl(prof)%aerosols(iaer,lay) * sca * raytracing%ltick(lay,prof) + &
              profiles_int(prof)%aerosols(iaer,lay) * sca_tl * raytracing%ltick(lay,prof) + &
              profiles_int(prof)%aerosols(iaer,lay) * sca * raytracing_tl%ltick(lay,prof)

            IF (do_chou_scaling_chan) THEN
              transmission_scatt_ir_tl%GPARAER(lay,j) = transmission_scatt_ir_tl%GPARAER(lay,j) + &
                profiles_int_tl(prof)%aerosols(iaer,lay) * sca * bpr * raytracing%ltick(lay,prof) + &
                profiles_int(prof)%aerosols(iaer,lay) * sca_tl * bpr * raytracing%ltick(lay,prof) + &
                profiles_int(prof)%aerosols(iaer,lay) * sca * bpr_tl * raytracing%ltick(lay,prof) + &
                profiles_int(prof)%aerosols(iaer,lay) * sca * bpr * raytracing_tl%ltick(lay,prof)
            ENDIF

            IF (do_dom_chan) THEN
              sumsca = sumsca + profiles_int(prof)%aerosols(iaer,lay) * sca
              sumsca_tl = sumsca_tl + profiles_int_tl(prof)%aerosols(iaer,lay) * sca + &
                                          profiles_int(prof)%aerosols(iaer,lay) * sca_tl
              legcoef(:) = legcoef(:) + thislegcoef(:) * profiles_int(prof)%aerosols(iaer,lay) * sca
              legcoef_tl(:) = legcoef_tl(:) + &
                thislegcoef_tl(:) * profiles_int(prof)%aerosols(iaer,lay) * sca + &
                thislegcoef(:) * profiles_int_tl(prof)%aerosols(iaer,lay) * sca + &
                thislegcoef(:) * profiles_int(prof)%aerosols(iaer,lay) * sca_tl
            ENDIF

            IF (solar(j)) THEN
              musat =  1._jprb / raytracing%pathsat(lay,prof)
              musat_tl = -raytracing_tl%pathsat(lay,prof) * musat**2
              musun = -1._jprb / raytracing%pathsun(lay,prof)
              musun_tl = raytracing_tl%pathsun(lay,prof) * musun**2
              zminphadiff = coef_scatt_ir%aer_phfn_int%zminphadiff / deg2rad

              CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, 180.0_jprb - relazi, zminphadiff, &
                                   aer_phfn, coef_scatt_ir%aer_phfn_int%cosphangle, &
                                   coef_scatt_ir%aer_phfn_int%iphangle, phasint_tl, aer_phfn_tl)

              transmission_scatt_ir_tl%AZPHAERUP(lay,j) = transmission_scatt_ir_tl%AZPHAERUP(lay,j) + &
                                                          profiles_int_tl(prof)%aerosols(iaer,lay) * &
                                                          transmission_scatt_ir%PHASINTUPAER(i,lay,j) * &
                                                          sca * raytracing%ltick(lay,prof) + &
                                                          profiles_int(prof)%aerosols(iaer,lay) * &
                                                          phasint_tl * sca * raytracing%ltick(lay,prof) + &
                                                          profiles_int(prof)%aerosols(iaer,lay) * &
                                                          transmission_scatt_ir%PHASINTUPAER(i,lay,j) * &
                                                          sca_tl * raytracing%ltick(lay,prof) + &
                                                          profiles_int(prof)%aerosols(iaer,lay) * &
                                                          transmission_scatt_ir%PHASINTUPAER(i,lay,j) * &
                                                          sca * raytracing_tl%ltick(lay,prof)

              IF (do_single_scatt_chan) THEN
                musat = -musat
                musat_tl = -musat_tl

                CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, relazi, zminphadiff, &
                                   aer_phfn, coef_scatt_ir%aer_phfn_int%cosphangle, &
                                   coef_scatt_ir%aer_phfn_int%iphangle, phasint_tl, aer_phfn_tl)

                transmission_scatt_ir_tl%AZPHAERDO(lay,j) = transmission_scatt_ir_tl%AZPHAERDO(lay,j) + &
                                                            profiles_int_tl(prof)%aerosols(iaer,lay) * &
                                                            transmission_scatt_ir%PHASINTDOAER(i,lay,j) * &
                                                            sca * raytracing%ltick(lay,prof) + &
                                                            profiles_int(prof)%aerosols(iaer,lay) * &
                                                            phasint_tl * sca * raytracing%ltick(lay,prof) + &
                                                            profiles_int(prof)%aerosols(iaer,lay) * &
                                                            transmission_scatt_ir%PHASINTDOAER(i,lay,j) * &
                                                            sca_tl * raytracing%ltick(lay,prof) + &
                                                            profiles_int(prof)%aerosols(iaer,lay) * &
                                                            transmission_scatt_ir%PHASINTDOAER(i,lay,j) * &
                                                            sca * raytracing_tl%ltick(lay,prof)
              ENDIF
            ENDIF
          ENDDO ! aer types

          !------------------------------------------------------------------
          ! Calculate final phase function Leg. coefs for all aerosol types
          !------------------------------------------------------------------
          IF (do_dom_chan) THEN
            IF (sumsca /= 0._jprb) THEN
              transmission_scatt_ir_tl%scaaer(lay,j) = sumsca_tl
              transmission_scatt_ir_dyn_tl%phasefn(j)%legcoef(:,0,lay) = &
                legcoef_tl(:) / sumsca - sumsca_tl * legcoef(:) / sumsca ** 2_jpim
            ENDIF
          ENDIF
        ENDIF ! user_aer_opt_param or scaer coef file

        !------------------------------------------------------------------------
        ! Calculate total aerosol optical depths
        !------------------------------------------------------------------------
        IF (thermal(j)) THEN
          IF (do_chou_scaling_chan) THEN
            IF (transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir_tl%GPARAERLA(lay,j) =      &
                transmission_scatt_ir_tl%GPARAER(lay,j) / transmission_scatt_ir%OPDPSAER(lay,j) - &
                transmission_scatt_ir%GPARAER(lay,j) * transmission_scatt_ir_tl%OPDPSAER(lay,j) / &
                transmission_scatt_ir%OPDPSAER(lay,j) ** 2_jpim
            ENDIF
            ! Chou-scaled optical depth for thermal channels
            transmission_scatt_ir_tl%OPDPAERLA(lay,j) = transmission_scatt_ir_tl%OPDPAAER(lay,j) + &
              transmission_scatt_ir_tl%OPDPSAER(lay,j) * transmission_scatt_ir%GPARAERLA(lay,j) + &
              transmission_scatt_ir%OPDPSAER(lay,j) * transmission_scatt_ir_tl%GPARAERLA(lay,j)
          ELSE
            ! Full optical depth for thermal channels
            transmission_scatt_ir_tl%OPDPAERLA(lay,j) = transmission_scatt_ir_tl%OPDPAAER(lay,j) + &
                transmission_scatt_ir_tl%OPDPSAER(lay,j)
          ENDIF
        ENDIF

        IF (solar(j)) THEN
          IF (transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
            transmission_scatt_ir_tl%AZPHACUP(0,lay,j) = &
              transmission_scatt_ir_tl%AZPHAERUP(lay,j) / transmission_scatt_ir%OPDPSAER(lay,j) - &
              transmission_scatt_ir_tl%OPDPSAER(lay,j) * &
              transmission_scatt_ir%AZPHAERUP(lay,j) / transmission_scatt_ir%OPDPSAER(lay,j)**2
          ENDIF
          IF (do_single_scatt_chan) THEN
            IF (transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir_tl%AZPHACDO(0,lay,j) = &
                transmission_scatt_ir_tl%AZPHAERDO(lay,j) / transmission_scatt_ir%OPDPSAER(lay,j) - &
                transmission_scatt_ir_tl%OPDPSAER(lay,j) * &
                transmission_scatt_ir%AZPHAERDO(lay,j) / transmission_scatt_ir%OPDPSAER(lay,j)**2
            ENDIF
          ENDIF

          ! Full optical depth for solar channels
          transmission_scatt_ir_tl%OPDPAERLASUN(lay,j) = transmission_scatt_ir_tl%OPDPAAER(lay,j) + &
            transmission_scatt_ir_tl%OPDPSAER(lay,j)
        ENDIF
      ENDDO ! layers
    ENDDO ! chanprof
  ENDIF ! opts%rt_ir%addaerosl


  !----------------------------------------------------------------------------
  ! CALCULATE OPTICAL DEPTHS OF CLOUDS
  !----------------------------------------------------------------------------
  IF (opts%rt_ir%addclouds) THEN
    transmission_scatt_ir_tl%OPDPACLD = 0._jprb
    transmission_scatt_ir_tl%OPDPSCLD = 0._jprb

    IF (do_chou_scaling) THEN
      transmission_scatt_ir_tl%GPARCLD = 0._jprb
      transmission_scatt_ir_tl%GPARCLDLA = 0._jprb
    ENDIF

    IF (do_solar) THEN
      transmission_scatt_ir_tl%AZPHCLDUP = 0._jprb
      transmission_scatt_ir_tl%AZPHCLDUPLA = 0._jprb
    ENDIF

    IF (do_single_scatt) THEN
      transmission_scatt_ir_tl%AZPHCLDDO = 0._jprb
      transmission_scatt_ir_tl%AZPHCLDDOLA = 0._jprb
    ENDIF

    DO j = 1, nchanprof
      chan = chanprof(j)%chan
      prof = chanprof(j)%prof
      ice_scheme  = profiles(prof)%ice_scheme
      relazi = profiles(prof)%azangle - profiles(prof)%sunazangle

      do_dom_chan = (solar(j) .AND. opts%rt_ir%vis_scatt_model == vis_scatt_dom) .OR. &
                    (thermal(j) .AND. opts%rt_ir%ir_scatt_model == ir_scatt_dom)
      do_chou_scaling_chan = thermal(j) .AND. opts%rt_ir%ir_scatt_model == ir_scatt_chou
      do_single_scatt_chan = solar(j) .AND. opts%rt_ir%vis_scatt_model == vis_scatt_single

      DO lay = 1, nlayers

        IF (opts%rt_ir%user_cld_opt_param) THEN
          transmission_scatt_ir_tl%OPDPACLD(lay,j) = cld_opt_param%abs(lay,j) * &
                                                     raytracing_tl%ltick(lay,prof)
          transmission_scatt_ir_tl%OPDPSCLD(lay,j) = cld_opt_param%sca(lay,j) * &
                                                     raytracing_tl%ltick(lay,prof)
          IF (do_chou_scaling_chan) THEN
            transmission_scatt_ir_tl%GPARCLD(lay,j) = cld_opt_param%bpr(lay,j) * &
                                                      cld_opt_param%sca(lay,j) * &
                                                      raytracing_tl%ltick(lay,prof)
          ENDIF

          IF (do_dom_chan) THEN
            transmission_scatt_ir_tl%scacld(lay,j) = 0._jprb
            transmission_scatt_ir_dyn_tl%phasefn(j)%legcoef(:,1,lay) = 0._jprb
          ENDIF

          IF (solar(j)) THEN
            musat =  1._jprb / raytracing%pathsat(lay,prof)
            musat_tl = -raytracing_tl%pathsat(lay,prof) * musat**2
            musun = -1._jprb / raytracing%pathsun(lay,prof)
            musun_tl = raytracing_tl%pathsun(lay,prof) * musun**2
            zminphadiff = cld_opt_param%phasefn_int%zminphadiff / deg2rad

            CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, 180.0_jprb - relazi, zminphadiff, &
                                 cld_opt_param%pha(:,lay,j), cld_opt_param%phasefn_int%cosphangle, &
                                 cld_opt_param%phasefn_int%iphangle, phasint_tl)

            transmission_scatt_ir_tl%AZPHCLDUP(lay,j) = transmission_scatt_ir_tl%AZPHCLDUP(lay,j) + &
                                                        phasint_tl * transmission_scatt_ir%OPDPSCLD(lay,j) + &
                                                        transmission_scatt_ir%PHASINTUPCLD(1,lay,j) * &
                                                        transmission_scatt_ir_tl%OPDPSCLD(lay,j)

            IF (do_single_scatt_chan) THEN
              musat = -musat
              musat_tl = -musat_tl

              CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, relazi, zminphadiff, &
                                   cld_opt_param%pha(:,lay,j), cld_opt_param%phasefn_int%cosphangle,  &
                                   cld_opt_param%phasefn_int%iphangle, phasint_tl)

              transmission_scatt_ir_tl%AZPHCLDDO(lay,j) = transmission_scatt_ir_tl%AZPHCLDDO(lay,j) + &
                                                          phasint_tl * transmission_scatt_ir%OPDPSCLD(lay,j) + &
                                                          transmission_scatt_ir%PHASINTDOCLD(1,lay,j) * &
                                                          transmission_scatt_ir_tl%OPDPSCLD(lay,j)
            ENDIF
          ENDIF
        ELSE

          IF (do_dom_chan) THEN
            sumsca = 0._jprb
            sumsca_tl = 0._jprb
            legcoef = 0._jprb
            legcoef_tl = 0._jprb
          ENDIF

          DO i = 1, ncldtyp
            IF (ircld%cldtyp(i,lay,prof) /= 0) THEN
              icld = ircld%cldtyp(i,lay,prof)

              IF (icld <= 5_jpim) THEN
                !--------------------------------------------------------------
                ! Water clouds - use stored optical parameters
                !--------------------------------------------------------------
                transmission_scatt_ir_tl%OPDPACLD(lay,j) = &
                  transmission_scatt_ir_tl%OPDPACLD(lay,j) + &
                  coef_scatt_ir%confac(icld) * optp%optpwcl(icld)%abs(chan,1) * &
                  (profiles_int_tl(prof)%cloud(icld,lay) * raytracing%ltick(lay,prof) + &
                   profiles_int(prof)%cloud(icld,lay) * raytracing_tl%ltick(lay,prof))
                transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j) = &
                  coef_scatt_ir%confac(icld) * optp%optpwcl(icld)%sca(chan,1) * &
                  (profiles_int_tl(prof)%cloud(icld,lay) * raytracing%ltick(lay,prof) + &
                   profiles_int(prof)%cloud(icld,lay) * raytracing_tl%ltick(lay,prof))
                transmission_scatt_ir_tl%OPDPSCLD(lay,j) = &
                  transmission_scatt_ir_tl%OPDPSCLD(lay,j) + transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)

                IF (do_chou_scaling_chan) THEN
                  transmission_scatt_ir_tl%GPARCLS(icld,lay,j) = 0._jprb !optp%optpwcl(icld)%bpr(chan,1)
                  transmission_scatt_ir_tl%GPARCLD(lay,j) = transmission_scatt_ir_tl%GPARCLD(lay,j) + &
                    transmission_scatt_ir%GPARCLS(icld,lay,j) * transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)
                ENDIF

                IF (do_dom_chan) THEN
                  sca = optp%optpwcl(icld)%sca(chan,1) * &
                          profiles_int(prof)%cloud(icld,lay) * coef_scatt_ir%confac(icld)
                  sca_tl = optp%optpwcl(icld)%sca(chan,1) * &
                             profiles_int_tl(prof)%cloud(icld,lay) * coef_scatt_ir%confac(icld)
                  sumsca = sumsca + sca
                  sumsca_tl = sumsca_tl + sca_tl
                  nmom = MIN(optp%optpwcl(icld)%nmom(chan,1), dom_nstr)
                  legcoef(0:nmom) = legcoef(0:nmom) + optp%optpwcl(icld)%legcoef(1:nmom+1,chan,1) * sca
                  legcoef_tl(0:nmom) = legcoef_tl(0:nmom) + optp%optpwcl(icld)%legcoef(1:nmom+1,chan,1) * sca_tl
                ENDIF

                IF (solar(j)) THEN
                  musat =  1._jprb / raytracing%pathsat(lay,prof)
                  musat_tl = -raytracing_tl%pathsat(lay,prof) * musat**2
                  musun = -1._jprb / raytracing%pathsun(lay,prof)
                  musun_tl = raytracing_tl%pathsun(lay,prof) * musun**2
                  zminphadiff = coef_scatt_ir%wcl_phfn_int%zminphadiff / deg2rad

                  phchan = coef_scatt_ir%wcl_pha_index(chan)
                  CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, 180.0_jprb - relazi, zminphadiff, &
                                       optp%optpwcl(icld)%pha(:,phchan,1), coef_scatt_ir%wcl_phfn_int%cosphangle, &
                                       coef_scatt_ir%wcl_phfn_int%iphangle, phasint_tl)

                  transmission_scatt_ir_tl%AZPHCLDUP(lay,j) = transmission_scatt_ir_tl%AZPHCLDUP(lay,j) + &
                                                              phasint_tl * transmission_scatt_ir%OPDPSCLS(icld,lay,j) + &
                                                              transmission_scatt_ir%PHASINTUPCLD(i,lay,j) * &
                                                              transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)

                  IF (do_single_scatt_chan) THEN
                    musat = -musat
                    musat_tl = -musat_tl

                    CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, relazi, zminphadiff, &
                                       optp%optpwcl(icld)%pha(:,phchan,1), coef_scatt_ir%wcl_phfn_int%cosphangle, &
                                       coef_scatt_ir%wcl_phfn_int%iphangle, phasint_tl)

                    transmission_scatt_ir_tl%AZPHCLDDO(lay,j) = transmission_scatt_ir_tl%AZPHCLDDO(lay,j) + &
                                                                phasint_tl * transmission_scatt_ir%OPDPSCLS(icld,lay,j) + &
                                                                transmission_scatt_ir%PHASINTDOCLD(i,lay,j) * &
                                                                transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)
                  ENDIF
                ENDIF
              ELSE
                !--------------------------------------------------------------
                ! Ice clouds
                !--------------------------------------------------------------
                IF (ice_scheme == 1_jpim) THEN
                  !--------------------------------------------------------------
                  ! Optical parameters from SSEC database
                  !--------------------------------------------------------------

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
                    dgfrac_tl = aux_tl%dg(lay,prof) / &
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
                    dgfrac_tl = 0._jprb
                  ENDIF

                  transmission_scatt_ir_tl%OPDPACLD(lay,j) = &
                    transmission_scatt_ir_tl%OPDPACLD(lay,j) + &
                    (profiles_int_tl(prof)%cloud(icld,lay) * raytracing%ltick(lay,prof) + &
                     profiles_int(prof)%cloud(icld,lay) * raytracing_tl%ltick(lay,prof)) * &
                    (optp%optpicl%abs(k1,chan) + dgfrac * &
                    (optp%optpicl%abs(k2,chan) - optp%optpicl%abs(k1,chan))) + &
                    profiles_int(prof)%cloud(icld,lay) * raytracing%ltick(lay,prof) * &
                    dgfrac_tl * (optp%optpicl%abs(k2,chan) - optp%optpicl%abs(k1,chan))

                  sca = (optp%optpicl%sca(k1,chan) + dgfrac * &
                    (optp%optpicl%sca(k2,chan) - optp%optpicl%sca(k1,chan))) * profiles_int(prof)%cloud(icld,lay)
                  sca_tl = &
                    dgfrac_tl * (optp%optpicl%sca(k2,chan) - optp%optpicl%sca(k1,chan)) * &
                    profiles_int(prof)%cloud(icld,lay) + &
                    (optp%optpicl%sca(k1,chan) + dgfrac * &
                    (optp%optpicl%sca(k2,chan) - optp%optpicl%sca(k1,chan))) * &
                    profiles_int_tl(prof)%cloud(icld,lay)
                  transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j) = &
                    sca_tl * raytracing%ltick(lay,prof) + &
                    sca * raytracing_tl%ltick(lay,prof)
                  transmission_scatt_ir_tl%OPDPSCLD(lay,j) = &
                    transmission_scatt_ir_tl%OPDPSCLD(lay,j) + transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)

                  IF (do_chou_scaling_chan) THEN
                    transmission_scatt_ir_tl%GPARCLS(icld,lay,j) = &
                      dgfrac_tl * (optp%optpicl%bpr(k2,chan) - optp%optpicl%bpr(k1,chan))
                    transmission_scatt_ir_tl%GPARCLD(lay,j) = transmission_scatt_ir_tl%GPARCLD(lay,j) + &
                      transmission_scatt_ir_tl%GPARCLS(icld,lay,j) * transmission_scatt_ir%OPDPSCLS(icld,lay,j) + &
                      transmission_scatt_ir%GPARCLS(icld,lay,j) * transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)
                  ENDIF

                  IF (do_dom_chan) THEN
                    thislegcoef(:) = 0._jprb
                    sumsca = sumsca + sca
                    sumsca_tl = sumsca_tl + sca_tl
                    nmom = MIN(optp%optpicl%nmom(1,chan), dom_nstr)
                    thislegcoef(0:nmom) = &
                      optp%optpicl%legcoef(1:nmom+1,k1,chan) + dgfrac * &
                      (optp%optpicl%legcoef(1:nmom+1,k2,chan) - optp%optpicl%legcoef(1:nmom+1,k1,chan))
                    thislegcoef_tl(0:nmom) = &
                      dgfrac_tl * (optp%optpicl%legcoef(1:nmom+1,k2,chan) - optp%optpicl%legcoef(1:nmom+1,k1,chan))

                    legcoef(:) = legcoef(:) + thislegcoef(:) * sca
                    legcoef_tl(:) = legcoef_tl(:) + thislegcoef_tl(:) * sca + thislegcoef(:) * sca_tl
                  ENDIF

                  IF (solar(j)) THEN
                    musat =  1._jprb / raytracing%pathsat(lay,prof)
                    musat_tl = -raytracing_tl%pathsat(lay,prof) * musat**2
                    musun = -1._jprb / raytracing%pathsun(lay,prof)
                    musun_tl = raytracing_tl%pathsun(lay,prof) * musun**2
                    zminphadiff = coef_scatt_ir%icl_phfn_int%zminphadiff / deg2rad

                    phchan = coef_scatt_ir%icl_pha_index(chan)
                    icl_phfn(:) = &
                      optp%optpicl%pha(:,k1,phchan) + dgfrac * &
                      (optp%optpicl%pha(:,k2,phchan) - optp%optpicl%pha(:,k1,phchan))
                    icl_phfn_tl(:) = &
                      dgfrac_tl * (optp%optpicl%pha(:,k2,phchan) - optp%optpicl%pha(:,k1,phchan))

                    CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, 180.0_jprb - relazi, zminphadiff, &
                                         icl_phfn, coef_scatt_ir%icl_phfn_int%cosphangle, &
                                         coef_scatt_ir%icl_phfn_int%iphangle, phasint_tl, icl_phfn_tl)

                    transmission_scatt_ir_tl%AZPHCLDUP(lay,j) = transmission_scatt_ir_tl%AZPHCLDUP(lay,j) + &
                                                                phasint_tl * transmission_scatt_ir%OPDPSCLS(icld,lay,j) + &
                                                                transmission_scatt_ir%PHASINTUPCLD(i,lay,j) * &
                                                                transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)

                    IF (do_single_scatt_chan) THEN
                      musat = -musat
                      musat_tl = -musat_tl

                      CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, relazi, zminphadiff, &
                                           icl_phfn, coef_scatt_ir%icl_phfn_int%cosphangle, &
                                           coef_scatt_ir%icl_phfn_int%iphangle, phasint_tl, icl_phfn_tl)

                      transmission_scatt_ir_tl%AZPHCLDDO(lay,j) = transmission_scatt_ir_tl%AZPHCLDDO(lay,j) + &
                                                                  phasint_tl * transmission_scatt_ir%OPDPSCLS(icld,lay,j) + &
                                                                  transmission_scatt_ir%PHASINTDOCLD(i,lay,j) * &
                                                                  transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)
                    ENDIF
                  ENDIF
                ELSE
                  !--------------------------------------------------------------
                  ! Optical parameters computed using Baran scheme
                  !--------------------------------------------------------------
                  CALL rttov_baran2014_calc_optpar_tl(optp, chan, &
                        profiles(prof)%t(lay), profiles_int(prof)%cloud(icld,lay), &
                        profiles_tl(prof)%t(lay), profiles_int_tl(prof)%cloud(icld,lay), &
                        abso, sca, bpr, asym, &
                        abso_tl, sca_tl, bpr_tl, asym_tl)

                  transmission_scatt_ir_tl%OPDPACLD(lay,j) = &
                    transmission_scatt_ir_tl%OPDPACLD(lay,j) + &
                    abso_tl * raytracing%ltick(lay,prof) + abso * raytracing_tl%ltick(lay,prof)
                  transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j) = &
                    sca_tl * raytracing%ltick(lay,prof) + sca * raytracing_tl%ltick(lay,prof)
                  transmission_scatt_ir_tl%OPDPSCLD(lay,j) = &
                    transmission_scatt_ir_tl%OPDPSCLD(lay,j) + transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)

                  IF (do_chou_scaling_chan) THEN
                    transmission_scatt_ir_tl%GPARCLS(icld,lay,j) = bpr_tl
                    transmission_scatt_ir_tl%GPARCLD(lay,j) = transmission_scatt_ir_tl%GPARCLD(lay,j) + &
                      transmission_scatt_ir_tl%GPARCLS(icld,lay,j) * transmission_scatt_ir%OPDPSCLS(icld,lay,j) + &
                      transmission_scatt_ir%GPARCLS(icld,lay,j) * transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)
                  ENDIF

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
                    CALL rttov_baran_calc_phase_tl(asym, asym_tl, thisphangle(1:thisnphangle), &
                          baran_phfn(1:thisnphangle), baran_phfn_tl(1:thisnphangle))

                    ! Compute Legendre coefficients
                    IF (do_dom_chan) THEN
                      thislegcoef(:) = 0._jprb
                      sumsca = sumsca + sca
                      sumsca_tl = sumsca_tl + sca_tl
                      nmom = dom_nstr

                      CALL spline_interp_tl(thisnphangle, thiscosphangle(thisnphangle:1:-1), &
                                            baran_phfn(thisnphangle:1:-1), baran_phfn_tl(thisnphangle:1:-1), &
                                            baran_ngauss, optp%optpiclb%q, baran_phfn_interp, baran_phfn_interp_tl)

                      CALL normalise_tl(baran_ngauss, optp%optpiclb%w, baran_phfn_interp, baran_phfn_interp_tl)

                      CALL calc_legendre_coef_gauss_tl(optp%optpiclb%q, optp%optpiclb%w, &
                                                       baran_phfn_interp, baran_phfn_interp_tl, dom_nstr, dom_nstr, &
                                                       nmom, thislegcoef(:), thislegcoef_tl(:))

                      legcoef(:) = legcoef(:) + thislegcoef(:) * sca
                      legcoef_tl(:) = legcoef_tl(:) + thislegcoef_tl(:) * sca + thislegcoef(:) * sca_tl
                    ENDIF

                    ! Evaluate phase function for solar scattering
                    IF (solar(j)) THEN
                      musat =  1._jprb / raytracing%pathsat(lay,prof)
                      musat_tl = -raytracing_tl%pathsat(lay,prof) * musat**2
                      musun = -1._jprb / raytracing%pathsun(lay,prof)
                      musun_tl = raytracing_tl%pathsun(lay,prof) * musun**2
                      zminphadiff = optp%optpiclb%baran_phfn_int%zminphadiff / deg2rad

                      CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, 180.0_jprb - relazi, zminphadiff, &
                                           baran_phfn, optp%optpiclb%baran_phfn_int%cosphangle, &
                                           optp%optpiclb%baran_phfn_int%iphangle, phasint_tl, baran_phfn_tl)

                      transmission_scatt_ir_tl%AZPHCLDUP(lay,j) = transmission_scatt_ir_tl%AZPHCLDUP(lay,j) + &
                                                                  phasint_tl * transmission_scatt_ir%OPDPSCLS(icld,lay,j) + &
                                                                  transmission_scatt_ir%PHASINTUPCLD(i,lay,j) * &
                                                                  transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)

                      IF (do_single_scatt_chan) THEN
                        musat = -musat
                        CALL int_phase_fn_tl(musat, musat_tl, musun, musun_tl, relazi, zminphadiff, &
                                             baran_phfn, optp%optpiclb%baran_phfn_int%cosphangle, &
                                             optp%optpiclb%baran_phfn_int%iphangle, phasint_tl, baran_phfn_tl)

                        transmission_scatt_ir_tl%AZPHCLDDO(lay,j) = transmission_scatt_ir_tl%AZPHCLDDO(lay,j) + &
                                                                    phasint_tl * transmission_scatt_ir%OPDPSCLS(icld,lay,j) + &
                                                                    transmission_scatt_ir%PHASINTDOCLD(i,lay,j) * &
                                                                    transmission_scatt_ir_tl%OPDPSCLS(icld,lay,j)
                      ENDIF
                    ENDIF
                  ENDIF

                ENDIF ! ice_scheme
              ENDIF ! water or ice
            ENDIF ! cloud type present in layer
          ENDDO ! cloud types

          !------------------------------------------------------------------
          ! Calculate final phase function Leg. coefs for all cloud types
          !------------------------------------------------------------------
          IF (do_dom_chan) THEN
            IF (sumsca /= 0._jprb) THEN
              transmission_scatt_ir_tl%scacld(lay,j) = sumsca_tl
              transmission_scatt_ir_dyn_tl%phasefn(j)%legcoef(:,1,lay) = &
                legcoef_tl(:) / sumsca - sumsca_tl * legcoef(:) / sumsca ** 2_jpim
            ENDIF
          ENDIF

        ENDIF ! user_cld_opt_param or sccld coef file

        !------------------------------------------------------------------------
        ! Calculate total cloud optical depths
        !------------------------------------------------------------------------
        IF (thermal(j)) THEN
          IF (do_chou_scaling_chan) THEN
            IF (transmission_scatt_ir%OPDPSCLD(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir_tl%GPARCLDLA(lay,j) = &
                  transmission_scatt_ir_tl%GPARCLD(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j) - &
                  transmission_scatt_ir%GPARCLD(lay,j) * transmission_scatt_ir_tl%OPDPSCLD(lay,j) / &
                  transmission_scatt_ir%OPDPSCLD(lay,j) ** 2_jpim
            ENDIF

            ! Chou-scaled optical depth for thermal channels
            transmission_scatt_ir_tl%OPDPCLDLA(lay,j) = transmission_scatt_ir_tl%OPDPACLD(lay,j) + &
                transmission_scatt_ir_tl%GPARCLDLA(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j) + &
                transmission_scatt_ir%GPARCLDLA(lay,j) * transmission_scatt_ir_tl%OPDPSCLD(lay,j)
          ELSE
            ! Full optical depth for thermal channels
            transmission_scatt_ir_tl%OPDPCLDLA(lay,j) = transmission_scatt_ir_tl%OPDPACLD(lay,j) + &
                transmission_scatt_ir_tl%OPDPSCLD(lay,j)
          ENDIF
        ENDIF

        IF (solar(j)) THEN
          IF (transmission_scatt_ir%OPDPSCLD(lay,j) /= 0._jprb) THEN
            transmission_scatt_ir_tl%AZPHCLDUPLA(lay,j) = &
              transmission_scatt_ir_tl%AZPHCLDUP(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j) - &
              transmission_scatt_ir_tl%OPDPSCLD(lay,j) * &
              transmission_scatt_ir%AZPHCLDUP(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j)**2
          ENDIF
          IF (do_single_scatt_chan) THEN
            IF (transmission_scatt_ir%OPDPSCLD(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir_tl%AZPHCLDDOLA(lay,j) = &
                transmission_scatt_ir_tl%AZPHCLDDO(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j) - &
                transmission_scatt_ir_tl%OPDPSCLD(lay,j) * &
                transmission_scatt_ir%AZPHCLDDO(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j)**2
            ENDIF
          ENDIF

          ! Full optical depth for solar channels
          transmission_scatt_ir_tl%OPDPCLDLASUN(lay,j) = transmission_scatt_ir_tl%OPDPACLD(lay,j) + &
              transmission_scatt_ir_tl%OPDPSCLD(lay,j)
        ENDIF
      ENDDO ! layers
    ENDDO ! channels
  ENDIF ! addclouds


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

    ! For layer-specific quantities store just the non-cloudy and cloudy values
    ! When used later the code looks up the appropriate value for each cloud stream

    ! Determine layer total aerosol/cloud optical depths
    IF (thermal(j)) THEN
      DO lay = 1, nlayers
        IF (opts%rt_ir%addaerosl) THEN
          transmission_scatt_ir_tl%OPDPACL(0,lay,j) = coef%ff_gam(chan) * &
            (transmission_scatt_ir_tl%OPDPAERLA(lay,j) * raytracing%pathsat(lay,prof) + &
             transmission_scatt_ir%OPDPAERLA(lay,j) * raytracing_tl%pathsat(lay,prof))
        ENDIF
        IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir_tl%OPDPACL(1,lay,j) = &
            transmission_scatt_ir_tl%OPDPACL(0,lay,j) + coef%ff_gam(chan) * &
            (transmission_scatt_ir_tl%OPDPCLDLA(lay,j) * raytracing%pathsat(lay,prof) + &
             transmission_scatt_ir%OPDPCLDLA(lay,j) * raytracing_tl%pathsat(lay,prof))
        ENDIF
      ENDDO
    ENDIF
    IF (solar(j)) THEN
      DO lay = 1, nlayers
        IF (opts%rt_ir%addaerosl) THEN
          transmission_scatt_ir_tl%OPDPACLSUN(0,lay,j) = coef%ff_gam(chan) * &
            (transmission_scatt_ir_tl%OPDPAERLASUN(lay,j) * raytracing%patheff(lay,prof) + &
             transmission_scatt_ir%OPDPAERLASUN(lay,j) * raytracing_tl%patheff(lay,prof))
        ENDIF
        IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir_tl%OPDPACLSUN(1,lay,j) = &
            transmission_scatt_ir_tl%OPDPACLSUN(0,lay,j) + coef%ff_gam(chan) * &
            (transmission_scatt_ir_tl%OPDPCLDLASUN(lay,j) * raytracing%patheff(lay,prof) + &
             transmission_scatt_ir%OPDPCLDLASUN(lay,j) * raytracing_tl%patheff(lay,prof))
        ENDIF
      ENDDO
    ENDIF

    IF (do_dom_chan .OR. do_single_scatt_chan) THEN
      DO lay = 1, nlayers

        ! Determine final layer *nadir* absorption and scattering optical depths
        transmission_scatt_ir_tl%OPDPABS(0,lay,j) = coef%ff_gam(chan) * &
                                                    transmission_scatt_ir_tl%OPDPAAER(lay,j)
        transmission_scatt_ir_tl%OPDPSCA(0,lay,j) = coef%ff_gam(chan) * &
                                                    transmission_scatt_ir_tl%OPDPSAER(lay,j)
        IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir_tl%OPDPABS(1,lay,j) = coef%ff_gam(chan) * &
            (transmission_scatt_ir_tl%OPDPAAER(lay,j) + transmission_scatt_ir_tl%OPDPACLD(lay,j))
          transmission_scatt_ir_tl%OPDPSCA(1,lay,j) = coef%ff_gam(chan) * &
            (transmission_scatt_ir_tl%OPDPSAER(lay,j) + transmission_scatt_ir_tl%OPDPSCLD(lay,j))
        ENDIF

        IF (do_dom_chan) THEN
          ! Determine combined phase functions for aer+cld case
          IF (opts%rt_ir%addaerosl .AND. opts%rt_ir%addclouds) THEN
            IF (transmission_scatt_ir%scaaer(lay,j) +       &
                transmission_scatt_ir%scacld(lay,j) > 0._jprb) THEN

              ! NB In the direct model transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,1,lay) initially contains
              !    just the cloud phase fn. If aerosols are also present then it is overwritten
              !    with the combined phase function. We need to be careful about this in the TL/AD/K.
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

              transmission_scatt_ir_dyn_tl%phasefn(j)%legcoef(:,1,lay) =      &
                  (transmission_scatt_ir_dyn_tl%phasefn(j)%legcoef(:,0,lay) * &
                   transmission_scatt_ir%scaaer(lay,j) +                      &
                   transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,0,lay) *    &
                   transmission_scatt_ir_tl%scaaer(lay,j) +                   &
                   transmission_scatt_ir_dyn_tl%phasefn(j)%legcoef(:,1,lay) * &
                   transmission_scatt_ir%scacld(lay,j) +                      &
                   legcoefcld(:) *                                            &
                   transmission_scatt_ir_tl%scacld(lay,j) -                   &
                   transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,1,lay) *    & ! Re-use direct calculation
                   (transmission_scatt_ir_tl%scaaer(lay,j) +                  &
                    transmission_scatt_ir_tl%scacld(lay,j))) /                &
                  (transmission_scatt_ir%scaaer(lay,j) +                      &
                   transmission_scatt_ir%scacld(lay,j))
            ENDIF
          ENDIF
        ENDIF

        IF (solar(j)) THEN
          IF (opts%rt_ir%addclouds) THEN
            IF (transmission_scatt_ir%OPDPSCLD(lay,j) + transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
              tmpval = 1._jprb / (transmission_scatt_ir%OPDPSCLD(lay,j) + transmission_scatt_ir%OPDPSAER(lay,j))

              transmission_scatt_ir_tl%AZPHACUP(1,lay,j) = &
                (transmission_scatt_ir_tl%AZPHACUP(0,lay,j) * transmission_scatt_ir%OPDPSAER(lay,j) + &
                 transmission_scatt_ir%AZPHACUP(0,lay,j) * transmission_scatt_ir_tl%OPDPSAER(lay,j) + &
                 transmission_scatt_ir_tl%AZPHCLDUPLA(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j) + &
                 transmission_scatt_ir%AZPHCLDUPLA(lay,j) * transmission_scatt_ir_tl%OPDPSCLD(lay,j)) * tmpval - &
                (transmission_scatt_ir_tl%OPDPSCLD(lay,j) + transmission_scatt_ir_tl%OPDPSAER(lay,j)) * &
                (transmission_scatt_ir%AZPHACUP(0,lay,j) * transmission_scatt_ir%OPDPSAER(lay,j) + &
                 transmission_scatt_ir%AZPHCLDUPLA(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j)) * tmpval**2

              IF (do_single_scatt_chan) &
                transmission_scatt_ir_tl%AZPHACDO(1,lay,j) = &
                  (transmission_scatt_ir_tl%AZPHACDO(0,lay,j) * transmission_scatt_ir%OPDPSAER(lay,j) + &
                   transmission_scatt_ir%AZPHACDO(0,lay,j) * transmission_scatt_ir_tl%OPDPSAER(lay,j) + &
                   transmission_scatt_ir_tl%AZPHCLDDOLA(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j) + &
                   transmission_scatt_ir%AZPHCLDDOLA(lay,j) * transmission_scatt_ir_tl%OPDPSCLD(lay,j)) * tmpval - &
                  (transmission_scatt_ir_tl%OPDPSCLD(lay,j) + transmission_scatt_ir_tl%OPDPSAER(lay,j)) * &
                  (transmission_scatt_ir%AZPHACDO(0,lay,j) * transmission_scatt_ir%OPDPSAER(lay,j) + &
                   transmission_scatt_ir%AZPHCLDDOLA(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j)) * tmpval**2
            ELSE
              transmission_scatt_ir_tl%AZPHACUP(1,lay,j) = 0._jprb
              IF (do_single_scatt_chan) &
                transmission_scatt_ir_tl%AZPHACDO(1,lay,j) = 0._jprb
            ENDIF
          ENDIF
        ENDIF

      ENDDO ! layers
    ENDIF ! do dom or do single_scatt

    DO ist = 0, ircld%nstream(prof)
      IF (thermal(j)) THEN
        opd_tl = 0._jprb
        transmission_scatt_ir_dyn_tl%OPDPAC(1,ist,j) = 0._jprb
      ENDIF
      IF (solar(j)) THEN
        opdsun_tl = 0._jprb
        transmission_scatt_ir_dyn_tl%OPDPACSUN(1,ist,j) = 0._jprb
      ENDIF
      IF (ist == 0) THEN
        IF (opts%rt_ir%addaerosl) THEN
          DO lay = 1, nlayers
            lev = lay + 1
            IF (thermal(j)) THEN
              opd_tl = opd_tl + transmission_scatt_ir_tl%OPDPACL(0,lay,j)
              transmission_scatt_ir_dyn_tl%OPDPAC(lev,ist,j) = opd_tl
            ENDIF
            IF (solar(j)) THEN
              opdsun_tl = opdsun_tl + transmission_scatt_ir_tl%OPDPACLSUN(0,lay,j)
              transmission_scatt_ir_dyn_tl%OPDPACSUN(lev,ist,j) = opdsun_tl
            ENDIF
          ENDDO ! layers
        ELSE
          IF (thermal(j)) transmission_scatt_ir_dyn_tl%OPDPAC(:,ist,j) = 0._jprb
          IF (solar(j)) transmission_scatt_ir_dyn_tl%OPDPACSUN(:,ist,j) = 0._jprb
        ENDIF
      ELSE
        DO lay = 1, nlayers
          lev = lay + 1
          isti = ircld%icldarr(ist,lay,prof) ! This is 0 or 1 for clear(+aer)/cloud(+aer)
          IF (thermal(j)) THEN
            opd_tl = opd_tl + transmission_scatt_ir_tl%OPDPACL(isti,lay,j)
            transmission_scatt_ir_dyn_tl%OPDPAC(lev,ist,j) = opd_tl
          ENDIF
          IF (solar(j)) THEN
            opdsun_tl = opdsun_tl + transmission_scatt_ir_tl%OPDPACLSUN(isti,lay,j)
            transmission_scatt_ir_dyn_tl%OPDPACSUN(lev,ist,j) = opdsun_tl
          ENDIF
        ENDDO ! layers
      ENDIF ! istream == 0
    ENDDO ! istream
  ENDDO ! channels

  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_TL', 1_jpim, ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE int_phase_fn_tl(musat, musat_tl, musun, musun_tl, relazi, zminphadiff, &
                             pha, cospha, ipha, phasint_tl, pha_tl)
    ! Interpolate phase function to scattering angle
    ! pha_tl may be omitted if the phase function is static
    REAL(KIND=jprb),           INTENT(IN)  :: musat, musat_tl, musun, musun_tl, relazi
    REAL(KIND=jprb),           INTENT(IN)  :: zminphadiff
    REAL(KIND=jprb),           INTENT(IN)  :: pha(:)
    REAL(KIND=jprb),           INTENT(IN)  :: cospha(:)
    INTEGER(KIND=jpim),        INTENT(IN)  :: ipha(:)
    REAL(KIND=jprb),           INTENT(OUT) :: phasint_tl
    REAL(KIND=jprb), OPTIONAL, INTENT(IN)  :: pha_tl(:)

    INTEGER(KIND=jpim) :: ikk, kk
    REAL(KIND=jprb)    :: ztmpx, ztmpx_tl
    REAL(KIND=jprb)    :: scattangle, scattangle_tl, deltap, deltap_tl, delta

    phasint_tl = 0._jprb

    ztmpx = SQRT((1._jprb - musat ** 2) * (1._jprb - musun ** 2))
    IF (ABS(musat) == 1._jprb .OR. ABS(musun) == 1._jprb) THEN
      ztmpx_tl = 0._jprb
    ELSE
      ztmpx_tl = - ((1._jprb - musun ** 2) * musat * musat_tl + &
                    (1._jprb - musat ** 2) * musun * musun_tl) / ztmpx
    ENDIF

    scattangle = musat * musun + ztmpx * COS(relazi * deg2rad)
    scattangle_tl = musat_tl * musun + musat * musun_tl + ztmpx_tl * COS(relazi * deg2rad)
    ikk        = MAX(1_jpim, INT(ACOS(scattangle) * zminphadiff, jpim))
    kk         = ipha(ikk) - 1_jpim
    deltap     = pha(kk + 1) - pha(kk)
    delta      = cospha(kk) - cospha(kk + 1)
    IF (PRESENT(pha_tl)) THEN
      deltap_tl   = pha_tl(kk + 1) - pha_tl(kk)
      phasint_tl  = pha_tl(kk) + deltap_tl * (cospha(kk) - scattangle) / delta - &
                                 deltap * scattangle_tl / delta
    ELSE
      phasint_tl  = - deltap * scattangle_tl / delta
    ENDIF

  END SUBROUTINE int_phase_fn_tl

END SUBROUTINE rttov_opdpscattir_tl
