! Description:
!> @file
!!   Calculate combined optical properties of aerosols and/or clouds.
!
!> @brief
!!   Calculate combined optical properties of aerosols and/or clouds.
!!
!! @details
!!   This subroutine is complicated by the fact that each scattering
!!   option requires different quantities to be calculated and where
!!   multiple particle types are present in a layer the combined optical
!!   properties of all types must be calculated.
!!
!!   Aerosols: some predefined aerosol properties vary with relative
!!     humidity and are interpolated accordingly.
!!
!!   Clouds: the predefined water cloud types are fairly straight-
!!     forward. Ice cloud properties are either taken from the
!!     sccld coefficient file and interpolated according to Deff or
!!     computed from the Baran parameterisation.
!!
!!   Phase fn Legendre coefficients are stored in the coefficient files
!!   for all channels and the explicit phase fns are stored for solar
!!   channels. For the Baran ice scheme the phase fn is computed from
!!   the asymmetry parameter via a parameterisation and the Legendre
!!   coefficients are computed from the phase fn via Gaussian quadrature.
!!
!!   For aerosols and/or clouds the user may supply optical properties
!!   explicitly: for these cases the code is much simpler as there is no
!!   need to combine optical properties for multiple particle types.
!!
!!   The output layer optical depths in opdpacl and opdpaclsun and the
!!   accumulated optical depths in opdpac and opdpacsun take the local
!!   path angle into account. These are used for Chou-scaling and solar
!!   single-scattering.
!!
!!   The output layer absorption and scattering optical depths in opdpabs
!!   and opdpsca are the *nadir* optical depths. These are used for DOM
!!   calculations and for the SSA calculation for solar single-scattering.
!!   In the latter case the local path angle is taken into account in
!!   transmit_9_solar.
!!
!!   Chou-scaling (IR only):
!!     outputs required are the total optical depth (with Chou-scaled
!!     scattering op dep) for the local path. The back-scattering parameter
!!     (bpr) is required and this is used to scale the scattering op deps.
!!
!!   Solar single-scattering (VIS/NIR only):
!!     outputs required are total optical depths for the local path, the
!!     absorption and scattering optical depths (these are computed at nadir
!!     for compatibility with DOM and the local path angle is introduced in
!!     transmit_9_solar), and the phase fn evaluated at scattering angles.
!!     Scattering optical depths are not Chou-scaled (bpr is not required).
!!     The phase fn is required, but not the phase fn Legendre expansion. The
!!     phase fn is interpolated for the upward- and downward-scattered beams.
!!
!!   DOM - IR:
!!     outputs are the nadir absorption and scattering optical depths and the
!!     first dom_nstreams Legendre coefficients for the combined phase function
!!     for all scattering particles.
!!
!!   DOM - solar:
!!     outputs are same as DOM IR, but in addition the explicit phase fn is
!!     required (as for solar single-scattering). In this case the phase fn
!!     is interpolated only for the upward-scattered beam. The total optical
!!     depths are also computed (as for visible single-scattering) as these
!!     are used for Rayleigh single-scattering calculations where relevant.
!!
!!   All layer outputs are computed for the clear (aerosol-only) and (when
!!   relevant) the cloudy(+aerosol) cases. The appropriate values are used
!!   later in each cloud column according to whether the layer is clear or
!!   cloudy in that particular column.
!!
!! @param[in]     nlayers                       number of layers in input profile
!! @param[in]     chanprof                      specifies channels and profiles to simulate
!! @param[in]     opts                          options to configure the simulations
!! @param[in]     dom_nstr                      number of DOM streams
!! @param[in,out] aux                           additional internal profile variables
!! @param[in,out] ircld                         computed cloud column data
!! @param[in]     profiles                      input atmospheric profiles and surface variables
!! @param[in]     profiles_int                  profiles in internal units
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
!! @param[in,out] transmission_scatt_ir         computed optical depths
!! @param[in,out] transmission_scatt_ir_dyn     computed optical depths per cloud column and phase functions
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
SUBROUTINE rttov_opdpscattir( &
              nlayers,                      &
              chanprof,                     &
              opts,                         &
              dom_nstr,                     &
              aux,                          &
              ircld,                        &
              profiles,                     &
              profiles_int,                 &
              aer_opt_param,                &
              cld_opt_param,                &
              do_thermal,                   &
              thermal,                      &
              do_solar,                     &
              solar,                        &
              coef,                         &
              coef_scatt_ir,                &
              optp,                         &
              raytracing,                   &
              transmission_scatt_ir,        &
              transmission_scatt_ir_dyn)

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
       spline_interp,               &
       normalise,                   &
       calc_legendre_coef_gauss
!INTF_ON
  IMPLICIT NONE
  INTEGER(KIND=jpim),                INTENT(IN)    :: nlayers
  TYPE(rttov_chanprof),              INTENT(IN)    :: chanprof(:)
  TYPE(rttov_options),               INTENT(IN)    :: opts
  INTEGER(KIND=jpim),                INTENT(IN)    :: dom_nstr
  TYPE(rttov_profile_aux),           INTENT(INOUT) :: aux
  TYPE(rttov_ircld),                 INTENT(INOUT) :: ircld
  TYPE(rttov_profile),               INTENT(IN)    :: profiles(:)
  TYPE(rttov_profile),               INTENT(IN)    :: profiles_int(SIZE(profiles))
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
  TYPE(rttov_transmission_scatt_ir), INTENT(INOUT) :: transmission_scatt_ir
  TYPE(rttov_transmission_scatt_ir), INTENT(INOUT) :: transmission_scatt_ir_dyn
!INTF_END

#include "rttov_baran2014_calc_optpar.intfb.h"
#include "rttov_baran_calc_phase.intfb.h"

  LOGICAL(KIND=jplm) :: do_dom, do_chou_scaling, do_single_scatt
  LOGICAL(KIND=jplm) :: do_dom_chan, do_chou_scaling_chan, do_single_scatt_chan
  INTEGER(KIND=jpim) :: nprofiles, nchanprof
  INTEGER(KIND=jpim) :: i, j, k, k1, k2
  INTEGER(KIND=jpim) :: prof, chan, phchan
  INTEGER(KIND=jpim) :: ice_scheme, ist, isti, iaer, icld
  INTEGER(KIND=jpim) :: lev, lay
  INTEGER(KIND=jpim) :: icount
  REAL(KIND=jprb)    :: opd, opdsun
  REAL(KIND=jprb)    :: dgfrac
  REAL(KIND=jprb)    :: abso
  REAL(KIND=jprb)    :: sca
  REAL(KIND=jprb)    :: sumsca
  REAL(KIND=jprb)    :: bpr
  REAL(KIND=jprb)    :: asym
  REAL(KIND=jprb)    :: tmpval
  REAL(KIND=jprb)    :: afac, sfac, gfac, frach
  REAL(KIND=jprb)    :: pfac1(0:dom_nstr)
  REAL(KIND=jprb)    :: pfac2(coef_scatt_ir%aer_nphangle)

  INTEGER(KIND=jpim) :: nmom
  REAL(KIND=jprb)    :: legcoef(0:dom_nstr), thislegcoef(0:dom_nstr)
  REAL(KIND=jprb)    :: aer_phfn(coef_scatt_ir%aer_nphangle)
  REAL(KIND=jprb)    :: icl_phfn(coef_scatt_ir%icl_nphangle)
  REAL(KIND=jprb)    :: zminphadiff
  REAL(KIND=jprb)    :: relazi, musat, musun, phasint
  INTEGER(KIND=jpim) :: thisnphangle
  REAL(KIND=jprb)    :: thisphangle(nphangle_hires), thiscosphangle(nphangle_hires)
  REAL(KIND=jprb)    :: baran_phfn(1:nphangle_hires)
  REAL(KIND=jprb)    :: baran_phfn_interp(baran_ngauss)

  REAL(KIND=jprb)    :: ZHOOK_HANDLE
!-----End of header------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR', 0_jpim, ZHOOK_HANDLE)
  nprofiles = SIZE(profiles)
  nchanprof = SIZE(chanprof)

  do_dom = (do_solar .AND. opts%rt_ir%vis_scatt_model == vis_scatt_dom) .OR. &
           (do_thermal .AND. opts%rt_ir%ir_scatt_model == ir_scatt_dom)
  do_chou_scaling = do_thermal .AND. opts%rt_ir%ir_scatt_model == ir_scatt_chou
  do_single_scatt = do_solar .AND. opts%rt_ir%vis_scatt_model == vis_scatt_single

  IF (do_thermal) transmission_scatt_ir%OPDPACL = 0._jprb
  IF (do_solar) transmission_scatt_ir%OPDPACLSUN = 0._jprb

  IF (do_dom) THEN
    IF (opts%rt_ir%addaerosl) transmission_scatt_ir%scaaer = 0
    IF (opts%rt_ir%addclouds) transmission_scatt_ir%scacld = 0
    DO j = 1, nchanprof
      IF (ASSOCIATED(transmission_scatt_ir_dyn%phasefn(j)%legcoef)) transmission_scatt_ir_dyn%phasefn(j)%legcoef = 0._jprb
    ENDDO
  ENDIF


  !----------------------------------------------------------------------------
  ! CALCULATE OPTICAL DEPTHS OF AEROSOLS
  !----------------------------------------------------------------------------
  transmission_scatt_ir%OPDPAAER = 0._jprb
  transmission_scatt_ir%OPDPSAER = 0._jprb

  IF (do_solar) transmission_scatt_ir%AZPHACUP = 0._jprb
  IF (do_single_scatt) transmission_scatt_ir%AZPHACDO = 0._jprb

  IF (opts%rt_ir%addaerosl) THEN

    IF (do_chou_scaling) THEN
      transmission_scatt_ir%GPARAER = 0._jprb
      transmission_scatt_ir%GPARAERLA = 0._jprb
    ENDIF

    IF (do_solar) transmission_scatt_ir%AZPHAERUP = 0._jprb
    IF (do_single_scatt) transmission_scatt_ir%AZPHAERDO = 0._jprb

    IF (.NOT. opts%rt_ir%user_aer_opt_param) THEN
      ! Work out which aerosol types are present in each layer
      DO j = 1, nprofiles
        DO lay = 1, nlayers
          icount = 0
          DO iaer = 1, coef_scatt_ir%fmv_aer_comp
            IF (profiles_int(j)%aerosols(iaer,lay) /= 0._jprb) THEN
              icount = icount + 1
              aux%iaertyp(icount,lay,j) = iaer
            ENDIF
          ENDDO
          aux%iaernum(lay,j) = icount
        ENDDO
      ENDDO
    ENDIF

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
          transmission_scatt_ir%OPDPAAER(lay,j) = aer_opt_param%abs(lay,j) * &
                                                  raytracing%ltick(lay,prof)
          transmission_scatt_ir%OPDPSAER(lay,j) = aer_opt_param%sca(lay,j) * &
                                                  raytracing%ltick(lay,prof)
          IF (do_chou_scaling_chan) THEN
            transmission_scatt_ir%GPARAER(lay,j) = aer_opt_param%sca(lay,j) * &
                                                   aer_opt_param%bpr(lay,j) * &
                                                   raytracing%ltick(lay,prof)
          ENDIF

          IF (do_dom_chan) THEN
            transmission_scatt_ir%scaaer(lay,j) = aer_opt_param%sca(lay,j)
            nmom = MIN(aer_opt_param%nmom, dom_nstr)
            transmission_scatt_ir_dyn%phasefn(j)%legcoef(0:nmom,0,lay) = aer_opt_param%legcoef(1:nmom+1,lay,j)
          ENDIF

          IF (solar(j)) THEN
            musat =  1._jprb / raytracing%pathsat(lay,prof)
            musun = -1._jprb / raytracing%pathsun(lay,prof)
            zminphadiff = aer_opt_param%phasefn_int%zminphadiff / deg2rad

            CALL int_phase_fn(musat, musun, 180.0_jprb - relazi, zminphadiff, &
                              aer_opt_param%pha(:,lay,j), aer_opt_param%phasefn_int%cosphangle, &
                              aer_opt_param%phasefn_int%iphangle, phasint)

            transmission_scatt_ir%PHASINTUPAER(1,lay,j) = phasint
            transmission_scatt_ir%AZPHAERUP(lay,j) = transmission_scatt_ir%AZPHAERUP(lay,j) + &
                                                     phasint * transmission_scatt_ir%OPDPSAER(lay,j)

            IF (do_single_scatt_chan) THEN
              musat = -musat
              CALL int_phase_fn(musat, musun, relazi, zminphadiff, &
                                aer_opt_param%pha(:,lay,j), aer_opt_param%phasefn_int%cosphangle, &
                                aer_opt_param%phasefn_int%iphangle, phasint)

              transmission_scatt_ir%PHASINTDOAER(1,lay,j) = phasint
              transmission_scatt_ir%AZPHAERDO(lay,j) = transmission_scatt_ir%AZPHAERDO(lay,j) + &
                                                       phasint * transmission_scatt_ir%OPDPSAER(lay,j)
            ENDIF
          ENDIF
        ELSE
          IF (do_dom_chan) THEN
            sumsca = 0._jprb
            legcoef(:) = 0._jprb
          ENDIF

          DO i = 1, aux%iaernum(lay,prof)
            iaer = aux%iaertyp(i,lay,prof)
            IF (do_dom_chan) thislegcoef(:) = 0._jprb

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


            !------------------------------------------------------------------
            ! Accumulate total aerosol optical parameters (all particles)
            !------------------------------------------------------------------
            ! For pre-defined particle types OD calculated as (aerosol amount in layer) *
            !   (aerosol ext coeff for given layer RH) * (layer thickness)
            ! OD is accumulated for each aerosol type - arrays are zeroed above.
            transmission_scatt_ir%OPDPAAER(lay,j) = transmission_scatt_ir%OPDPAAER(lay,j) + &
              profiles_int(prof)%aerosols(iaer,lay) * abso * raytracing%ltick(lay,prof)
            transmission_scatt_ir%OPDPSAER(lay,j) = transmission_scatt_ir%OPDPSAER(lay,j) + &
              profiles_int(prof)%aerosols(iaer,lay) * sca * raytracing%ltick(lay,prof)

            IF (do_chou_scaling_chan) THEN
              transmission_scatt_ir%GPARAER(lay,j) = transmission_scatt_ir%GPARAER(lay,j) + &
                profiles_int(prof)%aerosols(iaer,lay) * sca * bpr * raytracing%ltick(lay,prof)
            ENDIF

            IF (do_dom_chan) THEN
              sumsca = sumsca + profiles_int(prof)%aerosols(iaer,lay) * sca
              legcoef(:) = legcoef(:) + thislegcoef(:) * profiles_int(prof)%aerosols(iaer,lay) * sca
            ENDIF

            IF (solar(j)) THEN
              musat =  1._jprb / raytracing%pathsat(lay,prof)
              musun = -1._jprb / raytracing%pathsun(lay,prof)
              zminphadiff = coef_scatt_ir%aer_phfn_int%zminphadiff / deg2rad

              CALL int_phase_fn(musat, musun, 180.0_jprb - relazi, zminphadiff, &
                                aer_phfn, coef_scatt_ir%aer_phfn_int%cosphangle, &
                                coef_scatt_ir%aer_phfn_int%iphangle, phasint)

              transmission_scatt_ir%PHASINTUPAER(i,lay,j) = phasint
              transmission_scatt_ir%AZPHAERUP(lay,j) = transmission_scatt_ir%AZPHAERUP(lay,j) + &
                                                       profiles_int(prof)%aerosols(iaer,lay) * &
                                                       phasint * sca * raytracing%ltick(lay,prof)

              IF (do_single_scatt_chan) THEN
                musat = -musat
                CALL int_phase_fn(musat, musun, relazi, zminphadiff, &
                                  aer_phfn, coef_scatt_ir%aer_phfn_int%cosphangle, &
                                  coef_scatt_ir%aer_phfn_int%iphangle, phasint)

                transmission_scatt_ir%PHASINTDOAER(i,lay,j) = phasint
                transmission_scatt_ir%AZPHAERDO(lay,j) = transmission_scatt_ir%AZPHAERDO(lay,j) + &
                                                         profiles_int(prof)%aerosols(iaer,lay) * &
                                                         phasint * sca * raytracing%ltick(lay,prof)
              ENDIF
            ENDIF
          ENDDO ! aer types

          !------------------------------------------------------------------
          ! Calculate final phase function Leg. coefs for all aerosol types
          !------------------------------------------------------------------
          IF (do_dom_chan) THEN
            IF (sumsca /= 0._jprb) THEN
              transmission_scatt_ir%scaaer(lay,j) = sumsca
              transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,0,lay) = legcoef(:) / sumsca
            ENDIF
          ENDIF
        ENDIF ! user_aer_opt_param or scaer coef file

        !------------------------------------------------------------------------
        ! Calculate total aerosol optical depths
        !------------------------------------------------------------------------
        IF (thermal(j)) THEN
          IF (do_chou_scaling_chan) THEN
            IF (transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir%GPARAERLA(lay,j) = &
                transmission_scatt_ir%GPARAER(lay,j) / transmission_scatt_ir%OPDPSAER(lay,j)
            ENDIF
            ! Chou-scaled optical depth for thermal channels
            transmission_scatt_ir%OPDPAERLA(lay,j) = transmission_scatt_ir%OPDPAAER(lay,j) + &
              transmission_scatt_ir%OPDPSAER(lay,j) * transmission_scatt_ir%GPARAERLA(lay,j)
          ELSE
            ! Full optical depth for thermal channels
            transmission_scatt_ir%OPDPAERLA(lay,j) = transmission_scatt_ir%OPDPAAER(lay,j) + &
              transmission_scatt_ir%OPDPSAER(lay,j)
          ENDIF
        ENDIF

        IF (solar(j)) THEN
          IF (transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
            transmission_scatt_ir%AZPHACUP(0,lay,j) = &
              transmission_scatt_ir%AZPHAERUP(lay,j) / transmission_scatt_ir%OPDPSAER(lay,j)
          ENDIF
          IF (do_single_scatt_chan) THEN
            IF (transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir%AZPHACDO(0,lay,j) = &
                transmission_scatt_ir%AZPHAERDO(lay,j) / transmission_scatt_ir%OPDPSAER(lay,j)
            ENDIF
          ENDIF

          ! Full optical depth for solar channels
          transmission_scatt_ir%OPDPAERLASUN(lay,j) = transmission_scatt_ir%OPDPAAER(lay,j) + &
            transmission_scatt_ir%OPDPSAER(lay,j)
        ENDIF
      ENDDO ! layers
    ENDDO ! chanprof
  ENDIF ! opts%rt_ir%addaerosl

  !----------------------------------------------------------------------------
  ! CALCULATE OPTICAL DEPTHS OF CLOUDS
  !----------------------------------------------------------------------------
  IF (opts%rt_ir%addclouds) THEN
    transmission_scatt_ir%OPDPACLD = 0._jprb
    transmission_scatt_ir%OPDPSCLD = 0._jprb

    IF (do_chou_scaling) THEN
      transmission_scatt_ir%GPARCLD = 0._jprb
      transmission_scatt_ir%GPARCLDLA = 0._jprb
    ENDIF

    IF (do_solar) THEN
      transmission_scatt_ir%AZPHCLDUP = 0._jprb
      transmission_scatt_ir%AZPHCLDUPLA = 0._jprb
    ENDIF

    IF (do_single_scatt) THEN
      transmission_scatt_ir%AZPHCLDDO = 0._jprb
      transmission_scatt_ir%AZPHCLDDOLA = 0._jprb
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
          transmission_scatt_ir%OPDPACLD(lay,j) = cld_opt_param%abs(lay,j) * &
                                                  raytracing%ltick(lay,prof)
          transmission_scatt_ir%OPDPSCLD(lay,j) = cld_opt_param%sca(lay,j) * &
                                                  raytracing%ltick(lay,prof)
          IF (do_chou_scaling_chan) THEN
            transmission_scatt_ir%GPARCLD(lay,j) = cld_opt_param%bpr(lay,j) * &
                                                   cld_opt_param%sca(lay,j) * &
                                                   raytracing%ltick(lay,prof)
          ENDIF

          IF (do_dom_chan) THEN
            transmission_scatt_ir%scacld(lay,j) = cld_opt_param%sca(lay,j)
            nmom = MIN(cld_opt_param%nmom, dom_nstr)
            transmission_scatt_ir_dyn%phasefn(j)%legcoef(0:nmom,1,lay) = cld_opt_param%legcoef(1:nmom+1,lay,j)
          ENDIF

          IF (solar(j)) THEN
            musat =  1._jprb / raytracing%pathsat(lay,prof)
            musun = -1._jprb / raytracing%pathsun(lay,prof)
            zminphadiff = cld_opt_param%phasefn_int%zminphadiff / deg2rad

            CALL int_phase_fn(musat, musun, 180.0_jprb - relazi, zminphadiff, &
                              cld_opt_param%pha(:,lay,j), cld_opt_param%phasefn_int%cosphangle, &
                              cld_opt_param%phasefn_int%iphangle, phasint)

            transmission_scatt_ir%PHASINTUPCLD(1,lay,j) = phasint
            transmission_scatt_ir%AZPHCLDUP(lay,j) = transmission_scatt_ir%AZPHCLDUP(lay,j) + &
                                                     phasint * transmission_scatt_ir%OPDPSCLD(lay,j)

            IF (do_single_scatt_chan) THEN
              musat = -musat
              CALL int_phase_fn(musat, musun, relazi, zminphadiff, &
                              cld_opt_param%pha(:,lay,j), cld_opt_param%phasefn_int%cosphangle, &
                              cld_opt_param%phasefn_int%iphangle, phasint)

              transmission_scatt_ir%PHASINTDOCLD(1,lay,j) = phasint
              transmission_scatt_ir%AZPHCLDDO(lay,j) = transmission_scatt_ir%AZPHCLDDO(lay,j) + &
                                                       phasint * transmission_scatt_ir%OPDPSCLD(lay,j)
            ENDIF
          ENDIF
        ELSE

          IF (do_dom_chan) THEN
            sumsca = 0._jprb
            legcoef = 0._jprb
          ENDIF

          DO i = 1, ncldtyp
            IF (ircld%cldtyp(i,lay,prof) /= 0) THEN
              icld = ircld%cldtyp(i,lay,prof)

              IF (icld <= 5_jpim) THEN
                !--------------------------------------------------------------
                ! Water clouds - use stored optical parameters
                !--------------------------------------------------------------
                transmission_scatt_ir%OPDPACLD(lay,j) = &
                  transmission_scatt_ir%OPDPACLD(lay,j) + &
                  profiles_int(prof)%cloud(icld,lay) * coef_scatt_ir%confac(icld) * optp%optpwcl(icld)%abs(chan,1) * &
                  raytracing%ltick(lay,prof)
                transmission_scatt_ir%OPDPSCLS(icld,lay,j) = &
                  profiles_int(prof)%cloud(icld,lay) * coef_scatt_ir%confac(icld) * optp%optpwcl(icld)%sca(chan,1) * &
                  raytracing%ltick(lay,prof)
                transmission_scatt_ir%OPDPSCLD(lay,j) = &
                  transmission_scatt_ir%OPDPSCLD(lay,j) + transmission_scatt_ir%OPDPSCLS(icld,lay,j)

                IF (do_chou_scaling_chan) THEN
                  transmission_scatt_ir%GPARCLS(icld,lay,j)  = optp%optpwcl(icld)%bpr(chan,1)
                  transmission_scatt_ir%GPARCLD(lay,j) = transmission_scatt_ir%GPARCLD(lay,j) + &
                    transmission_scatt_ir%GPARCLS(icld,lay,j) * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
                ENDIF

                IF (do_dom_chan) THEN
                  sca = optp%optpwcl(icld)%sca(chan,1) * profiles_int(prof)%cloud(icld,lay) * coef_scatt_ir%confac(icld)
                  sumsca = sumsca + sca
                  nmom = MIN(optp%optpwcl(icld)%nmom(chan,1), dom_nstr)
                  legcoef(0:nmom) = legcoef(0:nmom) + optp%optpwcl(icld)%legcoef(1:nmom+1,chan,1) * sca
                ENDIF

                IF (solar(j)) THEN
                  musat =  1._jprb / raytracing%pathsat(lay,prof)
                  musun = -1._jprb / raytracing%pathsun(lay,prof)
                  zminphadiff = coef_scatt_ir%wcl_phfn_int%zminphadiff / deg2rad

                  phchan = coef_scatt_ir%wcl_pha_index(chan)
                  CALL int_phase_fn(musat, musun, 180.0_jprb - relazi, zminphadiff, &
                                    optp%optpwcl(icld)%pha(:,phchan,1), coef_scatt_ir%wcl_phfn_int%cosphangle, &
                                    coef_scatt_ir%wcl_phfn_int%iphangle, phasint)

                  transmission_scatt_ir%PHASINTUPCLD(i,lay,j) = phasint
                  transmission_scatt_ir%AZPHCLDUP(lay,j) = transmission_scatt_ir%AZPHCLDUP(lay,j) + &
                                                           phasint * transmission_scatt_ir%OPDPSCLS(icld,lay,j)

                  IF (do_single_scatt_chan) THEN
                    musat = -musat
                    CALL int_phase_fn(musat, musun, relazi, zminphadiff, &
                                      optp%optpwcl(icld)%pha(:,phchan,1), coef_scatt_ir%wcl_phfn_int%cosphangle, &
                                      coef_scatt_ir%wcl_phfn_int%iphangle, phasint)

                    transmission_scatt_ir%PHASINTDOCLD(i,lay,j) = phasint
                    transmission_scatt_ir%AZPHCLDDO(lay,j) = transmission_scatt_ir%AZPHCLDDO(lay,j) + &
                                                             phasint * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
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

                  transmission_scatt_ir%OPDPACLD(lay,j) = &
                    transmission_scatt_ir%OPDPACLD(lay,j) + &
                    profiles_int(prof)%cloud(icld,lay) * raytracing%ltick(lay,prof) * &
                    (optp%optpicl%abs(k1,chan) + dgfrac * &
                    (optp%optpicl%abs(k2,chan) - optp%optpicl%abs(k1,chan)))

                  sca = (optp%optpicl%sca(k1,chan) + dgfrac * &
                    (optp%optpicl%sca(k2,chan) - optp%optpicl%sca(k1,chan))) * profiles_int(prof)%cloud(icld,lay)
                  transmission_scatt_ir%OPDPSCLS(icld,lay,j) = sca * raytracing%ltick(lay,prof)
                  transmission_scatt_ir%OPDPSCLD(lay,j) = &
                    transmission_scatt_ir%OPDPSCLD(lay,j) + transmission_scatt_ir%OPDPSCLS(icld,lay,j)

                  IF (do_chou_scaling_chan) THEN
                    transmission_scatt_ir%GPARCLS(icld,lay,j) = &
                      optp%optpicl%bpr(k1,chan) + dgfrac * &
                      (optp%optpicl%bpr(k2,chan) - optp%optpicl%bpr(k1,chan))
                    transmission_scatt_ir%GPARCLD(lay,j) = transmission_scatt_ir%GPARCLD(lay,j) + &
                      transmission_scatt_ir%GPARCLS(icld,lay,j) * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
                  ENDIF

                  IF (do_dom_chan) THEN
                    thislegcoef(:) = 0._jprb
                    sumsca = sumsca + sca
                    nmom = MIN(optp%optpicl%nmom(1,chan), dom_nstr)
                    thislegcoef(0:nmom) = &
                      optp%optpicl%legcoef(1:nmom+1,k1,chan) + dgfrac * &
                      (optp%optpicl%legcoef(1:nmom+1,k2,chan) - optp%optpicl%legcoef(1:nmom+1,k1,chan))

                    legcoef(:) = legcoef(:) + thislegcoef(:) * sca
                  ENDIF

                  IF (solar(j)) THEN
                    musat =  1._jprb / raytracing%pathsat(lay,prof)
                    musun = -1._jprb / raytracing%pathsun(lay,prof)
                    zminphadiff = coef_scatt_ir%icl_phfn_int%zminphadiff / deg2rad

                    phchan = coef_scatt_ir%icl_pha_index(chan)
                    icl_phfn(:) = &
                      optp%optpicl%pha(:,k1,phchan) + dgfrac * &
                      (optp%optpicl%pha(:,k2,phchan) - optp%optpicl%pha(:,k1,phchan))

                    CALL int_phase_fn(musat, musun, 180.0_jprb - relazi, zminphadiff, &
                                      icl_phfn, coef_scatt_ir%icl_phfn_int%cosphangle, &
                                      coef_scatt_ir%icl_phfn_int%iphangle, phasint)

                    transmission_scatt_ir%PHASINTUPCLD(i,lay,j) = phasint
                    transmission_scatt_ir%AZPHCLDUP(lay,j) = transmission_scatt_ir%AZPHCLDUP(lay,j) + &
                                                             phasint * transmission_scatt_ir%OPDPSCLS(icld,lay,j)

                    IF (do_single_scatt_chan) THEN
                      musat = -musat
                      CALL int_phase_fn(musat, musun, relazi, zminphadiff, &
                                        icl_phfn, coef_scatt_ir%icl_phfn_int%cosphangle, &
                                        coef_scatt_ir%icl_phfn_int%iphangle, phasint)

                      transmission_scatt_ir%PHASINTDOCLD(i,lay,j) = phasint
                      transmission_scatt_ir%AZPHCLDDO(lay,j) = transmission_scatt_ir%AZPHCLDDO(lay,j) + &
                                                               phasint * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
                    ENDIF
                  ENDIF

                ELSE
                  !--------------------------------------------------------------
                  ! Optical parameters computed using Baran scheme
                  !--------------------------------------------------------------
                  CALL rttov_baran2014_calc_optpar(optp, chan, &
                      profiles(prof)%t(lay), profiles_int(prof)%cloud(icld,lay), &
                      abso, sca, bpr, asym)

                  transmission_scatt_ir%OPDPACLD(lay,j) = &
                    transmission_scatt_ir%OPDPACLD(lay,j) + abso * raytracing%ltick(lay,prof)
                  transmission_scatt_ir%OPDPSCLS(icld,lay,j) = sca * raytracing%ltick(lay,prof)
                  transmission_scatt_ir%OPDPSCLD(lay,j) = &
                    transmission_scatt_ir%OPDPSCLD(lay,j) + transmission_scatt_ir%OPDPSCLS(icld,lay,j)

                  IF (do_chou_scaling_chan) THEN
                    transmission_scatt_ir%GPARCLS(icld,lay,j) = bpr
                    transmission_scatt_ir%GPARCLD(lay,j) = transmission_scatt_ir%GPARCLD(lay,j) + &
                      transmission_scatt_ir%GPARCLS(icld,lay,j) * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
                  ENDIF

                  ! Baran phase function
                  IF (do_single_scatt_chan .OR. do_dom_chan) THEN

                    ! Set up angular grid for Baran phase fn
                    IF (solar(j)) THEN
                      ! For *all* solar channels use higher resolution angle grid
                      ! (for mixed thermal+solar channels with solar scattering we need iphangle and we have this on
                      !  the hi-res grid; saves calculating it for both hi-res and lo-res grids - this could be changed)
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
                      CALL normalise(baran_ngauss, optp%optpiclb%w, baran_phfn_interp)
                      CALL calc_legendre_coef_gauss(optp%optpiclb%q, optp%optpiclb%w, &
                                                    baran_phfn_interp, dom_nstr, dom_nstr, nmom, thislegcoef(:))

                      legcoef(:) = legcoef(:) + thislegcoef(:) * sca
                    ENDIF

                    ! Evaluate phase function for solar scattering
                    IF (solar(j)) THEN
                      musat =  1._jprb / raytracing%pathsat(lay,prof)
                      musun = -1._jprb / raytracing%pathsun(lay,prof)
                      zminphadiff = optp%optpiclb%baran_phfn_int%zminphadiff / deg2rad

                      CALL int_phase_fn(musat, musun, 180.0_jprb - relazi, zminphadiff, &
                                        baran_phfn, optp%optpiclb%baran_phfn_int%cosphangle, &
                                        optp%optpiclb%baran_phfn_int%iphangle, phasint)

                      transmission_scatt_ir%PHASINTUPCLD(i,lay,j) = phasint
                      transmission_scatt_ir%AZPHCLDUP(lay,j) = transmission_scatt_ir%AZPHCLDUP(lay,j) + &
                                                               phasint * transmission_scatt_ir%OPDPSCLS(icld,lay,j)

                      IF (do_single_scatt_chan) THEN
                        musat = -musat
                        CALL int_phase_fn(musat, musun, relazi, zminphadiff, &
                                          baran_phfn, optp%optpiclb%baran_phfn_int%cosphangle, &
                                          optp%optpiclb%baran_phfn_int%iphangle, phasint)

                        transmission_scatt_ir%PHASINTDOCLD(i,lay,j) = phasint
                        transmission_scatt_ir%AZPHCLDDO(lay,j) = transmission_scatt_ir%AZPHCLDDO(lay,j) + &
                                                                 phasint * transmission_scatt_ir%OPDPSCLS(icld,lay,j)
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
              transmission_scatt_ir%scacld(lay,j) = sumsca
              transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,1,lay) = legcoef(:) / sumsca
            ENDIF
          ENDIF

        ENDIF ! user_cld_opt_param or sccld coef file

        !------------------------------------------------------------------------
        ! Calculate total cloud optical depths
        !------------------------------------------------------------------------
        IF (thermal(j)) THEN
          IF (do_chou_scaling_chan) THEN
            IF (transmission_scatt_ir%OPDPSCLD(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir%GPARCLDLA(lay,j) = &
                  transmission_scatt_ir%GPARCLD(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j)
            ENDIF

            ! Chou-scaled optical depth for thermal channels
            transmission_scatt_ir%OPDPCLDLA(lay,j) = transmission_scatt_ir%OPDPACLD(lay,j) + &
                transmission_scatt_ir%GPARCLDLA(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j)
          ELSE
            ! Full optical depth for thermal channels
            transmission_scatt_ir%OPDPCLDLA(lay,j) = transmission_scatt_ir%OPDPACLD(lay,j) + &
                transmission_scatt_ir%OPDPSCLD(lay,j)
          ENDIF
        ENDIF

        IF (solar(j)) THEN
          IF (transmission_scatt_ir%OPDPSCLD(lay,j) /= 0._jprb) THEN
            transmission_scatt_ir%AZPHCLDUPLA(lay,j) = &
              transmission_scatt_ir%AZPHCLDUP(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j)
          ENDIF
          IF (do_single_scatt_chan) THEN
            IF (transmission_scatt_ir%OPDPSCLD(lay,j) /= 0._jprb) THEN
              transmission_scatt_ir%AZPHCLDDOLA(lay,j) = &
                transmission_scatt_ir%AZPHCLDDO(lay,j) / transmission_scatt_ir%OPDPSCLD(lay,j)
            ENDIF
          ENDIF

          ! Full optical depth for solar channels
          transmission_scatt_ir%OPDPCLDLASUN(lay,j) = transmission_scatt_ir%OPDPACLD(lay,j) + &
              transmission_scatt_ir%OPDPSCLD(lay,j)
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
          transmission_scatt_ir%OPDPACL(0,lay,j) = &
            transmission_scatt_ir%OPDPAERLA(lay,j) * raytracing%pathsat(lay,prof) * coef%ff_gam(chan)
        ENDIF
        IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir%OPDPACL(1,lay,j) = &
            transmission_scatt_ir%OPDPACL(0,lay,j) + &
            transmission_scatt_ir%OPDPCLDLA(lay,j) * raytracing%pathsat(lay,prof) * coef%ff_gam(chan)
        ENDIF
      ENDDO
    ENDIF
    IF (solar(j)) THEN
      DO lay = 1, nlayers
        IF (opts%rt_ir%addaerosl) THEN
          transmission_scatt_ir%OPDPACLSUN(0,lay,j) = &
            transmission_scatt_ir%OPDPAERLASUN(lay,j) * raytracing%patheff(lay,prof) * coef%ff_gam(chan)
        ENDIF
        IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir%OPDPACLSUN(1,lay,j) = &
            transmission_scatt_ir%OPDPACLSUN(0,lay,j) + &
            transmission_scatt_ir%OPDPCLDLASUN(lay,j) * raytracing%patheff(lay,prof) * coef%ff_gam(chan)
        ENDIF
      ENDDO
    ENDIF

    IF (do_dom_chan .OR. do_single_scatt_chan) THEN
      DO lay = 1, nlayers

        ! Determine final layer *nadir* absorption and scattering optical depths
        transmission_scatt_ir%OPDPABS(0,lay,j) = coef%ff_gam(chan) * &
                                                 transmission_scatt_ir%OPDPAAER(lay,j)
        transmission_scatt_ir%OPDPSCA(0,lay,j) = coef%ff_gam(chan) * &
                                                 transmission_scatt_ir%OPDPSAER(lay,j)
        IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir%OPDPABS(1,lay,j) = coef%ff_gam(chan) * &
            (transmission_scatt_ir%OPDPAAER(lay,j) + transmission_scatt_ir%OPDPACLD(lay,j))
          transmission_scatt_ir%OPDPSCA(1,lay,j) = coef%ff_gam(chan) * &
            (transmission_scatt_ir%OPDPSAER(lay,j) + transmission_scatt_ir%OPDPSCLD(lay,j))
        ENDIF

        IF (do_dom_chan) THEN
          ! Determine combined phase functions for aer+cld case
          IF (opts%rt_ir%addaerosl .AND. opts%rt_ir%addclouds) THEN
            IF (transmission_scatt_ir%scaaer(lay,j) + &
                transmission_scatt_ir%scacld(lay,j) > 0._jprb) THEN
              transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,1,lay) = &
                  (transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,0,lay) * &
                   transmission_scatt_ir%scaaer(lay,j) + &
                   transmission_scatt_ir_dyn%phasefn(j)%legcoef(:,1,lay) * &
                   transmission_scatt_ir%scacld(lay,j)) / &
                  (transmission_scatt_ir%scaaer(lay,j) + &
                   transmission_scatt_ir%scacld(lay,j))
            ENDIF
          ENDIF
        ENDIF

        IF (solar(j)) THEN
          IF (opts%rt_ir%addclouds) THEN
            IF (transmission_scatt_ir%OPDPSCLD(lay,j) + transmission_scatt_ir%OPDPSAER(lay,j) /= 0._jprb) THEN
              tmpval = 1._jprb / (transmission_scatt_ir%OPDPSCLD(lay,j) + transmission_scatt_ir%OPDPSAER(lay,j))
              transmission_scatt_ir%AZPHACUP(1,lay,j) = &
                (transmission_scatt_ir%AZPHACUP(0,lay,j) * transmission_scatt_ir%OPDPSAER(lay,j) + &
                 transmission_scatt_ir%AZPHCLDUPLA(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j)) * tmpval
              IF (do_single_scatt_chan) &
                transmission_scatt_ir%AZPHACDO(1,lay,j) = &
                  (transmission_scatt_ir%AZPHACDO(0,lay,j) * transmission_scatt_ir%OPDPSAER(lay,j) + &
                   transmission_scatt_ir%AZPHCLDDOLA(lay,j) * transmission_scatt_ir%OPDPSCLD(lay,j)) * tmpval
            ELSE
              transmission_scatt_ir%AZPHACUP(1,lay,j) = 0._jprb
              IF (do_single_scatt_chan) &
                transmission_scatt_ir%AZPHACDO(1,lay,j) = 0._jprb
            ENDIF
          ENDIF
        ENDIF

      ENDDO ! layers
    ENDIF ! do dom or do single_scatt

    DO ist = 0, ircld%nstream(prof)
      IF (thermal(j)) THEN
        opd = 0._jprb
        transmission_scatt_ir_dyn%OPDPAC(1,ist,j) = 0._jprb
      ENDIF
      IF (solar(j)) THEN
        opdsun = 0._jprb
        transmission_scatt_ir_dyn%OPDPACSUN(1,ist,j) = 0._jprb
      ENDIF
      IF (ist == 0) THEN
        IF (opts%rt_ir%addaerosl) THEN
          DO lay = 1, nlayers
            lev = lay + 1
            IF (thermal(j)) THEN
              opd = opd + transmission_scatt_ir%OPDPACL(0,lay,j)
              transmission_scatt_ir_dyn%OPDPAC(lev,ist,j) = opd
            ENDIF
            IF (solar(j)) THEN
              opdsun = opdsun + transmission_scatt_ir%OPDPACLSUN(0,lay,j)
              transmission_scatt_ir_dyn%OPDPACSUN(lev,ist,j) = opdsun
            ENDIF
          ENDDO ! layers
        ELSE
          IF (thermal(j)) transmission_scatt_ir_dyn%OPDPAC(:,ist,j) = 0._jprb
          IF (solar(j)) transmission_scatt_ir_dyn%OPDPACSUN(:,ist,j) = 0._jprb
        ENDIF
      ELSE
        DO lay = 1, nlayers
          lev = lay + 1
          isti = ircld%icldarr(ist,lay,prof) ! This is 0 or 1 for clear(+aer)/cloud(+aer)
          IF (thermal(j)) THEN
            opd = opd + transmission_scatt_ir%OPDPACL(isti,lay,j)
            transmission_scatt_ir_dyn%OPDPAC(lev,ist,j) = opd
          ENDIF
          IF (solar(j)) THEN
            opdsun = opdsun + transmission_scatt_ir%OPDPACLSUN(isti,lay,j)
            transmission_scatt_ir_dyn%OPDPACSUN(lev,ist,j) = opdsun
          ENDIF
        ENDDO ! layers
      ENDIF ! istream == 0
    ENDDO ! istream
  ENDDO ! channels

  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR', 1_jpim, ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE int_phase_fn(musat, musun, relazi, zminphadiff, pha, cospha, ipha, phasint)
    ! Interpolate phase function to scattering angle
    REAL(KIND=jprb),    INTENT(IN)  :: musat, musun, relazi
    REAL(KIND=jprb),    INTENT(IN)  :: zminphadiff
    REAL(KIND=jprb),    INTENT(IN)  :: pha(:)
    REAL(KIND=jprb),    INTENT(IN)  :: cospha(:)
    INTEGER(KIND=jpim), INTENT(IN)  :: ipha(:)
    REAL(KIND=jprb),    INTENT(OUT) :: phasint

    INTEGER(KIND=jpim) :: ikk, kk
    REAL(KIND=jprb)    :: ztmpx, scattangle, deltap, delta

    phasint = 0._jprb
    ztmpx   = SQRT((1._jprb - musat ** 2) * (1._jprb - musun ** 2))
    scattangle = musat * musun + ztmpx * COS(relazi * deg2rad)
    ikk        = MAX(1_jpim, INT(ACOS(scattangle) * zminphadiff, jpim))
    kk         = ipha(ikk) - 1_jpim
    deltap     = pha(kk + 1) - pha(kk)
    delta      = cospha(kk) - cospha(kk + 1)
    phasint    = pha(kk) + deltap * (cospha(kk) - scattangle) / delta

  END SUBROUTINE int_phase_fn

END SUBROUTINE rttov_opdpscattir
