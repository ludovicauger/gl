!OPTION! -O nomove
!!    Compute Optical parameters for aerosols and clouds
SUBROUTINE rttov_opdpscattir( &
            & nlayers,                      &
            & chanprof,                     &
            & opts,                         &
            & aux,                          &
            & profiles,                     &
            & aer_opt_param,                &
            & cld_opt_param,                &
            & solar,                        &
            & coef,                         &
            & coef_scatt_ir,                &
            & raytracing,                   &
            & transmission_scatt_ir,        &
            & transmission_scatt_ir_stream, &
            & optp,                         &
            & ircld)
!     Description:
!     To set up profile-dependent variables for subsequent
!     rt calculations by other subroutines of RTIASI.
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
!    Copyright 2010, EUMETSAT, All Rights Reserved.
!
! Current Code Owner: SAF NWP
!
!     Method:
!     See: User's manual and scientific report for RTIASI-5
!          (Available from EUMETSAT)
!
!     Owner:
!     EUMETSAT
!
!     History:
!     Version      Date        Comment
!     1           30/7/2004    RTIASI-5. Marco Matricardi. ECMWF.
!     2           27/02/2009   Profile levels to include ToA. Distinguish
!                              arrays in raytracing and profiles (on levels)
!                              from all others (on layers) - size, index
!                              labels, looping (P. Rayer)
!     3           09/06/2009   Corrected bug - to now assign ircld%xpresave from
!                              user pressure array, not refprf (R.Saunders)
!     4           03/11/2009   Transmittances / optical depths on levels (A Geer)
!     5           02/12/2009   Fixed a number of bugs due to the wrong assumption that aerosol/cloud
!                              related quantities are defined on levels (thay are layer
!                              average quantities). Marco Matricardi
!     6           02/12/2009   Introduced multiple cloud types in a single layer. Pathsun, Pathsat and
!                              related quantities are now layer arrays (Marco Matricardi)
!     7           05/07/2010   Remove addsolar flag from profiles structure (J Hocking)
!     8           14/12/2010   Use traj0_sta%solar array to flag channels for which solar calculations
!                              should be performed (J Hocking)
!
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
!     Code description:
!       Language:              Fortran 90.
!       Software Standards:    "European Standards for Writing and Documenting
!                              Exchangeable Fortran 90 code".
!
!     Module used:
  USE rttov_types, ONLY :  &
       & rttov_chanprof,             &
       & rttov_options,              &
       & rttov_coef,                 &
       & profile_Type,               &
       & rttov_opt_param,            &
       & raytracing_type,            &
       & transmission_scatt_ir_type, &
       & rttov_coef_scatt_ir,        &
       & rttov_optpar_ir,            &
       & profile_aux,                &
       & ircld_type
  USE parkind1, ONLY : jpim, jplm
!INTF_OFF
  USE yomhook, ONLY : LHOOK, DR_HOOK
  USE parkind1, ONLY : jprb
  USE rttov_const, ONLY :  &
       & deg2rad, &
       & e00,     &
       & t00,     &
       & ti,      &
       & ncldtyp, &
       & phangle
!INTF_ON
  IMPLICIT NONE
  INTEGER(KIND=jpim)              , INTENT(IN)    :: nlayers
  TYPE(rttov_chanprof            ), INTENT(IN)    :: chanprof(:)
  TYPE(rttov_options )            , INTENT(IN)    :: opts
  TYPE(profile_type              ), INTENT(IN)    :: profiles(:)
  TYPE(rttov_opt_param), OPTIONAL , INTENT(IN)    :: aer_opt_param
  TYPE(rttov_opt_param), OPTIONAL , INTENT(IN)    :: cld_opt_param
  LOGICAL(KIND=jplm)              , INTENT(IN)    :: solar(size(chanprof))
  TYPE(profile_aux               ), INTENT(INOUT) :: aux
  TYPE(rttov_coef                ), INTENT(IN)    :: coef
  TYPE(transmission_scatt_ir_type), INTENT(INOUT) :: transmission_scatt_ir
  TYPE(transmission_scatt_ir_type), INTENT(INOUT) :: transmission_scatt_ir_stream
  TYPE(rttov_coef_scatt_ir       ), INTENT(IN)    :: coef_scatt_ir
  TYPE(rttov_optpar_ir           ), INTENT(IN)    :: optp
  TYPE(ircld_type                ), INTENT(INOUT) :: ircld
  TYPE(raytracing_type           ), INTENT(INOUT) :: raytracing
!INTF_END
!     End of subroutine arguments
#include "rttov_baran_calc_icloptpar.intfb.h"
#include "rttov_baran_calc_phase.intfb.h"
!       Local scalars:
  INTEGER(KIND=jpim) :: j, ich, ich1, i, ipf, ish, istream, k, ityp, iconf, iae
  INTEGER(KIND=jpim) :: lev, lay, lctyp
  INTEGER(KIND=jpim) :: icount, icl
  REAL   (KIND=jprb) :: opd, opdsun
  REAL   (KIND=jprb) :: absch
  REAL   (KIND=jprb) :: scach
  REAL   (KIND=jprb) :: bparh
  REAL   (KIND=jprb) :: afac
  REAL   (KIND=jprb) :: sfac
  REAL   (KIND=jprb) :: gfac
  REAL   (KIND=jprb) :: deltadg
  REAL   (KIND=jprb) :: delth
  REAL   (KIND=jprb) :: zdelth
  REAL   (KIND=jprb) :: frach
  REAL   (KIND=jprb) :: phasint
  REAL   (KIND=jprb) :: musat
  REAL   (KIND=jprb) :: musun
!       Local arrays:
  REAL   (KIND=jprb) :: opdpaerl   (size(chanprof)          , nlayers)
  REAL   (KIND=jprb) :: opdpcldl   (size(chanprof)          , nlayers)
  REAL   (KIND=jprb) :: opdpcldlsun(size(chanprof)          , nlayers)
  REAL   (KIND=jprb) :: opdpaerlsun(size(chanprof)          , nlayers)
  REAL   (KIND=jprb) :: pfac       (coef_scatt_ir%fmv_aer_ph         )
  REAL   (KIND=jprb) :: phash      (coef_scatt_ir%fmv_aer_ph         )
  REAL   (KIND=jprb) :: phasice    (coef_scatt_ir%fmv_icl_ph         )
  REAL   (KIND=jprb) :: deltap     (coef_scatt_ir%fmv_icl_ph         )
  REAL   (KIND=JPRB) :: ZMINPHADIFF, RELAZI
  INTEGER(KIND=jpim) :: nprofiles
  INTEGER(KIND=jpim) :: nchannels
  
  REAL(KIND=JPRB)  :: abso
  REAL(KIND=JPRB)  :: sca
  REAL(KIND=JPRB)  :: bpr
  REAL(KIND=JPRB)  :: asym

  REAL   (KIND=JPRB) :: ZHOOK_HANDLE
 !-----End of header-------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR', 0_jpim, ZHOOK_HANDLE)
  nprofiles   = size(profiles)
  nchannels   = size(chanprof)
  bparh       = 0._jprb
  opdpaerl    = 0._jprb
  opdpaerlsun = 0._jprb
  opdpcldl    = 0._jprb
  opdpcldlsun = 0._jprb
!-----------------------------------------------------------------------------------------
!         1.   CALCULATE OPTICAL DEPTHS OF AEROSOLS
!-----------------------------------------------------------------------------------------
  IF (opts%rt_ir%addaerosl .AND. .NOT. opts%rt_ir%user_aer_opt_param) THEN
!       opdpaerl(:,:)     =0._jprb
!       opdpaerlsun(:,:)  =0._jprb
    DO j = 1, nprofiles
      DO lay = 1, nlayers
        lev    = lay + 1
        icount = 0
        DO icl = 1, coef_scatt_ir%fmv_aer_comp
          IF (profiles(j)%aerosols(icl, lay) /= 0._jprb) THEN
            icount = icount + 1
            aux%iaertyp(icount, lay, j) = icl
          ENDIF
        ENDDO
        aux%iaernum(lay, j)    = icount
!-----Compute relative humidity-----------------------------------------------------------
        ircld%tave(lay, j)     = (profiles(j)%t(lev - 1) + profiles(j)%t(lev)) / 2._jprb
        ircld%wmixave(lay, j)  = (profiles(j)%q(lev - 1) + profiles(j)%q(lev)) / 2._jprb
        ircld%xpresave(lay, j) = (profiles(j)%p(lev - 1) + profiles(j)%p(lev)) / 2._jprb
! saturated vapour pressure
        ircld%esw(lay, j) = e00 * exp(17.502_jprb * (ircld%tave(lay, j) - T00) / (ircld%tave(lay, j) - 32.19_jprb))
        ircld%esi(lay, j) = E00 * exp(22.587_jprb * (ircld%tave(lay, j) - T00) / (ircld%tave(lay, j) + 0.7_jprb))
        IF (ircld%tave(lay, j) > t00) THEN
          ircld%ppv(lay, j) = ircld%esw(lay, j)! Water phase
        ELSE IF (ircld%tave(lay, j) > ti .AND. ircld%tave(lay, j) <= t00) THEN
          ircld%ppv(lay, j) = ircld%esi(lay, j) + &
            & (ircld%esw(lay, j) - ircld%esi(lay, j)) * ((ircld%tave(lay, j) - ti) / (t00 - ti)) ** 2! Mixed phase
        ELSE IF (ircld%tave(lay, j) <= ti) THEN
          ircld%ppv(lay, j) = ircld%esi(lay, j)! Ice phase
        ENDIF
        ircld%ppv(lay, j)     = ircld%ppv(lay, j) / 100._jprb
! layer average relative humidity
        aux%relhum(lay, j)    = 100._jprb * ircld%wmixave(lay, j) * &
          & 1.e-6_jprb * 0.622_jprb * ircld%xpresave(lay, j) /      &
          & (ircld%ppv(lay, j) * (0.622_jprb + ircld%wmixave(lay, j) * 1.e-6_jprb * 0.622_jprb))
        aux%relhumref(lay, j) = aux%relhum(lay, j)
        IF (aux%relhum(lay, j) > 99._jprb) THEN
          aux%relhum(lay, j) = 99._jprb
        ENDIF
!----------------------------------------------------------------------------------------
      ENDDO ! layers
    ENDDO ! profiles
  ENDIF ! opts%rt_ir%addaerosl

  IF (opts%rt_ir%addaerosl .OR. opts%rt_ir%addclouds) THEN
    transmission_scatt_ir%OPDPAAER(:,:)    = 0._jprb
    transmission_scatt_ir%OPDPSAER(:,:)    = 0._jprb
    transmission_scatt_ir%azphaerupa(:,:)  = 0._jprb
    transmission_scatt_ir%azphaerdoa(:,:)  = 0._jprb
  ENDIF

  IF (opts%rt_ir%addaerosl) THEN
    transmission_scatt_ir%OPDPAERLA(:,:)   = 0._jprb
    transmission_scatt_ir%GPARAERA(:,:)    = 0._jprb
    transmission_scatt_ir%GPARAER(:,:)     = 0._jprb
    transmission_scatt_ir%azphaerup(:,:)   = 0._jprb
    transmission_scatt_ir%azphaerdo(:,:)   = 0._jprb

    frequency : DO j = 1, nchannels
      ich  = chanprof(J)%chan
      ipf  = chanprof(J)%prof
      RELAZI  = profiles(ipf)%azangle - profiles(ipf)%sunazangle

      layers : DO lay = 1, nlayers

        IF (opts%rt_ir%user_aer_opt_param) THEN
          transmission_scatt_ir%OPDPAAER(J, lay) = aer_opt_param%abs(j,lay) * &
                                                   raytracing%LTICK(nlayers + 1 - lay, IPF)
          transmission_scatt_ir%OPDPSAER(J, lay) = aer_opt_param%sca(j,lay) * &
                                                   raytracing%LTICK(nlayers + 1 - lay, IPF)
          transmission_scatt_ir%GPARAERA(J, lay) = aer_opt_param%sca(j,lay) * &
                                                   aer_opt_param%bpr(j,lay) * &
                                                   raytracing%LTICK(nlayers + 1 - lay, IPF)

          IF (solar(j)) THEN
!-------------Average phase function for the upward scattered solar beam------------------
            MUSAT   = 1._jprb / raytracing%PATHSAT(lay, ipf)
            MUSUN   =  - 1._jprb / raytracing%PATHSUN(lay, ipf)
            ZMINPHADIFF = 1._jprb / (aer_opt_param%minphadiff * deg2rad)

            CALL INT_PHASE_FN(MUSAT, MUSUN, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                              aer_opt_param%pha(j,lay,:), aer_opt_param%cosphangle, &
                              aer_opt_param%iphangle, PHASINT)

            transmission_scatt_ir%PHASINTUPREF(J, lay, 1) = PHASINT
            transmission_scatt_ir%AZPHAERUP(J, lay) = transmission_scatt_ir%AZPHAERUP(J, lay) + &
                                                      PHASINT * aer_opt_param%sca(j,lay) * &
                                                      raytracing%LTICK(nlayers + 1 - lay, ipf)
!-------------Average phase function for the downward scattered solar beam----------------
            ! MUSUN and ZMINPHADIFF are same as above; MUSAT is -1 times the value above
            MUSAT =  - 1._jprb * MUSAT

            CALL INT_PHASE_FN(MUSAT, MUSUN, RELAZI, ZMINPHADIFF,                    &
                              aer_opt_param%pha(j,lay,:), aer_opt_param%cosphangle, &
                              aer_opt_param%iphangle, PHASINT)

            transmission_scatt_ir%PHASINTDOREF(J, lay, 1) = PHASINT
            transmission_scatt_ir%AZPHAERDO(J, lay) = transmission_scatt_ir%AZPHAERDO(J, lay) + &
                                                      PHASINT * aer_opt_param%sca(j,lay) * &
                                                      raytracing%LTICK(nlayers + 1 - lay, ipf)
          ENDIF
        ELSE
        numaer : DO I = 1, aux%iaernum(lay, ipf)
          iae = aux%iaertyp(I, lay, ipf)
          IF (coef_scatt_ir%fmv_aer_rh(iae) /= 1) THEN
!---------------Interpolate scattering parameters to actual value of relative humidity-----
            DO k = 1, coef_scatt_ir%fmv_aer_rh(iae) - 1
              IF (aux%relhum(lay, ipf) >= optp%optpaer(iae)%fmv_aer_rh_val(k) .AND.      &
                & aux%relhum(lay, ipf) <= optp%optpaer(iae)%fmv_aer_rh_val(k + 1)) THEN
                delth  = (optp%optpaer(iae)%fmv_aer_rh_val(K + 1) - optp%optpaer(iae)%fmv_aer_rh_val(K))
                zdelth = 1.0_JPRB / delth
                frach  = (aux%relhum(lay, ipf) - optp%optpaer(iae)%fmv_aer_rh_val(K))
                afac   = (optp%optpaer(iae)%abs(ich, k + 1) - optp%optpaer(iae)%abs(ich, k)) * zdelth
                sfac   = (optp%optpaer(iae)%sca(ich, k + 1) - optp%optpaer(iae)%sca(ich, k)) * zdelth
                gfac   = (optp%optpaer(iae)%bpr(ich, k + 1) - optp%optpaer(iae)%bpr(ich, k)) * zdelth
                absch  = optp%optpaer(iae)%abs(ich, k) + afac * frach
                scach  = optp%optpaer(iae)%sca(ich, k) + sfac * frach
                bparh  = optp%optpaer(iae)%bpr(ich, k) + gfac * frach
                  IF (solar(j)) THEN
                    ich1 = coef_scatt_ir%aer_pha_index(ich)
                    PFAC(1:coef_scatt_ir%fmv_aer_ph)  = &
                        & (optp%optpaer(iae)%PHA(ICH1, K + 1, 1:coef_scatt_ir%fmv_aer_ph) - &
                        & optp%optpaer(iae)%PHA(ICH1, K, 1:coef_scatt_ir%fmv_aer_ph)) * zdelth
                    PHASH(1:coef_scatt_ir%fmv_aer_ph) = &
                        & optp%optpaer(iae)%PHA(ICH1, K, 1:coef_scatt_ir%fmv_aer_ph) + &
                    & PFAC(1:coef_scatt_ir%fmv_aer_ph) * FRACH
                ENDIF
                EXIT
              ENDIF
            ENDDO
          ELSE
            absch = optp%optpaer(iae)%abs(ich, 1)
            scach = optp%optpaer(iae)%sca(ich, 1)
            bparh = optp%optpaer(iae)%bpr(ich, 1)
              IF (solar(j)) THEN
                ich1 = coef_scatt_ir%aer_pha_index(ich)
              PHASH(1:coef_scatt_ir%fmv_aer_ph) = optp%optpaer(iae)%pha(ich1, 1, 1:coef_scatt_ir%fmv_aer_ph)
            ENDIF
          ENDIF
!-------------Compute optical parameters considering the contribution of------------------
!             all the aerosol components present in the layer
! For pre-defined particle types OD calculated as (aerosol amount in layer) * 
!   (aerosol ext coeff for given layer RH) * (layer depth as height diff of two upwardly successive levels)
! OD is accumulated for each aerosol type - arrays are zeroed above.
            transmission_scatt_ir%OPDPAAER(J, lay) = transmission_scatt_ir%OPDPAAER(J, lay) +      &
              & profiles(IPF)%aerosols(IAE, lay) * ABSCH * raytracing%LTICK(nlayers + 1 - lay, IPF)
            transmission_scatt_ir%OPDPSAER(J, lay) = transmission_scatt_ir%OPDPSAER(J, lay) +      &
              & profiles(IPF)%aerosols(IAE, lay) * SCACH * raytracing%LTICK(nlayers + 1 - lay, IPF)
            transmission_scatt_ir%GPARAERA(J, lay) = transmission_scatt_ir%GPARAERA(J, lay) +      &
              & profiles(IPF)%aerosols(IAE, lay) * SCACH * BPARH * raytracing%LTICK(nlayers + 1 - lay, IPF)
!-------------If solar radiation is present,compute the azimuthally averaged--------------
!             value of the phase function for the given value of the viewing--------------
!             angle and solar zenith angle.
            IF (solar(j)) THEN
!-------------Average phase function for the upward scattered solar beam------------------
            MUSAT   = 1._jprb / raytracing%PATHSAT(lay, ipf)
            MUSUN   =  - 1._jprb / raytracing%PATHSUN(lay, ipf)
              ZMINPHADIFF = 1._jprb / (coef_scatt_ir%fmv_aer_ph_val_min * deg2rad)

              CALL INT_PHASE_FN(MUSAT, MUSUN, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                PHASH, coef_scatt_ir%fmv_aer_ph_val_cos, &
                                coef_scatt_ir%ifmv_aer_ph_val, PHASINT)

            transmission_scatt_ir%PHASINTUPREF(J, lay, I) = PHASINT
            transmission_scatt_ir%AZPHAERUP(J, lay)       = transmission_scatt_ir%AZPHAERUP(J, lay) +      &
                & profiles(IPF)%aerosols(IAE, lay) * PHASINT * SCACH * raytracing%LTICK(nlayers + 1 - lay, ipf)
!-------------Average phase function for the downward scattered solar beam----------------
              ! MUSUN and ZMINPHADIFF are same as above; MUSAT is -1 times the value above
              MUSAT =  - 1._jprb * MUSAT

              CALL INT_PHASE_FN(MUSAT, MUSUN, RELAZI, ZMINPHADIFF,       &
                                PHASH, coef_scatt_ir%fmv_aer_ph_val_cos, &
                                coef_scatt_ir%ifmv_aer_ph_val, PHASINT)

            transmission_scatt_ir%PHASINTDOREF(J, lay, I) = PHASINT
            transmission_scatt_ir%AZPHAERDO(J, lay)       = transmission_scatt_ir%AZPHAERDO(J, lay) +      &
                & profiles(IPF)%aerosols(IAE, lay) * PHASINT * SCACH * raytracing%LTICK(nlayers + 1 - lay, ipf)
            ENDIF ! solar(j)
        ENDDO numaer
        ENDIF ! user_aer_opt_param
      ENDDO layers
!---------Compute final values for optical parameters-------------------------------------
      DO lay = 1, nlayers
        IF (transmission_scatt_ir%OPDPSAER(J, lay) /= 0._JPRB) THEN
          transmission_scatt_ir%GPARAER(J, lay) =      &
            & transmission_scatt_ir%GPARAERA(J, lay) / transmission_scatt_ir%OPDPSAER(J, lay)
          IF (solar(j)) THEN
            transmission_scatt_ir%AZPHAERUPA(J, lay) =      &
              & transmission_scatt_ir%AZPHAERUP(J, lay) / transmission_scatt_ir%OPDPSAER(J, lay)
            transmission_scatt_ir%AZPHAERDOA(J, lay) =      &
              & transmission_scatt_ir%AZPHAERDO(J, lay) / transmission_scatt_ir%OPDPSAER(J, lay)
          ENDIF
        ENDIF
        transmission_scatt_ir%OPDPAERLA(J, lay) = transmission_scatt_ir%OPDPAAER(J, lay) +      &
          & transmission_scatt_ir%OPDPSAER(J, lay) * transmission_scatt_ir%GPARAER(J, lay)
        OPDPAERL(J, lay)                        =      &
          & transmission_scatt_ir%OPDPAERLA(J, lay) * RAYTRACING%PATHSAT(lay, IPF) * coef%ff_gam(ICH)
        IF (solar(j)) THEN
          OPDPAERLSUN(J, lay) = transmission_scatt_ir%OPDPAERLA(J, lay) * &
                                (RAYTRACING%PATHSUN(lay, IPF) + RAYTRACING%PATHSAT(lay, IPF)) * coef%ff_gam(ICH)
        ENDIF
      ENDDO ! layers
    ENDDO frequency
  ENDIF ! opts%rt_ir%addaerosl
!-----------------------------------------------------------------------------------------
!         2.   CALCULATE OPTICAL DEPTHS OF CLOUDS
!-----------------------------------------------------------------------------------------
  IF (opts%rt_ir%addclouds) THEN
    transmission_scatt_ir%OPDPA(:,:)       = 0._jprb
    transmission_scatt_ir%OPDPS(:,:)       = 0._jprb
!     transmission_scatt_ir%OPDPACLS(:,:,:)  = 0._jprb
!     transmission_scatt_ir%OPDPSCLS(:,:,:)  = 0._jprb
    transmission_scatt_ir%GPAR(:,:)        = 0._jprb
    transmission_scatt_ir%GPARTOT(:,:)     = 0._jprb
!     transmission_scatt_ir%GPARCLS(:,:,:)   = 0._jprb
    transmission_scatt_ir%azphupcls(:,:,:) = 0._jprb
    transmission_scatt_ir%azphdocls(:,:,:) = 0._jprb
    transmission_scatt_ir%azphuptot(:,:)   = 0._jprb
    transmission_scatt_ir%azphdotot(:,:)   = 0._jprb

    DO j = 1, nchannels
      ich  = chanprof(j)%chan
      ipf  = chanprof(j)%prof
      ish  = profiles(ipf)%ish
      RELAZI  = profiles(ipf)%azangle - profiles(ipf)%sunazangle
      DO lay = 1, nlayers
        transmission_scatt_ir%azphup(j, lay) = 0._jprb
        transmission_scatt_ir%azphdo(j, lay) = 0._jprb
!         transmission_scatt_ir%OPDPA(j, lay)  = 0._jprb
!         transmission_scatt_ir%OPDPS(j, lay)  = 0._jprb
!         transmission_scatt_ir%GPAR(j, lay)   = 0._jprb

        IF (opts%rt_ir%user_cld_opt_param) THEN
          transmission_scatt_ir%OPDPA(j,lay) = cld_opt_param%abs(j,lay) * raytracing%LTICK(nlayers + 1 - lay, IPF)
          transmission_scatt_ir%OPDPS(j,lay) = cld_opt_param%sca(j,lay) * raytracing%LTICK(nlayers + 1 - lay, IPF)
          transmission_scatt_ir%GPARTOT(j,lay) = cld_opt_param%bpr(j,lay) * cld_opt_param%sca(j,lay) * & 
                                               & raytracing%LTICK(nlayers + 1 - lay, IPF)

          IF (solar(j)) THEN
!-------------Average phase function for the upward scattered solar beam------------------
            MUSAT       = 1._jprb / raytracing%PATHSAT(lay, ipf)
            MUSUN       =  - 1._jprb / raytracing%PATHSUN(lay, ipf)
            ZMINPHADIFF = 1._jprb / (cld_opt_param%minphadiff * deg2rad)
      
            CALL INT_PHASE_FN(MUSAT, MUSUN, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                              cld_opt_param%pha(j,lay,:), cld_opt_param%cosphangle, &
                              cld_opt_param%iphangle, PHASINT)
     
            transmission_scatt_ir%AZPHUPCLS(J, lay, 1) = PHASINT
            transmission_scatt_ir%AZPHUPTOT(J, lay) = transmission_scatt_ir%AZPHUPTOT(J, lay) + &
                                                    & PHASINT * transmission_scatt_ir%OPDPS(j,lay)
!-------------Average phase function for the downward scattered solar beam----------------
            ! MUSUN and ZMINPHADIFF are same as above; MUSAT is -1 times the value above
            MUSAT =  - 1._jprb * MUSAT
      
            CALL INT_PHASE_FN(MUSAT, MUSUN, RELAZI, ZMINPHADIFF,                    &
                              cld_opt_param%pha(j,lay,:), cld_opt_param%cosphangle, &
                              cld_opt_param%iphangle, PHASINT)

            transmission_scatt_ir%AZPHDOCLS(J, lay, 1) = PHASINT
            transmission_scatt_ir%AZPHDOTOT(J, lay) = transmission_scatt_ir%AZPHDOTOT(J, lay) + &
                                                    & PHASINT * transmission_scatt_ir%OPDPS(j,lay)
          ENDIF
        ELSE
        DO lctyp = 1, ncldtyp
          IF (ircld%CLDTYP(lctyp, lay, ipf) /= 0) THEN
            ITYP  = ircld%CLDTYP(lctyp, lay, ipf)
            ICONF = ITYP
!---------------Compute cloud  optical parameters ----------------------------------------
            IF (ityp <= 5_jpim) THEN
!-----------------------------------------------------------------------------------------
!                 For water clouds use stored optical parameters
!-----------------------------------------------------------------------------------------
              transmission_scatt_ir%OPDPACLS(J, lay, ityp) =                                                       &
                & profiles(IPF)%cloud(Ityp, lay) * coef_scatt_ir%CONFAC(ICONF) * optp%optpwcl(ityp)%abs(ich, 1) *  &
                & raytracing%LTICK(nlayers + 1 - lay, IPF)
              transmission_scatt_ir%OPDPA(J, lay)          =      &
                & transmission_scatt_ir%OPDPA(J, lay) + transmission_scatt_ir%OPDPACLS(J, lay, ityp)
              transmission_scatt_ir%OPDPSCLS(J, lay, ityp) =  +                                                    &
                & profiles(IPF)%cloud(Ityp, lay) * coef_scatt_ir%CONFAC(ICONF) * optp%optpwcl(ityp)%sca(ich, 1) *  &
                & raytracing%LTICK(nlayers + 1 - lay, IPF)
              transmission_scatt_ir%OPDPS(J, lay)          =      &
                & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
              transmission_scatt_ir%GPARCLS(J, lay, ityp)  = optp%optpwcl(ityp)%bpr(ich, 1)
              transmission_scatt_ir%GPARTOT(J, lay)        = transmission_scatt_ir%GPARTOT(J, lay) +      &
                & transmission_scatt_ir%GPARCLS(J, lay, ityp) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
            ELSE
!-----------------------------------------------------------------------------------------
!                 For ice clouds optical parameters are computed using regression
!                 coefficients
!-----------------------------------------------------------------------------------------
                IF( ish .LE. 2_JPIM ) THEN
                  transmission_scatt_ir%OPDPACLS(J, lay, ityp) = profiles(IPF)%cloud(Ityp, lay) * &
                    & (optp%optpicl(ish)%abs(ich, 1) + optp%optpicl(ish)%abs(ich, 2) * aux%dg(lay, ipf) + &
                    & optp%optpicl(ish)%abs(ich, 3) / aux%dg(lay, ipf) + &
                    & optp%optpicl(ish)%abs(ich, 4) / aux%dg(lay, ipf) ** 2) * &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF)
              transmission_scatt_ir%OPDPA(J, lay)          =      &
                & transmission_scatt_ir%OPDPA(J, lay) + transmission_scatt_ir%OPDPACLS(J, lay, ityp)
                  transmission_scatt_ir%OPDPSCLS(J, lay, ityp) = profiles(IPF)%cloud(Ityp, lay) * &
                    & (optp%optpicl(ish)%sca(ich, 1) + optp%optpicl(ish)%sca(ich, 2) * aux%dg(lay, ipf) + &
                    & optp%optpicl(ish)%sca(ich, 3) / aux%dg(lay, ipf) + &
                    & optp%optpicl(ish)%sca(ich, 4) / aux%dg(lay, ipf) ** 2) * &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF)
              transmission_scatt_ir%OPDPS(J, lay)          =      &
                & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
              transmission_scatt_ir%GPARCLS(J, lay, ityp)  =  + (                                     &
                & optp%optpicl(ish)%bpr(ich, 1) + optp%optpicl(ish)%bpr(ich, 2) * aux%dg(lay, ipf) +  &
                & optp%optpicl(ish)%bpr(ich, 3) * aux%dg(lay, ipf) ** 2 +                             &
                & optp%optpicl(ish)%bpr(ich, 4) * aux%dg(lay, ipf) ** 3)
              transmission_scatt_ir%GPARTOT(J, lay)        = transmission_scatt_ir%GPARTOT(J, lay) +      &
                & transmission_scatt_ir%GPARCLS(J, lay, ityp) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
                ELSE
! ATTENTION MODIFIER LE NIVEAU DE TEMPERATURE
                  CALL rttov_baran_calc_icloptpar (optp, ich, &
                       & profiles(IPF)%t(lay), profiles(IPF)%cloud(Ityp, lay), &
                       & abso, sca, bpr, asym)
                  transmission_scatt_ir%OPDPACLS(J, lay, ityp) = abso * raytracing%LTICK(nlayers + 1 - lay, IPF)
                  transmission_scatt_ir%OPDPA(J, lay)          = &
                     & transmission_scatt_ir%OPDPA(J, lay) + transmission_scatt_ir%OPDPACLS(J, lay, ityp)
                  transmission_scatt_ir%OPDPSCLS(J, lay, ityp) = sca * raytracing%LTICK(nlayers + 1 - lay, IPF)
                  transmission_scatt_ir%OPDPS(J, lay)          = &
                     & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
                  transmission_scatt_ir%GPARCLS(J, lay, ityp)  = bpr
                  transmission_scatt_ir%GPARTOT(J, lay)        = transmission_scatt_ir%GPARTOT(J, lay) +      &
                    & transmission_scatt_ir%GPARCLS(J, lay, ityp) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)

            ENDIF
      
              ENDIF

!---------------If solar radiation is present,compute the azimuthally averaged------------
!               value of the phase function for the given value of the viewing------------
!               angle and solar zenith angle.
!-----------------------------------------------------------------------------------------
              IF (solar(j)) THEN
!-----------------If ice clouds are present the phase function for for the current value
!                 of the effective generalized diameter is obtained by linear
!                 interpolation and then the azimuthally averaged value is computed
!----------------------------------------------------------------------------------------
              IF (ITYP == 6_jpim) THEN
                  IF( ish .LE. 2_JPIM ) THEN
                    ich1 = coef_scatt_ir%icl_pha_index(ich)
                DO k = 1, coef_scatt_ir%fmv_icl_comp - 1
                  IF (aux%dg(lay, ipf) >= coef_scatt_ir%fmv_icl_dg(k, ish) .AND.      &
                    & aux%dg(lay, ipf) <= coef_scatt_ir%fmv_icl_dg(k + 1, ish)) THEN
                    deltap     = (optp%optpicl(ish)%PHA(ICH1, k + 1, :) - optp%optpicl(ish)%PHA(ICH1, k, :))
                    DELTADG    = (coef_scatt_ir%fmv_icl_dg(k + 1, ish) - coef_scatt_ir%fmv_icl_dg(k, ish))
                    phasice(:) = optp%optpicl(ish)%PHA(ICH1, k, :) +      &
                      & deltap(:) * (aux%dg(lay, ipf) - coef_scatt_ir%fmv_icl_dg(k, ish)) / DELTADG
                    EXIT
                  ENDIF
                ENDDO
                  ELSE
                    CALL RTTOV_BARAN_CALC_PHASE( ASYM, PHANGLE, PHASICE)

                  ENDIF
!-----------------------Average phase function for the upward scattered solar beam----------
                MUSAT   = 1._jprb / raytracing%PATHSAT(lay, ipf)
                MUSUN   =  - 1._jprb / raytracing%PATHSUN(lay, ipf)
                  ZMINPHADIFF = 1._jprb / (coef_scatt_ir%fmv_icl_ph_val_min * deg2rad)

                  CALL INT_PHASE_FN(MUSAT, MUSUN, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                    PHASICE, coef_scatt_ir%fmv_icl_ph_val_cos, &
                                    coef_scatt_ir%ifmv_icl_ph_val, PHASINT)

                  transmission_scatt_ir%AZPHUPCLS(J, lay, ityp) = PHASINT
                transmission_scatt_ir%AZPHUPTOT(J, lay) = transmission_scatt_ir%AZPHUPTOT(J, lay) +      &
                  & transmission_scatt_ir%AZPHUPCLS(J, lay, ityp) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
!---------------------Average phase function for the downward scattered solar beam--------
                  MUSAT = -1._JPRB * MUSAT

                  CALL INT_PHASE_FN(MUSAT, MUSUN, RELAZI, ZMINPHADIFF,         &
                                    PHASICE, coef_scatt_ir%fmv_icl_ph_val_cos, &
                                    coef_scatt_ir%ifmv_icl_ph_val, PHASINT)

                  transmission_scatt_ir%AZPHDOCLS(J, lay, ityp) = PHASINT
                transmission_scatt_ir%AZPHDOTOT(J, lay) = transmission_scatt_ir%AZPHDOTOT(J, lay) +      &
                  & transmission_scatt_ir%AZPHDOCLS(J, lay, ityp) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
              ELSE
!-----------------------------------------------------------------------------------------
!                     Water clouds
!-----------------------------------------------------------------------------------------
!---------------------Average phase function for the upward scattered solar beam----------
                  ich1 = coef_scatt_ir%wcl_pha_index(ich)
                MUSAT   = 1._jprb / raytracing%PATHSAT(lay, ipf)
                MUSUN   =  - 1._jprb / raytracing%PATHSUN(lay, ipf)
                  ZMINPHADIFF = 1._jprb / (coef_scatt_ir%fmv_wcl_ph_val_min * deg2rad)

                  CALL INT_PHASE_FN(MUSAT, MUSUN, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                    optp%optpwcl(ityp)%PHA(ICH1,1,:),  &
                                    coef_scatt_ir%fmv_wcl_ph_val_cos,  &
                                    coef_scatt_ir%ifmv_wcl_ph_val, PHASINT)

                  transmission_scatt_ir%AZPHUPCLS(J, lay, ityp) = PHASINT
                transmission_scatt_ir%AZPHUPTOT(J, lay) = transmission_scatt_ir%AZPHUPTOT(J, lay) +      &
                  & transmission_scatt_ir%AZPHUPCLS(J, lay, ityp) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
!---------------------Average phase function for the downward scattered solar beam--------
                  MUSAT = -1._JPRB * MUSAT

                  CALL INT_PHASE_FN(MUSAT, MUSUN, RELAZI, ZMINPHADIFF, &
                                    optp%optpwcl(ityp)%PHA(ICH1,1,:),  &
                                    coef_scatt_ir%fmv_wcl_ph_val_cos,  &
                                    coef_scatt_ir%ifmv_wcl_ph_val, PHASINT)

                  transmission_scatt_ir%AZPHDOCLS(J, lay, ityp) = PHASINT
                transmission_scatt_ir%AZPHDOTOT(J, lay) = transmission_scatt_ir%AZPHDOTOT(J, lay) +      &
                  & transmission_scatt_ir%AZPHDOCLS(J, lay, ityp) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
                ENDIF ! ityp
              ENDIF ! solar(j)
          ENDIF
        ENDDO
        ENDIF ! user_cld_opt_param
        IF (transmission_scatt_ir%OPDPS(J, lay) /= 0._JPRB) THEN
          transmission_scatt_ir%GPAR(J, lay) =      &
            & transmission_scatt_ir%GPARTOT(J, lay) / transmission_scatt_ir%OPDPS(J, lay)
        ENDIF
        transmission_scatt_ir%OPDPCLDLA(J, lay) = transmission_scatt_ir%OPDPA(J, lay) + &
          & transmission_scatt_ir%GPAR(J, lay) * transmission_scatt_ir%OPDPS(J, lay)
        OPDPCLDL(J, lay)                        =      &
          & transmission_scatt_ir%OPDPCLDLA(J, lay) * raytracing%PATHSAT(lay, ipf) * coef%ff_gam(ICH)
        IF (solar(j)) THEN
          IF (transmission_scatt_ir%OPDPS(J, lay) /= 0._JPRB) THEN
            transmission_scatt_ir%AZPHUP(J, lay) =      &
              & transmission_scatt_ir%AZPHUPTOT(J, lay) / transmission_scatt_ir%OPDPS(J, lay)
            transmission_scatt_ir%AZPHDO(J, lay) =      &
              & transmission_scatt_ir%AZPHDOTOT(J, lay) / transmission_scatt_ir%OPDPS(J, lay)
          ENDIF
          OPDPCLDLSUN(J, lay) = transmission_scatt_ir%OPDPCLDLA(J, lay) * &
                              & (raytracing%PATHSAT(lay, ipf) + raytracing%PATHSUN(lay, ipf)) * coef%ff_gam(ICH)
        ENDIF
      ENDDO ! layers
    ENDDO ! channels
  ENDIF ! addclouds

!-----Compute optical parameters for each stream------------------------------------------
  transmission_scatt_ir_stream%SSA = 0._jprb
  DO J = 1, nchannels
    ICH = chanprof(J)%chan
    IPF = chanprof(J)%prof
    DO ISTREAM = 0, ircld%NSTREAM(IPF)
      IF (ISTREAM == 0) THEN
        IF (opts%rt_ir%addaerosl) THEN
          OPD = 0._jprb
          OPDSUN = 0._jprb
          transmission_scatt_ir_stream%OPDPAC(ISTREAM, J, 1)    = 0._jprb
          transmission_scatt_ir_stream%OPDPACSUN(ISTREAM, J, 1) = 0._jprb
          DO lay = 1, nlayers
            lev = lay + 1
            IF (solar(j)) THEN
              transmission_scatt_ir_stream%AZPHACUP(ISTREAM, J, lay)   = transmission_scatt_ir%AZPHAERUPA(J, lay)
              transmission_scatt_ir_stream%AZPHACDO(ISTREAM, J, lay)   = transmission_scatt_ir%AZPHAERDOA(J, lay)
              transmission_scatt_ir_stream%OPDPABS(ISTREAM, J, lay)    = transmission_scatt_ir%OPDPAAER(J, lay) * &
                & (raytracing%PATHSAT(lay, ipf) + raytracing%PATHSUN(lay, ipf)) * coef%ff_gam(ICH)
              transmission_scatt_ir_stream%OPDPSCA(ISTREAM, J, lay)    = transmission_scatt_ir%OPDPSAER(J, lay) * &
                & (raytracing%PATHSAT(lay, ipf) + raytracing%PATHSUN(lay, ipf)) * coef%ff_gam(ICH)
              transmission_scatt_ir_stream%OPDPACLSUN(ISTREAM, J, lay) = OPDPAERLSUN(J, lay)
              OPDSUN = OPDSUN + transmission_scatt_ir_stream%OPDPACLSUN(ISTREAM, J, lay)
              transmission_scatt_ir_stream%OPDPACSUN(ISTREAM, J, lev)  = OPDSUN
            ENDIF
            transmission_scatt_ir_stream%OPDPACL(ISTREAM, J, lay) = OPDPAERL(J, lay)
            OPD = OPD + transmission_scatt_ir_stream%OPDPACL(ISTREAM, J, lay)
            transmission_scatt_ir_stream%OPDPAC(ISTREAM, J, lev)  = OPD
          ENDDO ! layers
        ELSE IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir_stream%OPDPACLSUN(ISTREAM, J, :) = 0._jprb
          transmission_scatt_ir_stream%OPDPACSUN(ISTREAM, J, :)  = 0._jprb
          transmission_scatt_ir_stream%OPDPACL(ISTREAM, J, :)    = 0._jprb
          transmission_scatt_ir_stream%OPDPAC(ISTREAM, J, :)     = 0._jprb
          transmission_scatt_ir_stream%AZPHACUP(ISTREAM, J, :)   = 0._jprb
          transmission_scatt_ir_stream%AZPHACDO(ISTREAM, J, :)   = 0._jprb
          IF (solar(j)) THEN
            transmission_scatt_ir_stream%OPDPABS(ISTREAM, J, :)    = 0._jprb
            transmission_scatt_ir_stream%OPDPSCA(ISTREAM, J, :)    = 0._jprb
          ENDIF
        ENDIF ! opts%rt_ir%addaerosl
      ELSE
        IF (opts%rt_ir%addclouds) THEN
          OPD = 0._jprb
          OPDSUN = 0._jprb
          transmission_scatt_ir_stream%OPDPAC(ISTREAM, J, 1)    = 0._jprb
          transmission_scatt_ir_stream%OPDPACSUN(ISTREAM, J, 1) = 0._jprb
          DO lay = 1, nlayers
            lev = lay + 1
            IF (solar(j)) THEN
              IF ((ircld%ICLDARR(ISTREAM, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +      &
                & transmission_scatt_ir%OPDPSAER(J, lay)) /= 0) THEN
                transmission_scatt_ir_stream%AZPHACUP(ISTREAM, J, lay) =                                  &
                  & transmission_scatt_ir%AZPHAERUPA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / ( &
                  & ircld%ICLDARR(ISTREAM, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +              &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) +                                             &
                  & transmission_scatt_ir%AZPHUP(J, lay) * transmission_scatt_ir%OPDPS(J, lay) *          &
                  & ircld%ICLDARR(ISTREAM, lay, ipf) / (                                                  &
                  & ircld%ICLDARR(ISTREAM, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +              &
                  & transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_stream%AZPHACDO(ISTREAM, J, lay) =                                  &
                  & transmission_scatt_ir%AZPHAERDOA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / ( &
                  & ircld%ICLDARR(ISTREAM, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +              &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) +                                             &
                  & transmission_scatt_ir%AZPHDO(J, lay) * transmission_scatt_ir%OPDPS(J, lay) *          &
                  & ircld%ICLDARR(ISTREAM, lay, ipf) / (                                                  &
                  & ircld%ICLDARR(ISTREAM, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +              &
                  & transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_stream%OPDPABS(ISTREAM, J, lay)  = (transmission_scatt_ir%OPDPAAER(J, lay) +      &
                  & ircld%ICLDARR(ISTREAM, lay, ipf) * transmission_scatt_ir%OPDPA(J, lay)) *                           &
                  & (raytracing%PATHSAT(lay, ipf) + raytracing%PATHSUN(lay, ipf)) * coef%ff_gam(ICH)
                transmission_scatt_ir_stream%OPDPSCA(ISTREAM, J, lay)  = (transmission_scatt_ir%OPDPSAER(J, lay) +      &
                  & ircld%ICLDARR(ISTREAM, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay)) *                           &
                  & (raytracing%PATHSAT(lay, ipf) + raytracing%PATHSUN(lay, ipf)) * coef%ff_gam(ICH)
              ELSE
                transmission_scatt_ir_stream%AZPHACUP(ISTREAM, J, lay) = 0._jprb
                transmission_scatt_ir_stream%AZPHACDO(ISTREAM, J, lay) = 0._jprb
                transmission_scatt_ir_stream%OPDPABS(ISTREAM, J, lay)  = 0._jprb
                transmission_scatt_ir_stream%OPDPSCA(ISTREAM, J, lay)  = 0._jprb
              ENDIF
              transmission_scatt_ir_stream%OPDPACLSUN(ISTREAM, J, lay) =      &
                & OPDPCLDLSUN(J, lay) * ircld%ICLDARR(ISTREAM, lay, ipf) + OPDPAERLSUN(J, lay)
              OPDSUN = OPDSUN + transmission_scatt_ir_stream%OPDPACLSUN(ISTREAM, J, lay)
              transmission_scatt_ir_stream%OPDPACSUN(ISTREAM, J, lev)  = OPDSUN
            ENDIF
            transmission_scatt_ir_stream%OPDPACL(ISTREAM, J, lay) =      &
              & OPDPCLDL(J, lay) * ircld%ICLDARR(ISTREAM, lay, ipf) + OPDPAERL(J, lay)
            OPD = OPD + transmission_scatt_ir_stream%OPDPACL(ISTREAM, J, lay)
            transmission_scatt_ir_stream%OPDPAC(ISTREAM, J, lev)  = OPD
          ENDDO ! layers
        ENDIF ! opts%rt_ir%addclouds
      ENDIF ! istream == 0
    ENDDO ! istream
  ENDDO ! channels
 
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR', 1_jpim, ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE INT_PHASE_FN(MUSAT, MUSUN, RELAZI, ZMINPHADIFF, PHA, COSPHA, IPHA, PHASINT)
    ! Interpolate phase function to scattering angle
    REAL(KIND=JPRB),    INTENT(IN)  :: MUSAT, MUSUN, RELAZI
    REAL(KIND=JPRB),    INTENT(IN)  :: ZMINPHADIFF
    REAL(KIND=JPRB),    INTENT(IN)  :: PHA(:)
    REAL(KIND=JPRB),    INTENT(IN)  :: COSPHA(:)
    INTEGER(KIND=JPIM), INTENT(IN)  :: IPHA(:)
    REAL(KIND=JPRB),    INTENT(OUT) :: PHASINT

    INTEGER(KIND=JPIM) :: IKK, KK
    REAL(KIND=JPRB)    :: ZTMPX, SCATTANGLE, DELTAP, DELTA

    PHASINT = 0._JPRB
    ZTMPX   = SQRT((1._jprb - MUSAT ** 2) * (1._jprb - MUSUN ** 2))
    SCATTANGLE = MUSAT * MUSUN + ZTMPX * COS(RELAZI * DEG2RAD)
    IKK        = MAX(1_JPIM, INT(ACOS(SCATTANGLE) * ZMINPHADIFF, JPIM))
    KK         = IPHA(IKK) - 1_JPIM
    DELTAP     = PHA(KK + 1) - PHA(KK)
    DELTA      = COSPHA(KK) - COSPHA(KK + 1)
    PHASINT    = PHA(KK) + DELTAP * (COSPHA(KK) - SCATTANGLE) / DELTA

  END SUBROUTINE INT_PHASE_FN
  
END SUBROUTINE rttov_opdpscattir
