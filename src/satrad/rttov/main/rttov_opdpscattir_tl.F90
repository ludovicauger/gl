!     Compute Optical parameters for aerosols and clouds
SUBROUTINE rttov_opdpscattir_tl( &
            & nlayers,                         &
            & chanprof,                        &
            & opts,                            &
            & aux,                             &
            & aux_tl,                          &
            & profiles,                        &
            & profiles_tl,                     &
            & aer_opt_param,                   &
            & cld_opt_param,                   &
            & solar,                           &
            & coef,                            &
            & coef_scatt_ir,                   &
            & raytracing,                      &
            & raytracing_tl,                   &
            & transmission_scatt_ir,           &
            & transmission_scatt_ir_tl,        &
            & transmission_scatt_ir_stream,    &
            & transmission_scatt_ir_stream_tl, &
            & optp,                            &
            & ircld,                           &
            & ircld_tl)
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
!     1           30/07/2004   Marco Matricardi. ECMWF.
!     1.1         05/02/2007   Removed polarisation R Saunders
!     1.2         15/07/2009   User defined ToA. Layers distinct from levels (P.Rayer)
!     1.3         03/11/2009   Transmittances / optical depths on levels (A Geer)
!     1.4         02/12/2009   Fixed a number of bugs due to the wrong assumption that aerosol/cloud
!                              related quantities are defined on levels (thay are layer
!                              average quantities). Marco Matricardi
!     1.5         02/12/2009   Introduced multiple cloud types in a single layer. Pathsun, Pathsat and
!                              related quantities are now layer arrays (Marco Matricardi)
!     1.6         05/07/2010   Remove addsolar flag from profiles structure (J Hocking)
!     1.7         02/08/2010   Allow variable pressure levels (lgradp) (N Bormann)
!     1.8         14/12/2010   Use traj0_sta%solar array to flag channels for which solar calculations
!                              should be performed (J Hocking)
!
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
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
       & t00,     &
       & ti,      &
       & ncldtyp, &
       & phangle

!INTF_ON
  IMPLICIT NONE
  INTEGER(KIND=jpim)              , INTENT(IN)    :: nlayers
  TYPE(rttov_chanprof            ), INTENT(IN)    :: chanprof   (:)
  TYPE(rttov_options )            , INTENT(IN)    :: opts
  TYPE(profile_type              ), INTENT(IN)    :: profiles   (:)
  TYPE(profile_type              ), INTENT(IN)    :: profiles_tl(size(profiles))
  TYPE(rttov_opt_param), OPTIONAL , INTENT(IN)    :: aer_opt_param
  TYPE(rttov_opt_param), OPTIONAL , INTENT(IN)    :: cld_opt_param
  LOGICAL(KIND=jplm)              , INTENT(IN)    :: solar(size(chanprof))
  TYPE(profile_aux               ), INTENT(IN)    :: aux
  TYPE(profile_aux               ), INTENT(INOUT) :: aux_tl
  TYPE(rttov_coef                ), INTENT(IN)    :: coef
  TYPE(transmission_scatt_ir_type), INTENT(IN)    :: transmission_scatt_ir
  TYPE(transmission_scatt_ir_type), INTENT(INOUT) :: transmission_scatt_ir_tl
  TYPE(transmission_scatt_ir_type), INTENT(IN)    :: transmission_scatt_ir_stream
  TYPE(transmission_scatt_ir_type), INTENT(INOUT) :: transmission_scatt_ir_stream_tl
  TYPE(rttov_coef_scatt_ir       ), INTENT(IN)    :: coef_scatt_ir
  TYPE(rttov_optpar_ir           ), INTENT(IN)    :: optp
  TYPE(ircld_type),                 INTENT(IN)    :: ircld
  TYPE(ircld_type),                 INTENT(INOUT) :: ircld_tl
  TYPE(raytracing_type), INTENT(IN)    :: raytracing
  TYPE(raytracing_type), INTENT(INOUT) :: raytracing_tl
!INTF_END
!     End of subroutine arguments
#include "rttov_baran_calc_icloptpar_tl.intfb.h"
#include "rttov_baran_calc_phase_tl.intfb.h"

!       Local scalars:
  INTEGER(KIND=jpim) :: j, ich, ich1, i, ipf, ish, k, kk, ityp, iconf, iae
  INTEGER(KIND=jpim) :: lev, lay, lctyp
  INTEGER(KIND=jpim) :: ist
  REAL   (KIND=jprb) :: opd, opdsun
  REAL   (KIND=jprb) :: absch_tl
  REAL   (KIND=jprb) :: scach_tl
  REAL   (KIND=jprb) :: bparh_tl
  REAL   (KIND=jprb) :: afac
  REAL   (KIND=jprb) :: sfac
  REAL   (KIND=jprb) :: gfac
  REAL   (KIND=jprb) :: deltaice
  REAL   (KIND=jprb) :: delth
  REAL   (KIND=jprb) :: frach_tl
  REAL   (KIND=jprb) :: phasint_tl
  REAL   (KIND=jprb) :: musat_tl
  REAL   (KIND=jprb) :: musun_tl
  REAL   (KIND=jprb) :: musat
  REAL   (KIND=jprb) :: musun
  REAL   (KIND=jprb) :: frach
  REAL   (KIND=jprb) :: absch
  REAL   (KIND=jprb) :: scach
  REAL   (KIND=jprb) :: bparh
!       Local arrays:
  REAL   (KIND=jprb) :: opdpaerl   (size(chanprof), nlayers)
  REAL   (KIND=jprb) :: opdpcldl   (size(chanprof), nlayers)
  REAL   (KIND=jprb) :: opdpcldlsun(size(chanprof), nlayers)
  REAL   (KIND=jprb) :: opdpaerlsun(size(chanprof), nlayers)
  REAL   (KIND=jprb) :: pfac       (coef_scatt_ir%fmv_aer_ph)
  REAL   (KIND=jprb) :: phash      (coef_scatt_ir%fmv_aer_ph)
  REAL   (KIND=jprb) :: phash_tl   (coef_scatt_ir%fmv_aer_ph)
  REAL   (KIND=jprb) :: phasice    (coef_scatt_ir%fmv_icl_ph)
  REAL   (KIND=jprb) :: phasice_tl (coef_scatt_ir%fmv_icl_ph)
  REAL   (KIND=jprb) :: deltap     (coef_scatt_ir%fmv_icl_ph)
  REAL   (KIND=JPRB) :: ZMINPHADIFF, RELAZI
  INTEGER(KIND=jpim) :: nprofiles
  INTEGER(KIND=jpim) :: nchannels
  
  REAL(KIND=JPRB)  :: abso, abso_tl
  REAL(KIND=JPRB)  :: sca,  sca_tl
  REAL(KIND=JPRB)  :: bpr,  bpr_tl
  REAL(KIND=JPRB)  :: asym, asym_tl

  
  REAL   (KIND=JPRB) :: ZHOOK_HANDLE
!-----End of header-------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_TL', 0_jpim, ZHOOK_HANDLE)
  nprofiles   = size(profiles)
  nchannels   = size(chanprof)
  OPDPCLDL    = 0._jprb
  OPDPAERL    = 0._jprb
  OPDPCLDLSUN = 0._jprb
  OPDPAERLSUN = 0._jprb
!-----------------------------------------------------------------------------------------
!         1.   CALCULATE OPTICAL DEPTHS OF AEROSOLS
!-----------------------------------------------------------------------------------------
!-----Compute relative humidity-----------------------------------------------------------
  IF (opts%rt_ir%addaerosl .AND. .NOT. opts%rt_ir%user_aer_opt_param) THEN
    DO j = 1, nprofiles
      DO lay = 1, nlayers
        lev = lay + 1
        ircld_tl%tave(lay, j)     = (profiles_tl(j)%t(lev - 1) + profiles_tl(j)%t(lev)) / 2._jprb
        ircld_tl%wmixave(lay, j)  = (profiles_tl(j)%q(lev - 1) + profiles_tl(j)%q(lev)) / 2._jprb
        If(opts%interpolation%lgradp) ircld_tl%xpresave(lay, j) = &
                                  & (profiles_tl(j)%p(lev - 1) + profiles_tl(j)%p(lev)) / 2._jprb
!-----------Compute vater vapour partial pressure-----------------------------------------
        ircld_tl%ESW(lay, j)   = ircld_tl%TAVE(lay, j) * ircld%ESW(lay, j) * &
                               & 17.502_jprb * (T00 - 32.19_jprb) / (ircld%TAVE(lay, j) - 32.19_jprb) ** 2
        ircld_tl%ESI(lay, j)   = ircld_tl%TAVE(lay, j) * ircld%ESI(lay, j) * &
                               & 22.587_jprb * (T00 + 0.7_jprb) / (ircld%TAVE(lay, j) + 0.7_jprb) ** 2
        IF (ircld%TAVE(lay, j) > T00) THEN
          ircld_tl%PPV(lay, j) = ircld_tl%ESW(lay, j)! Water phase
        ELSE IF (ircld%TAVE(lay, j) > TI .AND. ircld%TAVE(lay, j) <= T00) THEN
          ircld_tl%PPV(lay, j) =                                                                             &
            & ircld_tl%ESI(lay, j) + ircld_tl%ESW(lay, j) * ((ircld%TAVE(lay, j) - TI) / (T00 - TI)) ** 2 -  &
            & ircld_tl%ESI(lay, j) * ((ircld%TAVE(lay, j) - TI) / (T00 - TI)) ** 2 +                         &
            & ircld_tl%TAVE(lay, j) * (ircld%ESW(lay, j) - ircld%ESI(lay, j)) * 2 *                          &
            & ((ircld%TAVE(lay, j) - TI) / (T00 - TI) ** 2)! Mixed phase
        ELSE IF (ircld%TAVE(lay, j) <= TI) THEN
          ircld_tl%PPV(lay, j) = ircld_tl%ESI(lay, j)! Ice phase
        ENDIF
        ircld_tl%PPV(lay, j)  = ircld_tl%PPV(lay, j) / 100._jprb
!-----------------------------------------------------------------------------------------
! layer average relative humidity
        aux_tl%RELHUM(lay, j) = ircld_tl%wmixave(lay, j) * 100._jprb *                                      &
          & 1e-6_jprb * 0.622_jprb * ircld%xpresave(lay, j)                                                 &
          &  / (ircld%PPV(lay, j) * (0.622_jprb + ircld%wmixave(lay, j) * 1e-6_jprb * 0.622_jprb)) -        &
          & ircld_tl%wmixave(lay, j) * 100._jprb * (1e-6_jprb * 0.622_jprb) ** 2 * ircld%xpresave(lay, j) * &
          & ircld%wmixave(lay, j) * ircld%PPV(lay, j) /                                                     &
          & (ircld%PPV(lay, j) * (0.622_jprb + ircld%wmixave(lay, j) * 1.e-6_jprb * 0.622_jprb)) ** 2 -     &
          & ircld_tl%PPV(lay, j) * 100._jprb * ircld%wmixave(lay, j) * 1.e-6_jprb * 0.622_jprb *            &
          & ircld%xpresave(lay, j) * (0.622_jprb + ircld%wmixave(lay, j) * 1.e-6_jprb * 0.622_jprb) /       &
          & (ircld%PPV(lay, j) * (0.622_jprb + ircld%wmixave(lay, j) * 1e-6_jprb * 0.622_jprb)) ** 2
        IF(opts%interpolation%lgradp) aux_tl%RELHUM(lay, j) = aux_tl%RELHUM(lay, j) +                       &
          &   100._jprb * ircld%wmixave(lay, j) * 1.e-6_jprb * 0.622_jprb * ircld_tl%xpresave(lay, j) /     &
          &   (ircld%ppv(lay, j) * (0.622_jprb + ircld%wmixave(lay, j) * 1.e-6_jprb * 0.622_jprb))
        IF (aux%RELHUMREF(lay, j) > 99._jprb) THEN
          aux_tl%RELHUM(lay, j) = 0._jprb
        ENDIF
      ENDDO ! layers
    ENDDO ! profiles
  ENDIF ! opts%rt_ir%addaerosl
!-----------------------------------------------------------------------------------------
  IF (opts%rt_ir%addaerosl .OR. opts%rt_ir%addclouds) THEN
    transmission_scatt_ir_tl%OPDPAAER(:,:)    = 0._jprb
    transmission_scatt_ir_tl%OPDPSAER(:,:)    = 0._jprb
    transmission_scatt_ir_tl%azphaerupa(:,:)  = 0._jprb
    transmission_scatt_ir_tl%azphaerdoa(:,:)  = 0._jprb
  ENDIF

  IF (opts%rt_ir%addaerosl) THEN
    transmission_scatt_ir_tl%OPDPAERLA(:,:)   = 0._jprb
    transmission_scatt_ir_tl%GPARAERA(:,:)    = 0._jprb
    transmission_scatt_ir_tl%GPARAER(:,:)     = 0._jprb
    transmission_scatt_ir_tl%azphaerup(:,:)   = 0._jprb
    transmission_scatt_ir_tl%azphaerdo(:,:)   = 0._jprb

    DO j = 1, nchannels
      ich = chanprof(J)%chan
      ipf = chanprof(J)%prof
      RELAZI  = profiles(ipf)%azangle - profiles(ipf)%sunazangle
      DO lay = 1, nlayers
        
        IF (opts%rt_ir%user_aer_opt_param) THEN
          ! Input optical parameters are static

          transmission_scatt_ir_tl%OPDPAAER(J, lay) = aer_opt_param%abs(j,lay) * &
                                                      raytracing_tl%LTICK(nlayers + 1 - lay, IPF)
          transmission_scatt_ir_tl%OPDPSAER(J, lay) = aer_opt_param%sca(j,lay) * &
                                                      raytracing_tl%LTICK(nlayers + 1 - lay, IPF)
          transmission_scatt_ir_tl%GPARAERA(J, lay) = aer_opt_param%sca(j,lay) * &
                                                      aer_opt_param%bpr(j,lay) * &
                                                      raytracing_tl%LTICK(nlayers + 1 - lay, IPF)

          IF (solar(j)) THEN
!-------------Average phase function for the upward scattered solar beam------------------
            MUSAT       = 1._jprb / raytracing%pathsat(lay, ipf)
            MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
            MUSAT_TL    =  - raytracing_tl%pathsat(lay, ipf) / raytracing%pathsat(lay, ipf) ** 2
            MUSUN_TL    = raytracing_tl%pathsun(lay, ipf) / raytracing%pathsun(lay, ipf) ** 2
            ZMINPHADIFF = 1._jprb / (aer_opt_param%minphadiff * deg2rad)

            CALL INT_PHASE_FN_TL(MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                 aer_opt_param%pha(j,lay,:), aer_opt_param%cosphangle, &
                                 aer_opt_param%iphangle, PHASINT_TL)

            transmission_scatt_ir_tl%azphaerup(j, lay) = transmission_scatt_ir_tl%azphaerup(j, lay) + &
              & PHASINT_TL * aer_opt_param%sca(j,lay) * raytracing%LTICK(nlayers + 1 - lay, ipf) +    &
              & raytracing_tl%LTICK(nlayers + 1 - lay, ipf) * aer_opt_param%sca(j,lay) *              &
              & transmission_scatt_ir%phasintupref(j, lay, 1)
!-------------Average phase function for the downward scattered solar beam------
            MUSAT    = -1._jprb * MUSAT
            MUSAT_TL = -1._jprb * MUSAT_TL

            CALL INT_PHASE_FN_TL(MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, RELAZI, ZMINPHADIFF, &
                                 aer_opt_param%pha(j,lay,:), aer_opt_param%cosphangle,  &
                                 aer_opt_param%iphangle, PHASINT_TL)

            transmission_scatt_ir_tl%azphaerdo(j, lay) = transmission_scatt_ir_tl%azphaerdo(j, lay) + &
              & PHASINT_TL * aer_opt_param%sca(j,lay) * raytracing%LTICK(nlayers + 1 - lay, ipf) +    &
              & raytracing_tl%ltick(nlayers + 1 - lay, ipf) * aer_opt_param%sca(j,lay) *              &
              & transmission_scatt_ir%phasintdoref(j, lay, 1)
          ENDIF
        ELSE
          DO i = 1, aux%iaernum(lay, ipf)
            iae = aux%iaertyp(I, lay, ipf)
            IF (coef_scatt_ir%fmv_aer_rh(iae) /= 1) THEN
!---------------Interpolate scattering parameters to actual value of relative humidity------
              DO k = 1, coef_scatt_ir%fmv_aer_rh(iae) - 1
                IF (aux%relhum(lay, ipf) >= optp%optpaer(iae)%fmv_aer_rh_val(k) .AND.      &
                  & aux%relhum(lay, ipf) <= optp%optpaer(iae)%fmv_aer_rh_val(k + 1)) THEN
                  delth    = (optp%optpaer(iae)%fmv_aer_rh_val(K + 1) - optp%optpaer(iae)%fmv_aer_rh_val(K))
                  frach_tl = aux_tl%relhum(lay, ipf)
                  afac     = (optp%optpaer(iae)%abs(ich, k + 1) - optp%optpaer(iae)%abs(ich, k)) / delth
                  sfac     = (optp%optpaer(iae)%sca(ich, k + 1) - optp%optpaer(iae)%sca(ich, k)) / delth
                  gfac     = (optp%optpaer(iae)%bpr(ich, k + 1) - optp%optpaer(iae)%bpr(ich, k)) / delth
                  frach    = (aux%relhum(lay, ipf) - optp%optpaer(iae)%fmv_aer_rh_val(k))
                  absch    = optp%optpaer(iae)%abs(ich, k) + afac * frach
                  scach    = optp%optpaer(iae)%sca(ich, k) + sfac * frach
                  bparh    = optp%optpaer(iae)%bpr(ich, k) + gfac * frach
                  absch_tl = afac * frach_tl
                  scach_tl = sfac * frach_tl
                  bparh_tl = gfac * frach_tl
                  IF (solar(j)) THEN
                    ich1 = coef_scatt_ir%aer_pha_index(ich)
                    pfac(1:coef_scatt_ir%fmv_aer_ph) = (                                  &
                      & optp%optpaer(iae)%pha(ich1, K + 1, 1:coef_scatt_ir%fmv_aer_ph) -  &
                      & optp%optpaer(iae)%pha(ICH1, K, 1:coef_scatt_ir%fmv_aer_ph)) / delth
                    phash(1:coef_scatt_ir%fmv_aer_ph) = &
                      & optp%optpaer(iae)%pha(ICH1, K, 1:coef_scatt_ir%fmv_aer_ph) + &
                      & pfac(1:coef_scatt_ir%fmv_aer_ph) * frach
                    phash_tl(1:coef_scatt_ir%fmv_aer_ph) = pfac(1:coef_scatt_ir%fmv_aer_ph) * frach_tl
                  ENDIF
                  EXIT
                ENDIF
              ENDDO
            ELSE
              absch = optp%optpaer(iae)%abs(ich, 1)
              scach = optp%optpaer(iae)%sca(ich, 1)
              bparh = optp%optpaer(iae)%bpr(ich, 1)
              absch_tl = 0._jprb
              scach_tl = 0._jprb
              bparh_tl = 0._jprb
              IF (solar(j)) THEN
                ich1 = coef_scatt_ir%aer_pha_index(ich)
                phash(1:coef_scatt_ir%fmv_aer_ph) = optp%optpaer(iae)%pha(ich1, 1, 1:coef_scatt_ir%fmv_aer_ph)
                phash_tl(1:coef_scatt_ir%fmv_aer_ph) = 0._jprb
              ENDIF
            ENDIF
!-------------Compute optical parameters considering the contribution of------------------
!             all the aerosol components present in the layer
            transmission_scatt_ir_tl%opdpaaer(j, lay) = transmission_scatt_ir_tl%opdpaaer(j, lay) +              &
              & profiles_tl(ipf)%aerosols(iae, lay) * absch * raytracing%ltick(nlayers + 1 - lay, ipf) +         &
              & absch_tl * profiles(ipf)%aerosols(iae, lay) * raytracing%ltick(nlayers + 1 - lay, ipf) +         &
              & raytracing_tl%ltick(nlayers + 1 - lay, ipf) * absch * profiles(ipf)%aerosols(iae, lay)
            transmission_scatt_ir_tl%opdpsaer(j, lay) = transmission_scatt_ir_tl%opdpsaer(j, lay) +              &
              & profiles_tl(ipf)%aerosols(iae, lay) * scach * raytracing%ltick(nlayers + 1 - lay, ipf) +         &
              & scach_tl * profiles(ipf)%aerosols(iae, lay) * raytracing%ltick(nlayers + 1 - lay, ipf) +         &
              & raytracing_tl%ltick(nlayers + 1 - lay, ipf) * scach * profiles(ipf)%aerosols(iae, lay)
            transmission_scatt_ir_tl%gparaera(j, lay) = transmission_scatt_ir_tl%gparaera(j, lay) +              &
              & profiles_tl(ipf)%aerosols(iae, lay) * scach * bparh *                                            &
              & raytracing%ltick(nlayers + 1 - lay, ipf) +                                                       &
              & scach_tl * profiles(ipf)%aerosols(iae, lay) * raytracing%ltick(nlayers + 1 - lay, ipf) * bparh + &
              & raytracing_tl%ltick(nlayers + 1 - lay, ipf) * scach *                                            &
              & profiles(ipf)%aerosols(iae, lay) * bparh +                                                       &
              & bparh_tl * profiles(ipf)%aerosols(iae, lay) * raytracing%ltick(nlayers + 1 - lay, ipf) * scach
!-------------If solar radiation is present,compute the azimuthally averaged--------------
!             value of the phase function for the given value of the viewing--------------
!             angle and solar zenith angle.
            IF (solar(j)) THEN
              ich1 = coef_scatt_ir%aer_pha_index(ich)
!-------------Average phase function for the upward scattered solar beam------------------
              MUSAT       = 1._jprb / raytracing%pathsat(lay, ipf)
              MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
              MUSAT_TL    =  - raytracing_tl%pathsat(lay, ipf) / raytracing%pathsat(lay, ipf) ** 2
              MUSUN_TL    = raytracing_tl%pathsun(lay, ipf) / raytracing%pathsun(lay, ipf) ** 2
              ZMINPHADIFF = 1._jprb / (coef_scatt_ir%fmv_aer_ph_val_min * deg2rad)

              CALL INT_PHASE_FN_TL(MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                   PHASH, coef_scatt_ir%fmv_aer_ph_val_cos, &
                                   coef_scatt_ir%ifmv_aer_ph_val, PHASINT_TL, PHASH_TL)

              transmission_scatt_ir_tl%azphaerup(j, lay) = transmission_scatt_ir_tl%azphaerup(j, lay) +            &
                & profiles_tl(ipf)%aerosols(IAE, lay) * transmission_scatt_ir%phasintupref(j, lay, i) * scach *    &
                & raytracing%LTICK(nlayers + 1 - lay, ipf) +                                                       &
                & PHASINT_TL * profiles(ipf)%aerosols(iae, lay) * scach *                                          &
                & raytracing%LTICK(nlayers + 1 - lay, ipf) +                                                       &
                & scach_tl * profiles(ipf)%aerosols(iae, lay) * transmission_scatt_ir%phasintupref(j, lay, i) *    &
                & raytracing%LTICK(nlayers + 1 - lay, ipf) +                                                       &
                & raytracing_tl%LTICK(nlayers + 1 - lay, ipf) * scach * profiles(ipf)%aerosols(iae, lay) *         &
                & transmission_scatt_ir%phasintupref(j, lay, i)
!-------------Average phase function for the downward scattered solar beam------
              MUSAT    = -1._jprb * MUSAT
              MUSAT_TL = -1._jprb * MUSAT_TL

              CALL INT_PHASE_FN_TL(MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, RELAZI, ZMINPHADIFF, &
                                   PHASH, coef_scatt_ir%fmv_aer_ph_val_cos,               &
                                   coef_scatt_ir%ifmv_aer_ph_val, PHASINT_TL, PHASH_TL)

              transmission_scatt_ir_tl%azphaerdo(j, lay) = transmission_scatt_ir_tl%azphaerdo(j, lay) +            &
                & profiles_tl(ipf)%aerosols(IAE, lay) * transmission_scatt_ir%phasintdoref(j, lay, i) * scach *    &
                & raytracing%LTICK(nlayers + 1 - lay, ipf) +                                                       &
                & PHASINT_TL * profiles(ipf)%aerosols(IAE, lay) * scach *                                          &
                & raytracing%LTICK(nlayers + 1 - lay, ipf) +                                                       &
                & scach_tl * profiles(ipf)%aerosols(IAE, lay) * transmission_scatt_ir%phasintdoref(j, lay, i) *    &
                & raytracing%LTICK(nlayers + 1 - lay, ipf) +                                                       &
                & raytracing_tl%ltick(nlayers + 1 - lay, ipf) * scach * profiles(ipf)%aerosols(IAE, lay) *         &
                & transmission_scatt_ir%phasintdoref(j, lay, i)
            ENDIF
          ENDDO ! iaernum
        ENDIF ! opts%rt_ir%user_aer_opt_param
      ENDDO ! layers
!---------Compute final values for optical parameters-------------------------------------
      DO lay = 1, nlayers
        IF (transmission_scatt_ir%opdpsaer(j, lay) /= 0._jprb) THEN
          transmission_scatt_ir_tl%gparaer(j, lay) =                                                &
            & transmission_scatt_ir_tl%gparaera(j, lay) / transmission_scatt_ir%opdpsaer(J, lay) -  &
            & transmission_scatt_ir_tl%opdpsaer(j, lay) * transmission_scatt_ir%gparaera(J, lay) /  &
            & transmission_scatt_ir%opdpsaer(j, lay) ** 2
          IF (solar(j)) THEN
            transmission_scatt_ir_tl%azphaerupa(j, lay) =                                              &
              & transmission_scatt_ir_tl%azphaerup(j, lay) / transmission_scatt_ir%opdpsaer(j, lay) -  &
              & transmission_scatt_ir_tl%opdpsaer(j, lay) * transmission_scatt_ir%azphaerup(j, lay) /  &
              & transmission_scatt_ir%opdpsaer(j, lay) ** 2
            transmission_scatt_ir_tl%azphaerdoa(j, lay) =                                              &
              & transmission_scatt_ir_tl%azphaerdo(j, lay) / transmission_scatt_ir%opdpsaer(j, lay) -  &
              & transmission_scatt_ir_tl%opdpsaer(j, lay) * transmission_scatt_ir%azphaerdo(j, lay) /  &
              & transmission_scatt_ir%opdpsaer(J, lay) ** 2
          ENDIF
        ENDIF
        transmission_scatt_ir_tl%opdpaerla(j, lay) = transmission_scatt_ir_tl%opdpaaer(j, lay) +      &
          & transmission_scatt_ir_tl%opdpsaer(j, lay) * transmission_scatt_ir%gparaer(j, lay) +       &
          & transmission_scatt_ir_tl%gparaer(j, lay) * transmission_scatt_ir%opdpsaer(j, lay)
        opdpaerl(j, lay)                           =                                                        &
          & transmission_scatt_ir_tl%opdpaerla(j, lay) * raytracing%pathsat(lay, ipf) * coef%ff_gam(ich) +  &
          & raytracing_tl%pathsat(lay, ipf) * transmission_scatt_ir%opdpaerla(j, lay) * coef%ff_gam(ich)
        IF (solar(j)) THEN
          opdpaerlsun(j, lay) = transmission_scatt_ir_tl%opdpaerla(j, lay) *                                 &
            & (raytracing%pathsun(lay, ipf) + raytracing%pathsat(lay, ipf)) * coef%ff_gam(ich) +             &
            & raytracing_tl%pathsat(lay, ipf) * transmission_scatt_ir%opdpaerla(j, lay) * coef%ff_gam(ich) + &
            & raytracing_TL%pathsun(lay, ipf) * transmission_scatt_ir%opdpaerla(j, lay) * coef%ff_gam(ich)
        ENDIF
      ENDDO ! layers
    ENDDO ! channels
  ENDIF ! opts%rt_ir%addaerosl
!-------------------------------------------------------------------------------
!         2.   CALCULATE OPTICAL DEPTHS OF CLOUDS
!-------------------------------------------------------------------------------
  IF (opts%rt_ir%addclouds) THEN
    transmission_scatt_ir_tl%OPDPA(:,:)       = 0._jprb
    transmission_scatt_ir_tl%OPDPS(:,:)       = 0._jprb
!     transmission_scatt_ir_tl%OPDPACLS(:,:,:)  = 0._jprb
!     transmission_scatt_ir_tl%OPDPSCLS(:,:,:)  = 0._jprb
    transmission_scatt_ir_tl%GPAR(:,:)        = 0._jprb
    transmission_scatt_ir_tl%GPARTOT(:,:)     = 0._jprb
!     transmission_scatt_ir_tl%GPARCLS(:,:,:)   = 0._jprb
    transmission_scatt_ir_tl%azphupcls(:,:,:) = 0._jprb
    transmission_scatt_ir_tl%azphdocls(:,:,:) = 0._jprb
    transmission_scatt_ir_tl%azphuptot(:,:)   = 0._jprb
    transmission_scatt_ir_tl%azphdotot(:,:)   = 0._jprb

    DO j = 1, nchannels
      ich = chanprof(j)%chan
      ipf = chanprof(j)%prof
      ish = profiles(ipf)%ish
      RELAZI  = profiles(ipf)%azangle - profiles(ipf)%sunazangle
      DO lay = 1, nlayers
        transmission_scatt_ir_tl%azphup(j, lay) = 0._jprb
        transmission_scatt_ir_tl%azphdo(j, lay) = 0._jprb
!         transmission_scatt_ir_tl%OPDPA(j, lay)  = 0._jprb
!         transmission_scatt_ir_tl%OPDPS(j, lay)  = 0._jprb
!         transmission_scatt_ir_tl%GPAR(j, lay)   = 0._jprb

        IF (opts%rt_ir%user_cld_opt_param) THEN
          ! Input optical parameters are static

          transmission_scatt_ir_tl%OPDPA(j,lay) = cld_opt_param%abs(j,lay) * &
                                                & raytracing_tl%LTICK(nlayers + 1 - lay, IPF)
          transmission_scatt_ir_tl%OPDPS(j,lay) = cld_opt_param%sca(j,lay) * &
                                                & raytracing_tl%LTICK(nlayers + 1 - lay, IPF)
          transmission_scatt_ir_tl%GPARTOT(j,lay) = cld_opt_param%bpr(j,lay) * cld_opt_param%sca(j,lay) * &
                                                  & raytracing_tl%LTICK(nlayers + 1 - lay, IPF)
          IF (solar(j)) THEN
!-------------Average phase function for the upward scattered solar beam------------------
            MUSAT       = 1._jprb / raytracing%pathsat(lay, ipf)
            MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
            MUSAT_TL    =  - raytracing_tl%pathsat(lay, ipf) / raytracing%pathsat(lay, ipf) ** 2
            MUSUN_TL    = raytracing_tl%pathsun(lay, ipf) / raytracing%pathsun(lay, ipf) ** 2
            ZMINPHADIFF = 1._jprb / (cld_opt_param%minphadiff * deg2rad)

            CALL INT_PHASE_FN_TL(MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                 cld_opt_param%pha(j,lay,:), cld_opt_param%cosphangle, &
                                 cld_opt_param%iphangle, PHASINT_TL)

            ! AZPHUPCLS(:,:,1) is the direct PHASINT
            transmission_scatt_ir_tl%AZPHUPTOT(J, lay) = transmission_scatt_ir_tl%AZPHUPTOT(J, lay) +      &
                                                       & PHASINT_TL * transmission_scatt_ir%OPDPS(j,lay) + &
                                                       & transmission_scatt_ir%AZPHUPCLS(J, lay, 1) *      &
                                                       & transmission_scatt_ir_tl%OPDPS(j,lay)
!-------------Average phase function for the downward scattered solar beam------
            MUSAT    = -1._jprb * MUSAT
            MUSAT_TL = -1._jprb * MUSAT_TL

            CALL INT_PHASE_FN_TL(MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, RELAZI, ZMINPHADIFF, &
                                 cld_opt_param%pha(j,lay,:), cld_opt_param%cosphangle,  &
                                 cld_opt_param%iphangle, PHASINT_TL)

            ! AZPHDOCLS(:,:,1) is the direct PHASINT
            transmission_scatt_ir_tl%AZPHDOTOT(J, lay) = transmission_scatt_ir_tl%AZPHDOTOT(J, lay) +      &
                                                       & PHASINT_TL * transmission_scatt_ir%OPDPS(j,lay) + &
                                                       & transmission_scatt_ir%AZPHDOCLS(J, lay, 1) *      &
                                                       & transmission_scatt_ir_tl%OPDPS(j,lay)
          ENDIF
        ELSE
          DO lctyp = 1, ncldtyp
            IF (ircld%cldtyp(lctyp, lay, ipf) /= 0) THEN
              ityp  = ircld%cldtyp(lctyp, lay, ipf)
              iconf = ityp
!-----------------Compute cloud  optical parameters ----------------------------------------
              IF (ityp <= 5_jpim) THEN
!-----------------------------------------------------------------------------------------
!                   For water clouds use stored optical parameters
!-----------------------------------------------------------------------------------------
                transmission_scatt_ir_tl%opdpacls(J, lay, ityp) =                                             &
                  & profiles_tl(IPF)%cloud(Ityp, lay) * coef_scatt_ir%CONFAC(ICONF) *                         &
                  & optp%optpwcl(ityp)%abs(ich, 1) * raytracing%LTICK(nlayers + 1 - lay, IPF) +               &
                  & raytracing_tl%LTICK(nlayers + 1 - lay, IPF) * profiles(IPF)%cloud(Ityp, lay) *            &
                  & coef_scatt_ir%CONFAC(ICONF) * optp%optpwcl(ityp)%abs(ich, 1)
                transmission_scatt_ir_tl%OPDPA(J, lay)          =      &
                  & transmission_scatt_ir_tl%OPDPA(J, lay) + transmission_scatt_ir_tl%OPDPACLS(J, lay, ityp)
                transmission_scatt_ir_tl%opdpscls(j, lay, ityp) =                                             &
                  & profiles_tl(IPF)%cloud(Ityp, lay) * coef_scatt_ir%CONFAC(ICONF) *                         &
                  & optp%optpwcl(ityp)%sca(ich, 1) * raytracing%LTICK(nlayers + 1 - lay, IPF) +               &
                  & raytracing_tl%LTICK(nlayers + 1 - lay, IPF) * profiles(IPF)%cloud(Ityp, lay) *            &
                  & coef_scatt_ir%CONFAC(ICONF) * optp%optpwcl(ityp)%sca(ich, 1)
                transmission_scatt_ir_tl%OPDPS(J, lay)          =      &
                  & transmission_scatt_ir_tl%OPDPS(J, lay) + transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp)
                transmission_scatt_ir_tl%GPARCLS(J, lay, ityp)  = 0._jprb
                transmission_scatt_ir_tl%GPARTOT(J, lay)        = transmission_scatt_ir_tl%GPARTOT(J, lay) +        &
                  & transmission_scatt_ir_tl%GPARCLS(J, lay, ityp) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp) + &
                  & transmission_scatt_ir%GPARCLS(J, lay, ityp) * transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp)
              ELSE
!-----------------------------------------------------------------------------------------
!                   For ice clouds optical parameters are computed using regression
!                   coefficients
!-----------------------------------------------------------------------------------------
                IF( ish .LE. 2_JPIM ) THEN
                  transmission_scatt_ir_tl%OPDPACLS(J, lay, ityp) = profiles_tl(IPF)%cloud(Ityp, lay) * (     &
                    & optp%optpicl(ish)%abs(ich, 1) + optp%optpicl(ish)%abs(ich, 2) * aux%dg(lay, ipf) +      &
                    & optp%optpicl(ish)%abs(ich, 3) / aux%dg(lay, ipf) +                                      &
                    & optp%optpicl(ish)%abs(ich, 4) / aux%dg(lay, ipf) ** 2) *                                &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF) +                                              &
                    & aux_tl%dg(lay, ipf) * optp%optpicl(ish)%abs(ich, 2) * profiles(IPF)%cloud(Ityp, lay) *  &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF) -                                              &
                    & aux_tl%dg(lay, ipf) * optp%optpicl(ish)%abs(ich, 3) * profiles(IPF)%cloud(Ityp, lay) *  &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF) / aux%dg(lay, ipf) ** 2 -                      &
                    & aux_tl%dg(lay, ipf) * optp%optpicl(ish)%abs(ich, 4) * profiles(IPF)%cloud(Ityp, lay) *  &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF) * 2._jprb / aux%dg(lay, ipf) ** 3 +            &
                    & raytracing_tl%LTICK(nlayers + 1 - lay, IPF) * profiles(IPF)%cloud(Ityp, lay) * (        &
                    & optp%optpicl(ish)%abs(ich, 1) + optp%optpicl(ish)%abs(ich, 2) * aux%dg(lay, ipf) +      &
                    & optp%optpicl(ish)%abs(ich, 3) / aux%dg(lay, ipf) +                                      &
                    & optp%optpicl(ish)%abs(ich, 4) / aux%dg(lay, ipf) ** 2)
                  transmission_scatt_ir_tl%OPDPA(J, lay)          =      &
                    & transmission_scatt_ir_tl%OPDPA(J, lay) + transmission_scatt_ir_tl%OPDPACLS(J, lay, ityp)
                  transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp) = profiles_tl(IPF)%cloud(Ityp, lay) * (     &
                    & optp%optpicl(ish)%sca(ich, 1) + optp%optpicl(ish)%sca(ich, 2) * aux%dg(lay, ipf) +      &
                    & optp%optpicl(ish)%sca(ich, 3) / aux%dg(lay, ipf) +                                      &
                    & optp%optpicl(ish)%sca(ich, 4) / aux%dg(lay, ipf) ** 2) *                                &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF) +                                              &
                    & aux_tl%dg(lay, ipf) * optp%optpicl(ish)%sca(ich, 2) * profiles(IPF)%cloud(Ityp, lay) *  &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF) -                                              &
                    & aux_tl%dg(lay, ipf) * optp%optpicl(ish)%sca(ich, 3) * profiles(IPF)%cloud(Ityp, lay) *  &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF) / aux%dg(lay, ipf) ** 2 -                      &
                    & aux_tl%dg(lay, ipf) * optp%optpicl(ish)%sca(ich, 4) * profiles(IPF)%cloud(Ityp, lay) *  &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF) * 2._jprb / aux%dg(lay, ipf) ** 3 +            &
                    & raytracing_tl%LTICK(nlayers + 1 - lay, IPF) * profiles(IPF)%cloud(Ityp, lay) * (        &
                    & optp%optpicl(ish)%sca(ich, 1) + optp%optpicl(ish)%sca(ich, 2) * aux%dg(lay, ipf) +      &
                    & optp%optpicl(ish)%sca(ich, 3) / aux%dg(lay, ipf) +                                      &
                    & optp%optpicl(ish)%sca(ich, 4) / aux%dg(lay, ipf) ** 2)
                  transmission_scatt_ir_tl%OPDPS(J, lay)          =      &
                    & transmission_scatt_ir_tl%OPDPS(J, lay) + transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp)
                  transmission_scatt_ir_tl%GPARCLS(J, lay, ityp)  =      &
                    & aux_tl%dg(lay, ipf) * optp%optpicl(ish)%bpr(ich, 2) +                               &
                    & aux_tl%dg(lay, ipf) * 2._jprb * aux%dg(lay, ipf) * optp%optpicl(ish)%bpr(ich, 3) +  &
                    & aux_tl%dg(lay, ipf) * 3._jprb * aux%dg(lay, ipf) ** 2 * optp%optpicl(ish)%bpr(ich, 4)
                  transmission_scatt_ir_tl%GPARTOT(J, lay)        = transmission_scatt_ir_tl%GPARTOT(J, lay) + &
                    & transmission_scatt_ir_tl%GPARCLS(J, lay, ityp) * &
                    & transmission_scatt_ir%OPDPSCLS(J, lay, ityp) +   &
                    & transmission_scatt_ir%GPARCLS(J, lay, ityp) *    &
                    & transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp)
                ELSE
                  ! ATTENTION MODIFIER LE NIVEAU DE TEMPERATURE
                  CALL rttov_baran_calc_icloptpar_tl (optp, ich, &
                       & profiles(IPF)%t(lay), profiles(IPF)%cloud(Ityp, lay), &
                       & profiles_tl(IPF)%t(lay), profiles_tl(IPF)%cloud(Ityp, lay), &
                       & abso, sca, bpr, asym ,&
                       & abso_tl, sca_tl, bpr_tl, asym_tl)
                  transmission_scatt_ir_tl%OPDPACLS(J, lay, ityp) = &
                           & abso_tl * raytracing%LTICK(nlayers + 1 - lay, IPF) + &
                           & abso    * raytracing_tl%LTICK(nlayers + 1 - lay, IPF) 
                  transmission_scatt_ir_tl%OPDPA(J, lay)          =      &
                  & transmission_scatt_ir_tl%OPDPA(J, lay) + transmission_scatt_ir_tl%OPDPACLS(J, lay, ityp)
                  transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp) = &
                           & sca_tl * raytracing%LTICK(nlayers + 1 - lay, IPF) + &
                           & sca    * raytracing_tl%LTICK(nlayers + 1 - lay, IPF) 
                  transmission_scatt_ir_tl%OPDPS(J, lay)          =      &
                  & transmission_scatt_ir_tl%OPDPS(J, lay) + transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp)
                  transmission_scatt_ir_tl%GPARCLS(J, lay, ityp)  = bpr_tl
                  transmission_scatt_ir_tl%GPARTOT(J, lay)        = transmission_scatt_ir_tl%GPARTOT(J, lay) +      &
                  & transmission_scatt_ir_tl%GPARCLS(J, lay, ityp) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp) + &
                  & transmission_scatt_ir%GPARCLS(J, lay, ityp) * transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp)

                ENDIF
              ENDIF !ice/water
!-------------------If solar radiation is present,compute the azimuthally averaged----
!                   value of the phase function for the given value of the viewing----
!                   angle and solar zenith angle.
              IF (solar(j)) THEN
!-------------------If ice clouds are present the phase function for for the current value
!                   of the effective generalized diameter is obtained by linear
!                   interpolation and then the azimuthally averaged value is computed
!----------------------------------------------------------------------------------------
                IF (ITYP == 6_jpim) THEN
                  IF( ish .LE. 2_JPIM ) THEN
                    ich1 = coef_scatt_ir%icl_pha_index(ich)
                    DO k = 1, coef_scatt_ir%fmv_icl_comp - 1
                      IF (aux%dg(lay, ipf) >= coef_scatt_ir%fmv_icl_dg(k, ish) .AND.      &
                        & aux%dg(lay, ipf) <= coef_scatt_ir%fmv_icl_dg(k + 1, ish)) THEN
                        deltap       = (optp%optpicl(ish)%PHA(ICH1, k + 1, :) - optp%optpicl(ish)%PHA(ICH1, k, :))
                        DELTAICE     = (coef_scatt_ir%fmv_icl_dg(k + 1, ish) - coef_scatt_ir%fmv_icl_dg(k, ish))
                        phasice(:)   = optp%optpicl(ish)%PHA(ICH1, k, :) +      &
                          & deltap(:) * (aux%dg(lay, ipf) - coef_scatt_ir%fmv_icl_dg(k, ish)) / DELTAICE
                        DO kk = 1, coef_scatt_ir%fmv_icl_ph
                          phasice_tl(kk) = deltap(kk) * aux_tl%dg(lay, ipf) / DELTAICE
                        ENDDO
                        EXIT
                      ENDIF
                    ENDDO
                  ELSE
                    CALL RTTOV_BARAN_CALC_PHASE_TL( ASYM, ASYM_TL, PHANGLE, PHASICE, PHASICE_TL)
                  ENDIF
!-----------------------Average phase function for the upward scattered solar beam----------
                  MUSAT       = 1._jprb / raytracing%pathsat(lay, ipf)
                  MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
                  MUSAT_TL    =  - raytracing_tl%pathsat(lay, ipf) / raytracing%pathsat(lay, ipf) ** 2
                  MUSUN_TL    = raytracing_tl%pathsun(lay, ipf) / raytracing%pathsun(lay, ipf) ** 2
                  ZMINPHADIFF = 1._jprb / (coef_scatt_ir%fmv_icl_ph_val_min * deg2rad)

                  CALL INT_PHASE_FN_TL(MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                       PHASICE, coef_scatt_ir%fmv_icl_ph_val_cos, &
                                       coef_scatt_ir%ifmv_icl_ph_val, PHASINT_TL, PHASICE_TL)

                  transmission_scatt_ir_tl%AZPHUPCLS(J, lay, ityp) = PHASINT_TL
                  transmission_scatt_ir_tl%AZPHUPTOT(J, lay) = transmission_scatt_ir_tl%AZPHUPTOT(J, lay) +       &
                                                             & transmission_scatt_ir%AZPHUPCLS(J, lay, ityp) *    &
                                                             & transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp) +  &
                                                             & transmission_scatt_ir_tl%AZPHUPCLS(J, lay, ityp) * &
                                                             & transmission_scatt_ir%OPDPSCLS(J, lay, ityp)

!---------------------Average phase function for the downward scattered solar beam--------
                  MUSAT    = -1._jprb * MUSAT
                  MUSAT_TL = -1._jprb * MUSAT_TL

                  CALL INT_PHASE_FN_TL(MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, RELAZI, ZMINPHADIFF, &
                                       PHASICE, coef_scatt_ir%fmv_icl_ph_val_cos,             &
                                       coef_scatt_ir%ifmv_icl_ph_val, PHASINT_TL, PHASICE_TL)

                  transmission_scatt_ir_tl%AZPHDOCLS(J, lay, ityp) = PHASINT_TL
                  transmission_scatt_ir_tl%AZPHDOTOT(J, lay) = transmission_scatt_ir_tl%AZPHDOTOT(J, lay) +       &
                                                             & transmission_scatt_ir%AZPHDOCLS(J, lay, ityp) *    &
                                                             & transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp) +  &
                                                             & transmission_scatt_ir_tl%AZPHDOCLS(J, lay, ityp) * &
                                                             & transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
                ELSE
!-----------------------------------------------------------------------------------------
!                       Water clouds
!-----------------------------------------------------------------------------------------
                  ich1 = coef_scatt_ir%wcl_pha_index(ich)
!-----------------Average phase function for the upward scattered solar beam--------------
                  MUSAT       = 1._jprb / raytracing%pathsat(lay, ipf)
                  MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
                  MUSAT_TL    =  - raytracing_tl%pathsat(lay, ipf) / raytracing%pathsat(lay, ipf) ** 2
                  MUSUN_TL    = raytracing_tl%pathsun(lay, ipf) / raytracing%pathsun(lay, ipf) ** 2
                  ZMINPHADIFF = 1._jprb / (coef_scatt_ir%fmv_wcl_ph_val_min * deg2rad)

                  CALL INT_PHASE_FN_TL(MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                       optp%optpwcl(ityp)%PHA(ICH1,1,:), coef_scatt_ir%fmv_wcl_ph_val_cos, &
                                       coef_scatt_ir%ifmv_wcl_ph_val, PHASINT_TL)

                  transmission_scatt_ir_tl%AZPHUPCLS(J, lay, ityp) = PHASINT_TL
                  transmission_scatt_ir_tl%AZPHUPTOT(J, lay) = transmission_scatt_ir_tl%AZPHUPTOT(J, lay) +       &
                                                             & transmission_scatt_ir%AZPHUPCLS(J, lay, ityp) *    &
                                                             & transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp) +  &
                                                             & transmission_scatt_ir_tl%AZPHUPCLS(J, lay, ityp) * &
                                                             & transmission_scatt_ir%OPDPSCLS(J, lay, ityp)

!-----------------------Average phase function for the downward scattered solar beam------------
                  MUSAT    = -1._jprb * MUSAT
                  MUSAT_TL = -1._jprb * MUSAT_TL

                  CALL INT_PHASE_FN_TL(MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, RELAZI, ZMINPHADIFF,              &
                                       optp%optpwcl(ityp)%PHA(ICH1,1,:), coef_scatt_ir%fmv_wcl_ph_val_cos, &
                                       coef_scatt_ir%ifmv_wcl_ph_val, PHASINT_TL)

                  transmission_scatt_ir_tl%AZPHDOCLS(J, lay, ityp) = PHASINT_TL
                  transmission_scatt_ir_tl%AZPHDOTOT(J, lay) = transmission_scatt_ir_tl%AZPHDOTOT(J, lay) +       &
                                                             & transmission_scatt_ir%AZPHDOCLS(J, lay, ityp) *    &
                                                             & transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp) +  &
                                                             & transmission_scatt_ir_tl%AZPHDOCLS(J, lay, ityp) * &
                                                             & transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
                ENDIF !ityp
              ENDIF !solar
            ENDIF !cldtyp
          ENDDO !ncldtyp
        ENDIF ! user_cld_opt_param
        IF (transmission_scatt_ir%OPDPS(J, lay) /= 0._JPRB) THEN
          transmission_scatt_ir_tl%GPAR(J, lay) =                                               &
            & transmission_scatt_ir_tl%GPARTOT(J, lay) / transmission_scatt_ir%OPDPS(J, lay) -  &
            & transmission_scatt_ir_tl%OPDPS(J, lay) * transmission_scatt_ir%GPARTOT(J, lay) /  &
            & (transmission_scatt_ir%OPDPS(J, lay) ** 2)
        ENDIF
        transmission_scatt_ir_tl%opdpcldla(j, lay) = transmission_scatt_ir_tl%opdpa(j, lay) +      &
          & transmission_scatt_ir_tl%opdps(j, lay) * transmission_scatt_ir%gpar(J, lay) +          &
          & transmission_scatt_ir_tl%gpar(j, lay) * transmission_scatt_ir%opdps(J, lay)
        OPDPCLDL(J, lay)                           =                                                        &
          & transmission_scatt_ir_tl%opdpcldla(j, lay) * raytracing%pathsat(lay, ipf) * coef%ff_gam(ICH) +  &
          & raytracing_tl%pathsat(lay, ipf) * transmission_scatt_ir%opdpcldla(j, lay) * coef%ff_gam(ICH)
        IF (solar(j)) THEN
          IF (transmission_scatt_ir%OPDPS(J, lay) /= 0._JPRB) THEN
            transmission_scatt_ir_tl%AZPHUP(J, lay) =                                               &
              & transmission_scatt_ir_tl%AZPHUPTOT(J, lay) / transmission_scatt_ir%OPDPS(J, lay) -  &
              & transmission_scatt_ir%AZPHUPTOT(J, lay) * transmission_scatt_ir_tl%OPDPS(J, lay) /  &
              & (transmission_scatt_ir%OPDPS(J, lay) ** 2)
            transmission_scatt_ir_tl%AZPHDO(J, lay) =                                               &
              & transmission_scatt_ir_tl%AZPHDOTOT(J, lay) / transmission_scatt_ir%OPDPS(J, lay) -  &
              & transmission_scatt_ir%AZPHDOTOT(J, lay) * transmission_scatt_ir_tl%OPDPS(J, lay) /  &
              & (transmission_scatt_ir%OPDPS(J, lay) ** 2)
          ENDIF
          OPDPCLDLSUN(J, lay) = transmission_scatt_ir_tl%OPDPCLDLA(J, lay) *                                 &
            & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH) +             &
            & raytracing_tl%pathsat(lay, ipf) * transmission_scatt_ir%OPDPCLDLA(J, lay) * coef%ff_gam(ICH) + &
            & raytracing_tl%pathsun(lay, ipf) * transmission_scatt_ir%OPDPCLDLA(J, lay) * coef%ff_gam(ICH)
        ENDIF
      ENDDO !nlayers
    ENDDO !nchannels
  ENDIF !opts%rt_ir%addclouds
!-----Compute optical parameters for each stream--------------------------------
  transmission_scatt_ir_stream_tl%SSA = 0._jprb
  DO j = 1, nchannels
    ich = chanprof(J)%chan
    ipf = chanprof(J)%prof
    DO ist = 0, ircld%nstream(ipf)
      IF (ist == 0) THEN
        IF (opts%rt_ir%addaerosl) THEN
          OPD = 0._jprb
          OPDSUN = 0._jprb
          transmission_scatt_ir_stream_tl%OPDPAC(IST, J, 1)    = 0._jprb
          transmission_scatt_ir_stream_tl%OPDPACSUN(IST, J, 1) = 0._jprb
          DO lay = 1, nlayers
            lev = lay + 1
            IF (solar(j)) THEN
              transmission_scatt_ir_stream_tl%azphacup(ist, j, lay)   = transmission_scatt_ir_tl%azphaerupa(j, lay)
              transmission_scatt_ir_stream_tl%azphacdo(ist, j, lay)   = transmission_scatt_ir_tl%azphaerdoa(j, lay)
              transmission_scatt_ir_stream_tl%opdpabs(ist, j, lay)    = transmission_scatt_ir_tl%opdpaaer(j, lay) * &
                & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH) +                &
                & raytracing_tl%pathsat(lay, ipf) * transmission_scatt_ir%OPDPAAER(J, lay) * coef%ff_gam(ICH) +     &
                & raytracing_tl%pathsun(lay, ipf) * transmission_scatt_ir%OPDPAAER(J, lay) * coef%ff_gam(ICH)
              transmission_scatt_ir_stream_tl%opdpsca(ist, j, lay)    = transmission_scatt_ir_tl%opdpsaer(j, lay) * &
                & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH) +                &
                & raytracing_tl%pathsat(lay, ipf) * transmission_scatt_ir%opdpsaer(j, lay) * coef%ff_gam(ICH) +     &
                & raytracing_tl%pathsun(lay, ipf) * transmission_scatt_ir%opdpsaer(j, lay) * coef%ff_gam(ICH)
              transmission_scatt_ir_stream_tl%opdpaclsun(ist, j, lay) = opdpaerlsun(j, lay)
              opdsun = opdsun + transmission_scatt_ir_stream_tl%OPDPACLSUN(IST, J, lay)
              transmission_scatt_ir_stream_tl%OPDPACSUN(IST, J, lev)  = OPDSUN
            ENDIF
            transmission_scatt_ir_stream_tl%OPDPACL(IST, J, lay) = OPDPAERL(J, lay)
            OPD = OPD + transmission_scatt_ir_stream_tl%OPDPACL(IST, J, lay)
            transmission_scatt_ir_stream_tl%opdpac(ist, j, lev)  = OPD
          ENDDO ! layers
        ELSE IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir_stream_tl%opdpaclsun(ist, j, :) = 0._jprb
          transmission_scatt_ir_stream_tl%OPDPACSUN(IST, J, :)  = 0._jprb
          transmission_scatt_ir_stream_tl%OPDPACL(IST, J, :)    = 0._jprb
          transmission_scatt_ir_stream_tl%opdpac(ist, j, :)     = 0._jprb
          transmission_scatt_ir_stream_tl%azphacup(ist, j, :)   = 0._jprb
          transmission_scatt_ir_stream_tl%azphacdo(ist, j, :)   = 0._jprb
          IF (solar(j)) THEN
            transmission_scatt_ir_stream_tl%opdpabs(ist, j, :)    = 0._jprb
            transmission_scatt_ir_stream_tl%opdpsca(ist, j, :)    = 0._jprb
          ENDIF
        ENDIF ! opts%rt_ir%addaerosl
      ELSE
        IF (opts%rt_ir%addclouds) THEN
          opd = 0._jprb
          opdsun = 0._jprb
          transmission_scatt_ir_stream_tl%OPDPAC(IST, J, 1)    = 0._jprb
          transmission_scatt_ir_stream_tl%OPDPACSUN(IST, J, 1) = 0._jprb
          DO lay = 1, nlayers
            lev = lay + 1
            IF (solar(j)) THEN
              IF ((ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +      &
                & transmission_scatt_ir%OPDPSAER(J, lay)) /= 0._jprb) THEN
                transmission_scatt_ir_stream_tl%AZPHACUP(IST, J, lay) =                                       &
                  & transmission_scatt_ir_tl%AZPHAERUPA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (  &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) +                                                 &
                  & transmission_scatt_ir_tl%OPDPSAER(J, lay) * transmission_scatt_ir%AZPHAERUPA(J, lay) / (  &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) -                                                 &
                  & transmission_scatt_ir_tl%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) *                   &
                  & transmission_scatt_ir%AZPHAERUPA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (     &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2 -                                            &
                  & transmission_scatt_ir_tl%OPDPSAER(J, lay) * transmission_scatt_ir%AZPHAERUPA(J, lay) *    &
                  & transmission_scatt_ir%OPDPSAER(J, lay) / (                                                &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2 +                                            &
                  & transmission_scatt_ir_tl%AZPHUP(J, lay) * transmission_scatt_ir%OPDPS(J, lay) *           &
                  & ircld%ICLDARR(IST, lay, ipf) / (ircld%ICLDARR(IST, lay, ipf) *                            &
                  & transmission_scatt_ir%OPDPS(J, lay) +                                                     &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) +                                                 &
                  & transmission_scatt_ir_tl%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) *                   &
                  & transmission_scatt_ir%AZPHUP(J, lay) / (                                                  &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) -                                                 &
                  & transmission_scatt_ir_tl%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) *                   &
                  & transmission_scatt_ir%AZPHUP(J, lay) * transmission_scatt_ir%OPDPS(J, lay) / (            &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2 -                                            &
                  & transmission_scatt_ir_tl%OPDPSAER(J, lay) * transmission_scatt_ir%AZPHUP(J, lay) *        &
                  & transmission_scatt_ir%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) / (                    &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_stream_tl%AZPHACDO(IST, J, lay) =                                       &
                  & transmission_scatt_ir_tl%AZPHAERDOA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (  &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) +                                                 &
                  & transmission_scatt_ir_tl%OPDPSAER(J, lay) * transmission_scatt_ir%AZPHAERDOA(J, lay) / (  &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) -                                                 &
                  & transmission_scatt_ir_tl%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) *                   &
                  & transmission_scatt_ir%AZPHAERDOA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (     &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2 -                                            &
                  & transmission_scatt_ir_tl%OPDPSAER(J, lay) * transmission_scatt_ir%AZPHAERDOA(J, lay) *    &
                  & transmission_scatt_ir%OPDPSAER(J, lay) / (                                                &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2 +                                            &
                  & transmission_scatt_ir_tl%AZPHDO(J, lay) * transmission_scatt_ir%OPDPS(J, lay) *           &
                  & ircld%ICLDARR(IST, lay, ipf) / (ircld%ICLDARR(IST, lay, ipf) *                            &
                  & transmission_scatt_ir%OPDPS(J, lay) +                                                     &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) +                                                 &
                  & transmission_scatt_ir_tl%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) *                   &
                  & transmission_scatt_ir%AZPHDO(J, lay) / (                                                  &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) -                                                 &
                  & transmission_scatt_ir_tl%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) *                   &
                  & transmission_scatt_ir%AZPHDO(J, lay) * transmission_scatt_ir%OPDPS(J, lay) / (            &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2 -                                            &
                  & transmission_scatt_ir_tl%OPDPSAER(J, lay) * transmission_scatt_ir%AZPHDO(J, lay) *        &
                  & transmission_scatt_ir%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) / (                    &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                      &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_stream_tl%OPDPABS(IST, J, lay)  =                                            &
                  & raytracing_tl%pathsat(lay, ipf) * coef%ff_gam(ICH) * transmission_scatt_ir%OPDPAAER(J, lay) +  &
                  & raytracing_tl%pathsat(lay, ipf) * coef%ff_gam(ICH) * ircld%ICLDARR(IST, lay, ipf) *            &
                  & transmission_scatt_ir%OPDPA(J, lay) + transmission_scatt_ir_tl%OPDPAAER(J, lay) *              &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH) +             &
                  & transmission_scatt_ir_tl%OPDPA(J, lay) * ircld%ICLDARR(IST, lay, ipf) *                        &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH) +             &
                  & raytracing_tl%pathsun(lay, ipf) * coef%ff_gam(ICH) * transmission_scatt_ir%OPDPAAER(J, lay) +  &
                  & raytracing_tl%pathsun(lay, ipf) * coef%ff_gam(ICH) * ircld%ICLDARR(IST, lay, ipf) *            &
                  & transmission_scatt_ir%OPDPA(J, lay)
                transmission_scatt_ir_stream_tl%OPDPSCA(IST, J, lay)  =                                            &
                  & raytracing_tl%pathsat(lay, ipf) * coef%ff_gam(ICH) * transmission_scatt_ir%OPDPSAER(J, lay) +  &
                  & raytracing_tl%pathsat(lay, ipf) * coef%ff_gam(ICH) * ircld%ICLDARR(IST, lay, ipf) *            &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir_tl%OPDPSAER(J, lay) *              &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH) +             &
                  & transmission_scatt_ir_tl%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) *                        &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH) +             &
                  & raytracing_tl%pathsun(lay, ipf) * coef%ff_gam(ICH) * transmission_scatt_ir%OPDPSAER(J, lay) +  &
                  & raytracing_tl%pathsun(lay, ipf) * coef%ff_gam(ICH) * ircld%ICLDARR(IST, lay, ipf) *            &
                  & transmission_scatt_ir%OPDPS(J, lay)
              ELSE
                transmission_scatt_ir_stream_tl%AZPHACUP(IST, J, lay) = 0._jprb
                transmission_scatt_ir_stream_tl%AZPHACDO(IST, J, lay) = 0._jprb
                transmission_scatt_ir_stream_tl%OPDPSCA(IST, J, lay)  = 0._jprb
                transmission_scatt_ir_stream_tl%OPDPABS(IST, J, lay)  = 0._jprb
              ENDIF
              transmission_scatt_ir_stream_tl%OPDPACLSUN(IST, J, lay) =      &
                & OPDPCLDLSUN(J, lay) * ircld%ICLDARR(IST, lay, ipf) + OPDPAERLSUN(J, lay)
              OPDSUN = OPDSUN + transmission_scatt_ir_stream_tl%OPDPACLSUN(IST, J, lay)
              transmission_scatt_ir_stream_tl%OPDPACSUN(IST, J, lev)  = OPDSUN
            ENDIF
            transmission_scatt_ir_stream_tl%OPDPACL(IST, J, lay) =      &
              & OPDPCLDL(J, lay) * ircld%ICLDARR(IST, lay, ipf) + OPDPAERL(J, lay)
            OPD = OPD + transmission_scatt_ir_stream_tl%OPDPACL(IST, J, lay)
            transmission_scatt_ir_stream_tl%OPDPAC(IST, J, lev)  = OPD
          ENDDO ! layers
        ENDIF ! opts%rt_ir%addclouds
      ENDIF ! ist=0
    ENDDO ! istream
  ENDDO ! channels
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_TL', 1_jpim, ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE INT_PHASE_FN_TL(MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, RELAZI, ZMINPHADIFF, &
                             PHA, COSPHA, IPHA, PHASINT_TL, PHA_TL)
    ! Interpolate phase function to scattering angle
    ! PHA_TL may be omitted if the phase function is static
    REAL(KIND=JPRB),           INTENT(IN)  :: MUSAT, MUSAT_TL, MUSUN, MUSUN_TL, RELAZI
    REAL(KIND=JPRB),           INTENT(IN)  :: ZMINPHADIFF
    REAL(KIND=JPRB),           INTENT(IN)  :: PHA(:)
    REAL(KIND=JPRB),           INTENT(IN)  :: COSPHA(:)
    INTEGER(KIND=JPIM),        INTENT(IN)  :: IPHA(:)
    REAL(KIND=JPRB), OPTIONAL, INTENT(IN)  :: PHA_TL(:)
    REAL(KIND=JPRB),           INTENT(OUT) :: PHASINT_TL

    INTEGER(KIND=JPIM) :: IKK, KK
    REAL(KIND=JPRB)    :: ZTMPX, ZTMPX_TL
    REAL(KIND=JPRB)    :: SCATTANGLE, SCATTANGLE_TL, DELTAP, DELTAP_TL, DELTA

    PHASINT_TL = 0._JPRB

    ZTMPX = SQRT((1._jprb - MUSAT ** 2) * (1._jprb - MUSUN ** 2))
    IF (ABS(MUSAT) == 1._jprb .OR. ABS(MUSUN) == 1._jprb) THEN
      ZTMPX_TL = 0._jprb
    ELSE
      ZTMPX_TL = - ((1._jprb - MUSUN ** 2) * MUSAT * MUSAT_TL + &
                    (1._jprb - MUSAT ** 2) * MUSUN * MUSUN_TL) / ZTMPX
    ENDIF

    SCATTANGLE = MUSAT * MUSUN + ZTMPX * COS(RELAZI * DEG2RAD)
    SCATTANGLE_TL = MUSAT_TL * MUSUN + MUSAT * MUSUN_TL + ZTMPX_TL * COS(RELAZI * DEG2RAD)
    IKK        = MAX(1_JPIM, INT(ACOS(SCATTANGLE) * ZMINPHADIFF, JPIM))
    KK         = IPHA(IKK) - 1_JPIM
    DELTAP     = PHA(KK + 1) - PHA(KK)
    DELTA      = COSPHA(KK) - COSPHA(KK + 1)
    IF (PRESENT(PHA_TL)) THEN
      DELTAP_TL   = PHA_TL(KK + 1) - PHA_TL(KK)
      PHASINT_TL  = PHA_TL(KK) + DELTAP_TL * (COSPHA(KK) - SCATTANGLE) / DELTA - &
                                 DELTAP * SCATTANGLE_TL / DELTA
    ELSE
      PHASINT_TL  = - DELTAP * SCATTANGLE_TL / DELTA
    ENDIF

  END SUBROUTINE INT_PHASE_FN_TL

END SUBROUTINE rttov_opdpscattir_tl
