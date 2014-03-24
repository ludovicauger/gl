!     Set up aerosols optical parameters for a climatological profile
SUBROUTINE rttov_opdpscattir_ad( &
            & nlayers,                         &
            & chanprof,                        &
            & opts,                            &
            & aux,                             &
            & aux_ad,                          &
            & profiles,                        &
            & profiles_ad,                     &
            & aer_opt_param,                   &
            & cld_opt_param,                   &
            & solar,                           &
            & coef,                            &
            & coef_scatt_ir,                   &
            & raytracing,                      &
            & raytracing_ad,                   &
            & transmission_scatt_ir,           &
            & transmission_scatt_ir_ad,        &
            & transmission_scatt_ir_stream,    &
            & transmission_scatt_ir_stream_ad, &
            & optp,                            &
            & ircld,                           &
            & ircld_ad)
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
!
!     Owner:
!     EUMETSAT
!
!     History:
!     Version      Date        Comment
!     1           01/6/2004    Marco Matricardi. ECMWF.
!     1.1         05/02/2007   Removed polarisation index R Saunders
!     1.2         11/10/2007   iaernum & iaertyp in profile_aux
!     1.3         15/08/2009   User defined ToA. Layers distinct from levels (P.Rayer)
!     1.4         03/11/2009   Transmittances / optical depths on levels (A Geer)
!     1.5         02/12/2009   Fixed a number of bugs due to the wrong assumption that aerosol/cloud
!                              related quantities are defined on levels (thay are layer
!                              average quantities). Marco Matricardi
!     1.6         02/12/2009   Introduced multiple cloud types in a single layer. Pathsun, Pathsat and
!                              related quantities are now layer arrays (Marco Matricardi)
!     1.7         05/07/2010   Remove addsolar flag from profiles structure (J Hocking)
!     1.8         02/08/2010   Allow variable pressure levels (lgradp) (N Bormann)
!     1.9         14/12/2010   Use traj0_sta%solar array to flag channels for which solar calculations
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
  TYPE(profile_type              ), INTENT(INOUT) :: profiles_ad(size(profiles))
  TYPE(rttov_opt_param), OPTIONAL , INTENT(IN)    :: aer_opt_param
  TYPE(rttov_opt_param), OPTIONAL , INTENT(IN)    :: cld_opt_param
  LOGICAL(KIND=jplm)              , INTENT(IN)    :: solar(size(chanprof))
  TYPE(profile_aux               ), INTENT(IN)    :: aux
  TYPE(profile_aux               ), INTENT(INOUT) :: aux_ad
  TYPE(rttov_coef                ), INTENT(IN)    :: coef
  TYPE(transmission_scatt_ir_type), INTENT(IN)    :: transmission_scatt_ir
  TYPE(transmission_scatt_ir_type), INTENT(INOUT) :: transmission_scatt_ir_ad
  TYPE(transmission_scatt_ir_type), INTENT(IN)    :: transmission_scatt_ir_stream
  TYPE(transmission_scatt_ir_type), INTENT(INOUT) :: transmission_scatt_ir_stream_ad
  TYPE(rttov_coef_scatt_ir       ), INTENT(IN)    :: coef_scatt_ir
  TYPE(rttov_optpar_ir           ), INTENT(IN)    :: optp
  TYPE(ircld_type                ), INTENT(IN)    :: ircld
  TYPE(ircld_type                ), INTENT(INOUT) :: ircld_ad
  TYPE(raytracing_type           ), INTENT(IN)    :: raytracing
  TYPE(raytracing_type           ), INTENT(INOUT) :: raytracing_ad
!INTF_END
!     End of subroutine arguments
#include "rttov_baran_calc_icloptpar.intfb.h"
#include "rttov_baran_calc_phase.intfb.h"
#include "rttov_baran_calc_icloptpar_ad.intfb.h"
#include "rttov_baran_calc_phase_ad.intfb.h"

!       Local scalars:
  INTEGER(KIND=jpim) :: j, ich, ich1, i, ipf, ish, k, kk, ityp, iconf, iae
  INTEGER(KIND=jpim) :: lev, lay, lctyp
  INTEGER(KIND=jpim) :: ist
  REAL   (KIND=jprb) :: opd, opdsun
  REAL   (KIND=jprb) :: absch_ad
  REAL   (KIND=jprb) :: scach_ad
  REAL   (KIND=jprb) :: bparh_ad
  REAL   (KIND=jprb) :: afac
  REAL   (KIND=jprb) :: sfac
  REAL   (KIND=jprb) :: gfac
  REAL   (KIND=jprb) :: deltaice
  REAL   (KIND=jprb) :: delth
  REAL   (KIND=jprb) :: frach_ad
  REAL   (KIND=jprb) :: phasint_ad
  REAL   (KIND=jprb) :: musat_ad
  REAL   (KIND=jprb) :: musun_ad
  REAL   (KIND=jprb) :: musat
  REAL   (KIND=jprb) :: musun
  REAL   (KIND=jprb) :: frach
  REAL   (KIND=jprb) :: absch
  REAL   (KIND=jprb) :: scach
  REAL   (KIND=jprb) :: bparh
  REAL   (KIND=jprb) :: ZMINPHADIFF, RELAZI
!       Local arrays:
  REAL   (KIND=jprb) :: opdpaerl   (size(chanprof), nlayers)
  REAL   (KIND=jprb) :: opdpcldl   (size(chanprof), nlayers)
  REAL   (KIND=jprb) :: opdpcldlsun(size(chanprof), nlayers)
  REAL   (KIND=jprb) :: opdpaerlsun(size(chanprof), nlayers)
  REAL   (KIND=jprb) :: pfac       (coef_scatt_ir%fmv_aer_ph)
  REAL   (KIND=jprb) :: phash      (coef_scatt_ir%fmv_aer_ph)
  REAL   (KIND=jprb) :: phash_ad   (coef_scatt_ir%fmv_aer_ph)
  REAL   (KIND=jprb) :: phasice    (coef_scatt_ir%fmv_icl_ph)
  REAL   (KIND=jprb) :: phasice_ad (coef_scatt_ir%fmv_icl_ph)
  REAL   (KIND=jprb) :: deltap     (coef_scatt_ir%fmv_icl_ph)
  INTEGER(KIND=jpim) :: nprofiles
  INTEGER(KIND=jpim) :: nchannels
  
  REAL(KIND=JPRB)  :: abso, abso_ad
  REAL(KIND=JPRB)  :: sca,  sca_ad
  REAL(KIND=JPRB)  :: bpr,  bpr_ad
  REAL(KIND=JPRB)  :: asym, asym_ad

  REAL   (KIND=JPRB) :: ZHOOK_HANDLE
!-----End of header-----------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_AD', 0_jpim, ZHOOK_HANDLE)
  nprofiles        = size(profiles)
  nchannels        = size(chanprof)
  OPD              = 0._jprb
  OPDSUN           = 0._jprb
  FRACH_AD         = 0._jprb
  ABSCH_AD         = 0._jprb
  SCACH_AD         = 0._jprb
  BPARH_AD         = 0._jprb
  PHASINT_AD       = 0._jprb
  MUSAT_AD         = 0._jprb
  MUSUN_AD         = 0._jprb
  PHASH_AD         = 0._jprb
  PHASICE_AD       = 0._jprb
  opdpaerl(:,:)    = 0._jprb
  opdpaerlsun(:,:) = 0._jprb
  opdpcldl(:,:)    = 0._jprb
  opdpcldlsun(:,:) = 0._jprb
  abso_ad          = 0._jprb
  sca_ad           = 0._jprb
  bpr_ad           = 0._jprb
  asym_ad          = 0._jprb

  ! transmission_scatt_ir_ad and transmission_scatt_ir_stream_ad are initialised in rttov_ad

!-----Compute optical parameters for each stream------------------------------------------
  DO j = nchannels, 1,  - 1
    ich = chanprof(j)%chan
    ipf = chanprof(j)%prof
    DO ist = ircld%nstream(ipf), 0,  - 1
      IF (ist == 0) THEN
        IF (opts%rt_ir%addaerosl) THEN
          DO lay = nlayers, 1,  - 1
            lev = lay + 1
            opd = opd + transmission_scatt_ir_stream_ad%opdpac(IST, J, lev)
            transmission_scatt_ir_stream_ad%opdpacl(ist, j, lay) =      &
              & transmission_scatt_ir_stream_ad%opdpacl(ist, j, lay) + opd
            opdpaerl(j, lay)                                     =      &
              & opdpaerl(j, lay) + transmission_scatt_ir_stream_ad%opdpacl(ist, j, lay)
            IF (solar(j)) THEN
              opdsun = opdsun + transmission_scatt_ir_stream_ad%opdpacsun(ist, j, lev)
              transmission_scatt_ir_stream_ad%opdpaclsun(ist, j, lay) =      &
                & transmission_scatt_ir_stream_ad%opdpaclsun(ist, j, lay) + opdsun
              opdpaerlsun(j, lay)                                     =      &
                & opdpaerlsun(j, lay) + transmission_scatt_ir_stream_ad%opdpaclsun(ist, j, lay)
              transmission_scatt_ir_ad%opdpsaer(j, lay)               = transmission_scatt_ir_ad%opdpsaer(j, lay) + &
                & transmission_scatt_ir_stream_ad%opdpsca(ist, j, lay) *                                            &
                & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ich)
              raytracing_ad%pathsat(lay, ipf)                         = raytracing_ad%pathsat(lay, ipf) +          &
                & transmission_scatt_ir_stream_ad%opdpsca(ist, j, lay) * transmission_scatt_ir%opdpsaer(j, lay) *  &
                & coef%ff_gam(ich)
              raytracing_ad%pathsun(lay, ipf)                         = raytracing_ad%pathsun(lay, ipf) +          &
                & transmission_scatt_ir_stream_ad%opdpsca(ist, j, lay) * transmission_scatt_ir%opdpsaer(j, lay) *  &
                & coef%ff_gam(ich)
              transmission_scatt_ir_ad%opdpaaer(j, lay)               = transmission_scatt_ir_ad%opdpaaer(j, lay) + &
                & transmission_scatt_ir_stream_ad%opdpabs(ist, j, lay) *                                            &
                & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ich)
              raytracing_ad%pathsat(lay, ipf)                         = raytracing_ad%pathsat(lay, ipf) +          &
                & transmission_scatt_ir_stream_ad%opdpabs(ist, j, lay) * transmission_scatt_ir%opdpaaer(j, lay) *  &
                & coef%ff_gam(ich)
              raytracing_ad%pathsun(lay, ipf)                         = raytracing_ad%pathsun(lay, ipf) +          &
                & transmission_scatt_ir_stream_ad%opdpabs(ist, j, lay) * transmission_scatt_ir%opdpaaer(j, lay) *  &
                & coef%ff_gam(ich)
              transmission_scatt_ir_ad%azphaerdoa(j, lay)             =      &
                & transmission_scatt_ir_ad%azphaerdoa(j, lay) + transmission_scatt_ir_stream_ad%azphacdo(ist, j, lay)
              transmission_scatt_ir_ad%azphaerupa(j, lay)             =      &
                & transmission_scatt_ir_ad%azphaerupa(j, lay) + transmission_scatt_ir_stream_ad%azphacup(ist, j, lay)
            ENDIF
          ENDDO
          opd = 0._jprb
          opdsun = 0._jprb
          transmission_scatt_ir_stream_ad%opdpac(IST, J, 1)    = 0._jprb
          transmission_scatt_ir_stream_ad%opdpacsun(IST, J, 1) = 0._jprb
        ELSE IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir_stream_ad%opdpaclsun(ist, j, :) = 0._jprb
          transmission_scatt_ir_stream_ad%OPDPACSUN(IST, J, :)  = 0._jprb
          transmission_scatt_ir_stream_ad%OPDPACL(IST, J, :)    = 0._jprb
          transmission_scatt_ir_stream_ad%opdpac(ist, j, :)     = 0._jprb
          transmission_scatt_ir_stream_ad%azphacup(ist, j, :)   = 0._jprb
          transmission_scatt_ir_stream_ad%azphacdo(ist, j, :)   = 0._jprb
        ENDIF
      ELSE ! ist/=0
        IF (opts%rt_ir%addclouds) THEN
          DO lay = nlayers, 1,  - 1
            lev = lay + 1
            opd = opd + transmission_scatt_ir_stream_ad%opdpac(ist, j, lev)
            transmission_scatt_ir_stream_ad%opdpacl(ist, j, lay) =      &
              & transmission_scatt_ir_stream_ad%opdpacl(ist, j, lay) + opd
            opdpcldl(j, lay)                                     =      &
              & opdpcldl(j, lay) + transmission_scatt_ir_stream_ad%opdpacl(ist, j, lay) * ircld%icldarr(ist, lay, ipf)
            opdpaerl(j, lay)                                     =      &
              & opdpaerl(j, lay) + transmission_scatt_ir_stream_ad%opdpacl(ist, j, lay)
            IF (solar(j)) THEN
              opdsun = opdsun + transmission_scatt_ir_stream_ad%opdpacsun(ist, j, lev)
              transmission_scatt_ir_stream_ad%opdpaclsun(ist, j, lay) =      &
                & transmission_scatt_ir_stream_ad%opdpaclsun(ist, j, lay) + opdsun
              opdpcldlsun(j, lay)                                     = opdpcldlsun(j, lay) +      &
                & transmission_scatt_ir_stream_ad%opdpaclsun(ist, j, lay) * ircld%icldarr(ist, lay, ipf)
              opdpaerlsun(j, lay)                                     =      &
                & opdpaerlsun(j, lay) + transmission_scatt_ir_stream_ad%opdpaclsun(ist, j, lay)
              IF ((ircld%icldarr(ist, lay, ipf) * transmission_scatt_ir%opdps(j, lay) +      &
                & transmission_scatt_ir%opdpsaer(j, lay)) /= 0._jprb) THEN
                raytracing_ad%pathsun(lay, ipf)             = raytracing_ad%pathsun(lay, ipf) + &
                  & transmission_scatt_ir_stream_ad%OPDPSCA(IST, J, lay) * coef%ff_gam(ICH) *   &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay)
                raytracing_ad%pathsun(lay, ipf)             = raytracing_ad%pathsun(lay, ipf) +      &
                  & transmission_scatt_ir_stream_ad%OPDPSCA(IST, J, lay) * coef%ff_gam(ICH) *        &
                  & transmission_scatt_ir%OPDPSAER(J, lay)
                transmission_scatt_ir_ad%OPDPS(J, lay)      = transmission_scatt_ir_ad%OPDPS(J, lay) +      &
                  & transmission_scatt_ir_stream_ad%OPDPSCA(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *   &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH)
                transmission_scatt_ir_ad%OPDPSAER(J, lay)   = transmission_scatt_ir_ad%OPDPSAER(J, lay) +   &
                  & transmission_scatt_ir_stream_ad%OPDPSCA(IST, J, lay) *                                  &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH)
                raytracing_ad%pathsat(lay, ipf)             = raytracing_ad%pathsat(lay, ipf) +      &
                  & transmission_scatt_ir_stream_ad%OPDPSCA(IST, J, lay) * coef%ff_gam(ICH) *        &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay)
                raytracing_ad%pathsat(lay, ipf)             = raytracing_ad%pathsat(lay, ipf) +      &
                  & transmission_scatt_ir_stream_ad%OPDPSCA(IST, J, lay) * coef%ff_gam(ICH) *        &
                  & transmission_scatt_ir%OPDPSAER(J, lay)
                raytracing_ad%pathsun(lay, ipf)             = raytracing_ad%pathsun(lay, ipf) +      &
                  & transmission_scatt_ir_stream_ad%OPDPABS(IST, J, lay) * coef%ff_gam(ICH) *        &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPA(J, lay)
                raytracing_ad%pathsun(lay, ipf)             = raytracing_ad%pathsun(lay, ipf) +      &
                  & transmission_scatt_ir_stream_ad%OPDPABS(IST, J, lay) * coef%ff_gam(ICH) *        &
                  & transmission_scatt_ir%OPDPAAER(J, lay)
                transmission_scatt_ir_ad%OPDPA(J, lay)      = transmission_scatt_ir_ad%OPDPA(J, lay) +      &
                  & transmission_scatt_ir_stream_ad%OPDPABS(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *   &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH)
                transmission_scatt_ir_ad%OPDPAAER(J, lay)   = transmission_scatt_ir_ad%OPDPAAER(J, lay) +      &
                  & transmission_scatt_ir_stream_ad%OPDPABS(IST, J, lay) *                                     &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH)
                raytracing_ad%pathsat(lay, ipf)             = raytracing_ad%pathsat(lay, ipf) +      &
                  & transmission_scatt_ir_stream_ad%OPDPABS(IST, J, lay) * coef%ff_gam(ICH) *        &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPA(J, lay)
                raytracing_ad%pathsat(lay, ipf)             = raytracing_ad%pathsat(lay, ipf) +      &
                  & transmission_scatt_ir_stream_ad%OPDPABS(IST, J, lay) * coef%ff_gam(ICH) *        &
                  & transmission_scatt_ir%OPDPAAER(J, lay)
                transmission_scatt_ir_ad%OPDPSAER(J, lay)   = transmission_scatt_ir_ad%OPDPSAER(J, lay) -           &
                  & transmission_scatt_ir_stream_ad%AZPHACDO(IST, J, lay) * transmission_scatt_ir%AZPHDO(J, lay) *  &
                  & transmission_scatt_ir%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) / (                          &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                            &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_ad%OPDPS(J, lay)      = transmission_scatt_ir_ad%OPDPS(J, lay) -      &
                  & transmission_scatt_ir_stream_ad%AZPHACDO(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHDO(J, lay) * transmission_scatt_ir%OPDPS(J, lay) / (          &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                    &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_ad%OPDPS(J, lay)      = transmission_scatt_ir_ad%OPDPS(J, lay) +      &
                  & transmission_scatt_ir_stream_ad%AZPHACDO(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHDO(J, lay) / (                                                &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                    &
                  & transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_ad%AZPHDO(J, lay)     = transmission_scatt_ir_ad%AZPHDO(J, lay) +           &
                  & transmission_scatt_ir_stream_ad%AZPHACDO(IST, J, lay) * transmission_scatt_ir%OPDPS(J, lay) * &
                  & ircld%ICLDARR(IST, lay, ipf) / (ircld%ICLDARR(IST, lay, ipf) *                                &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_ad%OPDPSAER(J, lay)   = transmission_scatt_ir_ad%OPDPSAER(J, lay) -         &
                  & transmission_scatt_ir_stream_ad%AZPHACDO(IST, J, lay) *                                       &
                  & transmission_scatt_ir%AZPHAERDOA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (         &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                          &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_ad%OPDPS(J, lay)      = transmission_scatt_ir_ad%OPDPS(J, lay) -      &
                  & transmission_scatt_ir_stream_ad%AZPHACDO(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHAERDOA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (   &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                    &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_ad%OPDPSAER(J, lay)   = transmission_scatt_ir_ad%OPDPSAER(J, lay) +         &
                  & transmission_scatt_ir_stream_ad%AZPHACDO(IST, J, lay) *                                       &
                  & transmission_scatt_ir%AZPHAERDOA(J, lay) / ( ircld%ICLDARR(IST, lay, ipf) *                   &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_ad%AZPHAERDOA(J, lay) = transmission_scatt_ir_ad%AZPHAERDOA(J, lay) +       &
                  & transmission_scatt_ir_stream_ad%AZPHACDO(IST, J, lay) *                                       &
                  & transmission_scatt_ir%OPDPSAER(J, lay) / ( ircld%ICLDARR(IST, lay, ipf) *                     &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_ad%OPDPSAER(J, lay)   = transmission_scatt_ir_ad%OPDPSAER(J, lay) -           &
                  & transmission_scatt_ir_stream_ad%AZPHACUP(IST, J, lay) * transmission_scatt_ir%AZPHUP(J, lay) *  &
                  & transmission_scatt_ir%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) / (                          &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                            &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_ad%OPDPS(J, lay)      = transmission_scatt_ir_ad%OPDPS(J, lay) -      &
                  & transmission_scatt_ir_stream_ad%AZPHACUP(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHUP(J, lay) * transmission_scatt_ir%OPDPS(J, lay) / (          &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                    &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_ad%OPDPS(J, lay)      = transmission_scatt_ir_ad%OPDPS(J, lay) +      &
                  & transmission_scatt_ir_stream_ad%AZPHACUP(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHUP(J, lay) / (                                                &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                    &
                  & transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_ad%AZPHUP(J, lay)     = transmission_scatt_ir_ad%AZPHUP(J, lay) +           &
                  & transmission_scatt_ir_stream_ad%AZPHACUP(IST, J, lay) * transmission_scatt_ir%OPDPS(J, lay) * &
                  & ircld%ICLDARR(IST, lay, ipf) / (ircld%ICLDARR(IST, lay, ipf) *                                &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_ad%OPDPSAER(J, lay)   = transmission_scatt_ir_ad%OPDPSAER(J, lay) -   &
                  & transmission_scatt_ir_stream_ad%AZPHACUP(IST, J, lay) *                                 &
                  & transmission_scatt_ir%AZPHAERUPA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (   &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                    &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_ad%OPDPS(J, lay)      = transmission_scatt_ir_ad%OPDPS(J, lay) -      &
                  & transmission_scatt_ir_stream_ad%AZPHACUP(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHAERUPA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (   &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                    &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_ad%OPDPSAER(J, lay)   = transmission_scatt_ir_ad%OPDPSAER(J, lay) +   &
                  & transmission_scatt_ir_stream_ad%AZPHACUP(IST, J, lay) *                                 &
                  & transmission_scatt_ir%AZPHAERUPA(J, lay) / ( ircld%ICLDARR(IST, lay, ipf) *             &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_ad%AZPHAERUPA(J, lay) = transmission_scatt_ir_ad%AZPHAERUPA(J, lay) + &
                  & transmission_scatt_ir_stream_ad%AZPHACUP(IST, J, lay) *                                 &
                  & transmission_scatt_ir%OPDPSAER(J, lay) / ( ircld%ICLDARR(IST, lay, ipf) *               &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
              ELSE
                transmission_scatt_ir_stream_ad%AZPHACUP(IST, J, lay) = 0._jprb
                transmission_scatt_ir_stream_ad%AZPHACDO(IST, J, lay) = 0._jprb
                transmission_scatt_ir_stream_ad%OPDPSCA(IST, J, lay)  = 0._jprb
                transmission_scatt_ir_stream_ad%OPDPABS(IST, J, lay)  = 0._jprb
              ENDIF
            ENDIF
          ENDDO
          opd = 0._jprb
          opdsun = 0._jprb
          transmission_scatt_ir_stream_ad%opdpac(ist, j, 1)    = 0._jprb
          transmission_scatt_ir_stream_ad%opdpacsun(ist, j, 1) = 0._jprb
        ENDIF
      ENDIF ! ist
    ENDDO
  ENDDO
!-------------------------------------------------------------------------------
!         2.   CALCULATE OPTICAL DEPTHS OF CLOUDS
!-------------------------------------------------------------------------------
  IF (opts%rt_ir%addclouds) THEN
    DO j = nchannels, 1,  - 1
      ich = chanprof(j)%chan
      ipf = chanprof(j)%prof
      ish = profiles(ipf)%ish
      RELAZI  = profiles(ipf)%azangle - profiles(ipf)%sunazangle
      DO lay = nlayers, 1,  - 1
        IF (solar(j)) THEN
!---------------Compute cloud  optical parameters ----------------------------------------
          transmission_scatt_ir_ad%OPDPCLDLA(J, lay) = transmission_scatt_ir_ad%OPDPCLDLA(J, lay) +    &
            & OPDPCLDLSUN(J, lay) * (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH)
          raytracing_ad%pathsat(lay, ipf)            = raytracing_ad%pathsat(lay, ipf) +      &
            & OPDPCLDLSUN(J, lay) * transmission_scatt_ir%OPDPCLDLA(J, lay) * coef%ff_gam(ICH)
          raytracing_ad%pathsun(lay, ipf)            = raytracing_ad%pathsun(lay, ipf) +      &
            & OPDPCLDLSUN(J, lay) * transmission_scatt_ir%OPDPCLDLA(J, lay) * coef%ff_gam(ICH)
          IF (transmission_scatt_ir%OPDPS(J, lay) /= 0._JPRB) THEN
            transmission_scatt_ir_ad%AZPHUPTOT(J, lay) = transmission_scatt_ir_ad%AZPHUPTOT(J, lay) +  &
              & transmission_scatt_ir_ad%AZPHUP(J, lay) / transmission_scatt_ir%OPDPS(J, lay)
            transmission_scatt_ir_ad%OPDPS(J, lay)     = transmission_scatt_ir_ad%OPDPS(J, lay) -      &
              & transmission_scatt_ir_ad%AZPHUP(J, lay) * transmission_scatt_ir%AZPHUPTOT(J, lay) /    &
              & (transmission_scatt_ir%OPDPS(J, lay) ** 2)
            transmission_scatt_ir_ad%AZPHDOTOT(J, lay) = transmission_scatt_ir_ad%AZPHDOTOT(J, lay) +  &
              & transmission_scatt_ir_ad%AZPHDO(J, lay) / transmission_scatt_ir%OPDPS(J, lay)
            transmission_scatt_ir_ad%OPDPS(J, lay)     = transmission_scatt_ir_ad%OPDPS(J, lay) -      &
              & transmission_scatt_ir_ad%AZPHDO(J, lay) * transmission_scatt_ir%AZPHDOTOT(J, lay) /    &
              & (transmission_scatt_ir%OPDPS(J, lay) ** 2)
          ENDIF
        ENDIF
        transmission_scatt_ir_ad%OPDPCLDLA(J, lay) = transmission_scatt_ir_ad%OPDPCLDLA(J, lay) + &
          & OPDPCLDL(J, lay) * raytracing%pathsat(lay, ipf) * coef%ff_gam(ICH)
        raytracing_ad%pathsat(lay, ipf)            = raytracing_ad%pathsat(lay, ipf) +            &
          & OPDPCLDL(J, lay) * transmission_scatt_ir%OPDPCLDLA(J, lay) * coef%ff_gam(ICH)
        transmission_scatt_ir_ad%OPDPA(J, lay)     =      &
          & transmission_scatt_ir_ad%OPDPA(J, lay) + transmission_scatt_ir_ad%OPDPCLDLA(J, lay)
        transmission_scatt_ir_ad%OPDPS(J, lay)     = transmission_scatt_ir_ad%OPDPS(J, lay) +     &
          & transmission_scatt_ir_ad%OPDPCLDLA(J, lay) * transmission_scatt_ir%GPAR(J, lay)
        transmission_scatt_ir_ad%GPAR(J, lay)      = transmission_scatt_ir_ad%GPAR(J, lay) +      &
          & transmission_scatt_ir_ad%OPDPCLDLA(J, lay) * transmission_scatt_ir%OPDPS(J, lay)
        IF (transmission_scatt_ir%OPDPS(J, lay) /= 0._JPRB) THEN
          transmission_scatt_ir_ad%GPARTOT(J, lay) = transmission_scatt_ir_ad%GPARTOT(J, lay) +   &
            & transmission_scatt_ir_ad%GPAR(J, lay) / transmission_scatt_ir%OPDPS(J, lay)
          transmission_scatt_ir_ad%OPDPS(J, lay)   = transmission_scatt_ir_ad%OPDPS(J, lay) -     &
            & transmission_scatt_ir_ad%GPAR(J, lay) * transmission_scatt_ir%GPARTOT(J, lay) /     &
            & (transmission_scatt_ir%OPDPS(J, lay) ** 2)
        ENDIF
!              transmission_scatt_ir_ad%GPAR (J,lay)    = 0._jprb

        IF (opts%rt_ir%user_cld_opt_param) THEN
          ! Input optical parameters are static

          IF (solar(j)) THEN
!-------------Average phase function for the downward scattered solar beam------------------
            MUSAT       =  - 1._jprb / raytracing%pathsat(lay, ipf)
            MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
            ZMINPHADIFF = 1._jprb / (cld_opt_param%minphadiff * deg2rad)

            PHASINT_AD = PHASINT_AD + transmission_scatt_ir_ad%AZPHDOTOT(j, lay) * &
                       & cld_opt_param%sca(j,lay) * raytracing%LTICK(nlayers + 1 - lay, ipf)
            ! AZPHDOCLS(:,:,1) is the direct PHASINT
            raytracing_ad%LTICK(nlayers + 1 - lay, ipf) = raytracing_ad%LTICK(nlayers + 1 - lay, ipf) + &
                       & transmission_scatt_ir_ad%AZPHDOTOT(j, lay) * cld_opt_param%sca(j,lay) *        &
                       & transmission_scatt_ir%AZPHDOCLS(j, lay, 1)

            CALL INT_PHASE_FN_AD(MUSAT, MUSAT_AD, MUSUN, MUSUN_AD, RELAZI, ZMINPHADIFF, &
                                 cld_opt_param%pha(j,lay,:), cld_opt_param%cosphangle,  &
                                 cld_opt_param%iphangle, PHASINT_AD)

            MUSAT_AD = -1._jprb * MUSAT_AD
            PHASINT_AD = 0._jprb
!-------------Average phase function for the upward scattered solar beam------
            MUSAT    = -1._jprb * MUSAT

            PHASINT_AD = PHASINT_AD + transmission_scatt_ir_ad%AZPHUPTOT(j, lay) * &
                       & cld_opt_param%sca(j,lay) * raytracing%LTICK(nlayers + 1 - lay, ipf)
            ! AZPHUPCLS(:,:,1) is the direct PHASINT
            raytracing_ad%LTICK(nlayers + 1 - lay, ipf) = raytracing_ad%LTICK(nlayers + 1 - lay, ipf) + &
                       & transmission_scatt_ir_ad%AZPHUPTOT(j, lay) * cld_opt_param%sca(j,lay) *        &
                       & transmission_scatt_ir%AZPHUPCLS(j, lay, 1)

            CALL INT_PHASE_FN_AD(MUSAT, MUSAT_AD, MUSUN, MUSUN_AD, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                 cld_opt_param%pha(j,lay,:), cld_opt_param%cosphangle, &
                                 cld_opt_param%iphangle, PHASINT_AD)

            raytracing_ad%pathsat(lay, ipf) = raytracing_ad%pathsat(lay, ipf) - &
                                            & MUSAT_AD / raytracing%pathsat(lay, ipf) ** 2
            raytracing_ad%pathsun(lay, ipf) = raytracing_ad%pathsun(lay, ipf) + &
                                            & MUSUN_AD / raytracing%pathsun(lay, ipf) ** 2
            MUSAT_AD = 0._jprb
            MUSUN_AD = 0._jprb
            PHASINT_AD = 0._jprb
          ENDIF

          raytracing_ad%LTICK(nlayers + 1 - lay, IPF) = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) + &
                                                      & transmission_scatt_ir_ad%GPARTOT(J, lay) *    &
                                                      & cld_opt_param%sca(j,lay) * cld_opt_param%bpr(j,lay)
          raytracing_ad%LTICK(nlayers + 1 - lay, IPF) = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) + &
                                                      & transmission_scatt_ir_ad%OPDPS(J, lay) *      &
                                                      & cld_opt_param%sca(j,lay)
          raytracing_ad%LTICK(nlayers + 1 - lay, IPF) = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) + &
                                                      & transmission_scatt_ir_ad%OPDPA(J, lay) *      &
                                                      & cld_opt_param%abs(j,lay)
        ELSE
!-----------------------------------------------------------------------------------------
!                 For water clouds use stored optical parameters
!-----------------------------------------------------------------------------------------
          DO lctyp = ncldtyp, 1, -1
            IF (ircld%cldtyp(lctyp, lay, ipf) /= 0) THEN
              ityp  = ircld%cldtyp(lctyp, lay, ipf)
              iconf = ityp
              IF (ITYP == 6_jpim .and. ish .EQ. 3_JPIM ) THEN
                CALL rttov_baran_calc_icloptpar (optp, ich, &
                       & profiles(IPF)%t(lay), profiles(IPF)%cloud(Ityp, lay), &
                       & abso, sca, bpr, asym)
              ENDIF
!-------------------Average phase function for the downward scattered solar beam------------
              IF (solar(j)) THEN
                IF (ITYP == 6_jpim) THEN
!-----------------If ice clouds are present the phase function for for the current value
!                 of the effective generalized diameter is obtained by linear
!                 interpolation and then the azimuthally averaged value is computed
!-----------------------------------------------------------------------------------------
                  ich1 = coef_scatt_ir%icl_pha_index(ich)
                  IF( ish .LE. 2_JPIM ) THEN
                    DO k = 1, coef_scatt_ir%fmv_icl_comp - 1
                      IF (aux%dg(lay, ipf) >= coef_scatt_ir%fmv_icl_dg(k, ish) .AND.      &
                        & aux%dg(lay, ipf) <= coef_scatt_ir%fmv_icl_dg(k + 1, ish)) THEN
                        deltap(:)    = (optp%optpicl(ish)%PHA(ICH1, k + 1, :) - optp%optpicl(ish)%PHA(ICH1, k, :))
                        DELTAice     = (coef_scatt_ir%fmv_icl_dg(k + 1, ish) - coef_scatt_ir%fmv_icl_dg(k, ish))
                        PHASICE(:) = optp%optpicl(ish)%PHA(ICH1, k, :) +      &
                          & deltap(:) * (aux%dg(lay, ipf) - coef_scatt_ir%fmv_icl_dg(k, ish)) / DELTAice
                        EXIT
                      ENDIF
                    ENDDO
                  ELSE
                    CALL RTTOV_BARAN_CALC_PHASE( ASYM, PHANGLE, PHASICE)
                  ENDIF
!-----------------Average phase function for the downward scattered solar beam------------
                  MUSAT       =  - 1._jprb / raytracing%pathsat(lay, ipf)
                  MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
                  ZMINPHADIFF = 1._jprb / (coef_scatt_ir%fmv_icl_ph_val_min * deg2rad)

                  transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%AZPHDOCLS(J, lay, ityp) *   &
                              & transmission_scatt_ir_ad%AZPHDOTOT(J, lay)
                  transmission_scatt_ir_ad%AZPHDOCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_ad%AZPHDOCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%OPDPSCLS(J, lay, ityp) *     &
                              & transmission_scatt_ir_ad%AZPHDOTOT(J, lay)
                  PHASINT_AD = PHASINT_AD + transmission_scatt_ir_ad%AZPHDOCLS(J, lay, ityp)

                  CALL INT_PHASE_FN_AD(MUSAT, MUSAT_AD, MUSUN, MUSUN_AD, RELAZI, ZMINPHADIFF, &
                                       PHASICE, coef_scatt_ir%fmv_icl_ph_val_cos,             &
                                       coef_scatt_ir%ifmv_icl_ph_val, PHASINT_AD, PHASICE_AD)

                  MUSAT_AD = -1._jprb * MUSAT_AD
                  PHASINT_AD = 0._jprb
!-----------------Average phase function for the upward scattered solar beam--------------
                  MUSAT    = -1._jprb * MUSAT

                  transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%AZPHUPCLS(J, lay, ityp) *   &
                              & transmission_scatt_ir_ad%AZPHUPTOT(J, lay)
                  transmission_scatt_ir_ad%AZPHUPCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_ad%AZPHUPCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%OPDPSCLS(J, lay, ityp) *     &
                              & transmission_scatt_ir_ad%AZPHUPTOT(J, lay)
                  PHASINT_AD = PHASINT_AD + transmission_scatt_ir_ad%AZPHUPCLS(J, lay, ityp)

                  CALL INT_PHASE_FN_AD(MUSAT, MUSAT_AD, MUSUN, MUSUN_AD, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                       PHASICE, coef_scatt_ir%fmv_icl_ph_val_cos, &
                                       coef_scatt_ir%ifmv_icl_ph_val, PHASINT_AD, PHASICE_AD)

                  raytracing_ad%pathsat(lay, ipf) = raytracing_ad%pathsat(lay, ipf) - &
                                                  & MUSAT_AD / raytracing%pathsat(lay, ipf) ** 2
                  raytracing_ad%pathsun(lay, ipf) = raytracing_ad%pathsun(lay, ipf) + &
                                                  & MUSUN_AD / raytracing%pathsun(lay, ipf) ** 2

                  MUSAT_AD = 0._jprb
                  MUSUN_AD = 0._jprb
                  PHASINT_AD = 0._jprb
!-----------------If ice clouds are present the phase function for for the current value
!                 of the effective generalized diameter is obtained by linear
!                 interpolation and then the azimuthally averaged value is computed
!----------------------------------------------------------------------------------------
                  IF( ISH .LE. 2_JPIM ) THEN
                    DO k = 1, coef_scatt_ir%fmv_icl_comp - 1
                      IF (aux%dg(lay, ipf) >= coef_scatt_ir%fmv_icl_dg(k, ish) .AND.      &
                        & aux%dg(lay, ipf) <= coef_scatt_ir%fmv_icl_dg(k + 1, ish)) THEN
                        deltap(:) = (optp%optpicl(ish)%PHA(ICH1, k + 1, :) - optp%optpicl(ish)%PHA(ICH1, k, :))
                        DELTAice  = (coef_scatt_ir%fmv_icl_dg(k + 1, ish) - coef_scatt_ir%fmv_icl_dg(k, ish))
                        DO kk = 1, coef_scatt_ir%fmv_icl_ph
                          aux_ad%dg(lay, ipf) = aux_ad%dg(lay, ipf) + PHASICE_AD(kk) * deltap(kk) / DELTAice
                          PHASICE_AD(kk)      = 0._jprb
                        ENDDO
                        EXIT
                      ENDIF
                    ENDDO
                  ELSE
                    ASYM_AD = 0.0_JPRB
                    CALL RTTOV_BARAN_CALC_PHASE_AD( ASYM, ASYM_AD, PHANGLE, PHASICE_AD)
                  ENDIF
                ELSE
!-----------------------------------------------------------------------------------------
!                         Water clouds
!-----------------------------------------------------------------------------------------
                  ich1 = coef_scatt_ir%wcl_pha_index(ich)
!-----------------------Average phase function for the downward scattered solar beam------------
                  MUSAT       =  - 1._jprb / raytracing%pathsat(lay, ipf)
                  MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
                  ZMINPHADIFF = 1._jprb / (coef_scatt_ir%fmv_wcl_ph_val_min * deg2rad)

                  transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%AZPHDOCLS(J, lay, ityp) *   &
                              & transmission_scatt_ir_ad%AZPHDOTOT(J, lay)
                  transmission_scatt_ir_ad%AZPHDOCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_ad%AZPHDOCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%OPDPSCLS(J, lay, ityp) *     &
                              & transmission_scatt_ir_ad%AZPHDOTOT(J, lay)
                  PHASINT_AD = PHASINT_AD + transmission_scatt_ir_ad%AZPHDOCLS(J, lay, ityp)

                  CALL INT_PHASE_FN_AD(MUSAT, MUSAT_AD, MUSUN, MUSUN_AD, RELAZI, ZMINPHADIFF,              &
                                       optp%optpwcl(ityp)%PHA(ICH1,1,:), coef_scatt_ir%fmv_wcl_ph_val_cos, &
                                       coef_scatt_ir%ifmv_wcl_ph_val, PHASINT_AD)

                  MUSAT_AD = -1._jprb * MUSAT_AD
                  PHASINT_AD = 0._jprb
!-------------------------Average phase function for the upward scattered solar beam--------------
                  MUSAT    = -1._jprb * MUSAT

                  transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%AZPHUPCLS(J, lay, ityp) *   &
                              & transmission_scatt_ir_ad%AZPHUPTOT(J, lay)
                  transmission_scatt_ir_ad%AZPHUPCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_ad%AZPHUPCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%OPDPSCLS(J, lay, ityp) *     &
                              & transmission_scatt_ir_ad%AZPHUPTOT(J, lay)
                  PHASINT_AD = PHASINT_AD + transmission_scatt_ir_ad%AZPHUPCLS(J, lay, ityp)

                  CALL INT_PHASE_FN_AD(MUSAT, MUSAT_AD, MUSUN, MUSUN_AD, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                       optp%optpwcl(ityp)%PHA(ICH1,1,:), coef_scatt_ir%fmv_wcl_ph_val_cos, &
                                       coef_scatt_ir%ifmv_wcl_ph_val, PHASINT_AD)

                  raytracing_ad%pathsat(lay, ipf) = raytracing_ad%pathsat(lay, ipf) - &
                                                  & MUSAT_AD / raytracing%pathsat(lay, ipf) ** 2
                  raytracing_ad%pathsun(lay, ipf) = raytracing_ad%pathsun(lay, ipf) + &
                                                  & MUSUN_AD / raytracing%pathsun(lay, ipf) ** 2

                  MUSAT_AD = 0._jprb
                  MUSUN_AD = 0._jprb
                  PHASINT_AD = 0._jprb
                ENDIF !ityp
              ENDIF !solar
              IF (ityp <= 5_jpim) THEN
                transmission_scatt_ir_ad%GPAR(J, lay)           = 0._jprb
                transmission_scatt_ir_ad%GPARCLS(J, lay, ityp)  = transmission_scatt_ir_ad%GPARCLS(J, lay, ityp) +  &
                  & transmission_scatt_ir_ad%GPARTOT(J, lay) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
                transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) = transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) + &
                  & transmission_scatt_ir_ad%GPARTOT(J, lay) * transmission_scatt_ir%GPARCLS(J, lay, ityp)
                transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) =      &
                  & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) + transmission_scatt_ir_ad%OPDPS(J, lay)
                profiles_ad(IPF)%cloud(Ityp, lay)               = profiles_ad(IPF)%cloud(Ityp, lay) +      &
                  & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) * coef_scatt_ir%CONFAC(ICONF) *        &
                  & optp%optpwcl(ityp)%sca(ich, 1) * raytracing%LTICK(nlayers + 1 - lay, IPF)
                raytracing_ad%LTICK(nlayers + 1 - lay, IPF)     = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) +     &
                  & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) * profiles(IPF)%cloud(Ityp, lay) *              &
                  & coef_scatt_ir%CONFAC(ICONF) * optp%optpwcl(ityp)%sca(ich, 1)
                transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) =      &
                  & transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) + transmission_scatt_ir_ad%OPDPA(J, lay)
                profiles_ad(IPF)%cloud(Ityp, lay)               = profiles_ad(IPF)%cloud(Ityp, lay) +      &
                  & transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) * coef_scatt_ir%CONFAC(ICONF) *        &
                  & optp%optpwcl(ityp)%abs(ich, 1) * raytracing%LTICK(nlayers + 1 - lay, IPF)
                raytracing_ad%LTICK(nlayers + 1 - lay, IPF)     = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) +     &
                  & transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) * profiles(IPF)%cloud(Ityp, lay) *              &
                  & coef_scatt_ir%CONFAC(ICONF) * optp%optpwcl(ityp)%abs(ich, 1)
              ELSE
!-----------------------------------------------------------------------------------------
!                     For ice clouds optical parameters are computed using regression
!                     coefficients
!-----------------------------------------------------------------------------------------
                IF( ish .LE. 2_JPIM ) THEN
                  transmission_scatt_ir_ad%GPARCLS(J, lay, ityp)  = &
                    & transmission_scatt_ir_ad%GPARCLS(J, lay, ityp) + &
                    & transmission_scatt_ir_ad%GPARTOT(J, lay) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
                  transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) = &
                    & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) + &
                    & transmission_scatt_ir_ad%GPARTOT(J, lay) * transmission_scatt_ir%GPARCLS(J, lay, ityp)
                  aux_ad%dg(lay, ipf)                             = aux_ad%dg(lay, ipf) + &
                    & transmission_scatt_ir_ad%GPARCLS(J, lay, ityp) * optp%optpicl(ish)%bpr(ich, 2)
                  aux_ad%dg(lay, ipf)                             = aux_ad%dg(lay, ipf) + &
                    & transmission_scatt_ir_ad%GPARCLS(J, lay, ityp) *                    &
                    & 2 * aux%dg(lay, ipf) * optp%optpicl(ish)%bpr(ich, 3)
                  aux_ad%dg(lay, ipf)                             = aux_ad%dg(lay, ipf) + &
                    & transmission_scatt_ir_ad%GPARCLS(J, lay, ityp) *                    &
                    & 3 * aux%dg(lay, ipf) ** 2 * optp%optpicl(ish)%bpr(ich, 4)
                  transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) =      &
                    & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) + transmission_scatt_ir_ad%OPDPS(J, lay)
                  raytracing_ad%LTICK(nlayers + 1 - lay, IPF)     = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) + &
                    & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) * profiles(IPF)%cloud(Ityp, lay) * (        &
                    & optp%optpicl(ish)%sca(ich, 1) + optp%optpicl(ish)%sca(ich, 2) * aux%dg(lay, ipf) +          &
                    & optp%optpicl(ish)%sca(ich, 3) / aux%dg(lay, ipf) +                                          &
                    & optp%optpicl(ish)%sca(ich, 4) / aux%dg(lay, ipf) ** 2)
                  aux_ad%dg(lay, ipf)                             = aux_ad%dg(lay, ipf) -                    &
                    & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) * optp%optpicl(ish)%sca(ich, 4) *      &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF) * 2._jprb /  &
                    & aux%dg(lay, ipf) ** 3
                  aux_ad%dg(lay, ipf)                             = aux_ad%dg(lay, ipf) -                &
                    & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) * optp%optpicl(ish)%sca(ich, 3) *  &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF) /        &
                    & aux%dg(lay, ipf) ** 2
                  aux_ad%dg(lay, ipf)                             = aux_ad%dg(lay, ipf) +                &
                    & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) * optp%optpicl(ish)%sca(ich, 2) *  &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF)
                  profiles_ad(IPF)%cloud(Ityp, lay)               = profiles_ad(IPF)%cloud(Ityp, lay) +  &
                    & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) * (                                &
                    & optp%optpicl(ish)%sca(ich, 1) + optp%optpicl(ish)%sca(ich, 2) * aux%dg(lay, ipf) + &
                    & optp%optpicl(ish)%sca(ich, 3) / aux%dg(lay, ipf) +                                 &
                    & optp%optpicl(ish)%sca(ich, 4) / aux%dg(lay, ipf) ** 2) *                           &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF)
                  transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) =      &
                    & transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) + transmission_scatt_ir_ad%OPDPA(J, lay)
                  raytracing_ad%LTICK(nlayers + 1 - lay, IPF)     = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) + &
                    & transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) * profiles(IPF)%cloud(Ityp, lay) * (        &
                    & optp%optpicl(ish)%abs(ich, 1) + optp%optpicl(ish)%abs(ich, 2) * aux%dg(lay, ipf) +          &
                    & optp%optpicl(ish)%abs(ich, 3) / aux%dg(lay, ipf) +                                          &
                    & optp%optpicl(ish)%abs(ich, 4) / aux%dg(lay, ipf) ** 2)
                  aux_ad%dg(lay, ipf)                             = aux_ad%dg(lay, ipf) -                    &
                    & transmission_scatt_ir_ad%OPDPAcls(J, lay, ITYP) * optp%optpicl(ish)%abs(ich, 4) *      &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF) * 2._jprb /  &
                    & aux%dg(lay, ipf) ** 3
                  aux_ad%dg(lay, ipf)                             = aux_ad%dg(lay, ipf) -                &
                    & transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) * optp%optpicl(ish)%abs(ich, 3) *  &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF) /        &
                    & aux%dg(lay, ipf) ** 2
                  aux_ad%dg(lay, ipf)                             = aux_ad%dg(lay, ipf) +                &
                    & transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) * optp%optpicl(ish)%abs(ich, 2) *  &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF)
                  profiles_ad(IPF)%cloud(Ityp, lay)               = profiles_ad(IPF)%cloud(Ityp, lay) +  &
                    & transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) * (                                &
                    & optp%optpicl(ish)%abs(ich, 1) + optp%optpicl(ish)%abs(ich, 2) * aux%dg(lay, ipf) + &
                    & optp%optpicl(ish)%abs(ich, 3) / aux%dg(lay, ipf) +                                 &
                    & optp%optpicl(ish)%abs(ich, 4) / aux%dg(lay, ipf) ** 2) *                           &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF)
                ELSE
                  !transmission_scatt_ir_tl%GPARTOT(J, lay)        = transmission_scatt_ir_tl%GPARTOT(J, lay) +        &
                  !  & transmission_scatt_ir_tl%GPARCLS(J, lay, ityp) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp) + &
                  !  & transmission_scatt_ir%GPARCLS(J, lay, ityp) * transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp)

                  transmission_scatt_ir_ad%GPARCLS(J, lay, ityp)  =    &
                    & transmission_scatt_ir_ad%GPARCLS(J, lay, ityp) + &
                    & transmission_scatt_ir_ad%GPARTOT(J, lay) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
                  transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) =     &
                    & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) + &
                    & transmission_scatt_ir_ad%GPARTOT(J, lay) * transmission_scatt_ir%GPARCLS(J, lay, ityp)

                  !  transmission_scatt_ir_tl%GPARCLS(J, lay, ityp)  = bpr_tl
                  bpr_ad = 0.0_JPRB
                  bpr_ad = bpr_ad + transmission_scatt_ir_ad%GPARCLS(J, lay, ityp)
                  !transmission_scatt_ir_ad%GPARCLS(J, lay, ityp) = 0.0_JPRB


                  !  transmission_scatt_ir_tl%OPDPS(J, lay)          =      &
                  !  & transmission_scatt_ir_tl%OPDPS(J, lay) + transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp)
                  transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) = &
                      & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) +transmission_scatt_ir_ad%OPDPS(J, lay)


                  !  transmission_scatt_ir_tl%OPDPSCLS(J, lay, ityp) = &
                  !           & sca_tl * raytracing%LTICK(nlayers + 1 - lay, IPF) + &
                  !           & sca    * raytracing_tl%LTICK(nlayers + 1 - lay, IPF)
                  sca_ad = 0.0_JPRB
                  sca_ad = sca_ad + &
                     & transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp)* raytracing%LTICK(nlayers + 1 - lay, IPF)
                  raytracing_ad%LTICK(nlayers + 1 - lay, IPF) = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) + &
                     & sca * transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp)
                  !transmission_scatt_ir_ad%OPDPSCLS(J, lay, ityp) = 0.0_JPRB

                  !  transmission_scatt_ir_tl%OPDPA(J, lay)          =      &
                  !  & transmission_scatt_ir_tl%OPDPA(J, lay) + transmission_scatt_ir_tl%OPDPACLS(J, lay, ityp)
                  transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) =     &
                    & transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) + &
                    & transmission_scatt_ir_ad%OPDPA(J, lay)

                  !  transmission_scatt_ir_tl%OPDPACLS(J, lay, ityp) = &
                  !           & abso_tl * raytracing%LTICK(nlayers + 1 - lay, IPF) + &
                  !           & abso    * raytracing_tl%LTICK(nlayers + 1 - lay, IPF)
                  abso_ad =0.0_JPRB
                  abso_ad = abso_ad + &
                     & transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) * raytracing%LTICK(nlayers + 1 - lay, IPF)
                  raytracing_ad%LTICK(nlayers + 1 - lay, IPF) = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) + &
                    & transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) * abso
                  !transmission_scatt_ir_ad%OPDPACLS(J, lay, ityp) = 0.0_JPRB

                  !  CALL rttov_baran_calc_icloptpar_tl (optp, ich, &
                  !       & profiles(IPF)%t(lay), profiles(IPF)%cloud(Ityp, lay), &
                  !       & profiles_tl(IPF)%t(lay), profiles_tl(IPF)%cloud(Ityp, lay), &
                  !       & abso, sca, bpr, asym ,&
                  !       & abso_tl, sca_tl, bpr_tl, asym_tl)
                  CALL rttov_baran_calc_icloptpar_ad (optp, ich, &
                         & profiles(IPF)%t(lay), profiles(IPF)%cloud(Ityp, lay), &
                         & profiles_ad(IPF)%t(lay), profiles_ad(IPF)%cloud(Ityp, lay), &
                         & abso_ad, sca_ad, bpr_ad, asym_ad)
                  abso_ad =0.0_JPRB
                  sca_ad =0.0_JPRB
                  bpr_ad =0.0_JPRB
                  asym_ad =0.0_JPRB

                ENDIF
              ENDIF
            ENDIF ! cldtyp
          ENDDO ! ncldtyp
        ENDIF ! opts%rt_ir%user_cld_opt_param
        transmission_scatt_ir_ad%azphup(j, lay) = 0._jprb
        transmission_scatt_ir_ad%azphdo(j, lay) = 0._jprb
!         transmission_scatt_ir_ad%OPDPA(j, lay)  = 0._jprb
!         transmission_scatt_ir_ad%OPDPS(j, lay)  = 0._jprb
!         transmission_scatt_ir_ad%GPAR(j, lay)   = 0._jprb
      ENDDO !nlayers
    ENDDO !nchannels
    transmission_scatt_ir_ad%OPDPA(:,:)       = 0._jprb
    transmission_scatt_ir_ad%OPDPS(:,:)       = 0._jprb
!     transmission_scatt_ir_ad%OPDPACLS(:,:,:)  = 0._jprb
!     transmission_scatt_ir_ad%OPDPSCLS(:,:,:)  = 0._jprb
    transmission_scatt_ir_ad%GPAR(:,:)        = 0._jprb
    transmission_scatt_ir_ad%GPARTOT(:,:)     = 0._jprb
!     transmission_scatt_ir_ad%GPARCLS(:,:,:)   = 0._jprb
    transmission_scatt_ir_ad%azphupcls(:,:,:) = 0._jprb
    transmission_scatt_ir_ad%azphdocls(:,:,:) = 0._jprb
    transmission_scatt_ir_ad%azphuptot(:,:)   = 0._jprb
    transmission_scatt_ir_ad%azphdotot(:,:)   = 0._jprb
  ENDIF !opts%rt_ir%addclouds
!-------------------------------------------------------------------------------
!         1.   CALCULATE OPTICAL DEPTHS OF AEROSOLS
!-------------------------------------------------------------------------------
  IF (opts%rt_ir%addaerosl) THEN
    DO J = nchannels, 1,  - 1
      ich = chanprof(J)%chan
      ipf = chanprof(J)%prof
      RELAZI  = profiles(ipf)%azangle - profiles(ipf)%sunazangle
!---------Compute final values for optical parameters-------------------------------------
      DO lay = nlayers, 1,  - 1
        IF (solar(j)) THEN
          transmission_scatt_ir_ad%OPDPAERLA(J, lay) = transmission_scatt_ir_ad%OPDPAERLA(J, lay) +      &
            & OPDPAERLSUN(J, lay) * (raytracing%pathsun(lay, ipf) + raytracing%pathsat(lay, ipf)) * coef%ff_gam(ich)
          raytracing_ad%pathsat(lay, ipf)            = raytracing_ad%pathsat(lay, ipf) +      &
            & OPDPAERLSUN(J, lay) * transmission_scatt_ir%OPDPAERLA(J, lay) * coef%ff_gam(ich)
          raytracing_ad%pathsun(lay, ipf)            = raytracing_ad%pathsun(lay, ipf) +      &
            & OPDPAERLSUN(J, lay) * transmission_scatt_ir%OPDPAERLA(J, lay) * coef%ff_gam(ich)
        ENDIF
        transmission_scatt_ir_ad%OPDPAERLA(J, lay) = transmission_scatt_ir_ad%OPDPAERLA(J, lay) +     &
          & OPDPAERL(J, lay) * raytracing%pathsat(lay, ipf) * coef%ff_gam(ich)
        raytracing_ad%pathsat(lay, ipf)            = raytracing_ad%pathsat(lay, ipf) +     &
          & OPDPAERL(J, lay) * transmission_scatt_ir%OPDPAERLA(J, lay) * coef%ff_gam(ich)
        transmission_scatt_ir_ad%OPDPAAER(J, lay)  =      &
          & transmission_scatt_ir_ad%OPDPAAER(J, lay) + transmission_scatt_ir_ad%OPDPAERLA(J, lay)
        transmission_scatt_ir_ad%OPDPSAER(J, lay)  = transmission_scatt_ir_ad%OPDPSAER(J, lay) +      &
          & transmission_scatt_ir_ad%OPDPAERLA(J, lay) * transmission_scatt_ir%GPARAER(J, lay)
        transmission_scatt_ir_ad%GPARAER(J, lay)   = transmission_scatt_ir_ad%GPARAER(J, lay) +      &
          & transmission_scatt_ir_ad%OPDPAERLA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay)
        IF (transmission_scatt_ir%opdpsaer(j, lay) /= 0._jprb) THEN
          IF (solar(j)) THEN
            transmission_scatt_ir_ad%AZPHAERDO(J, lay) = transmission_scatt_ir_ad%AZPHAERDO(J, lay) +      &
              & transmission_scatt_ir_ad%AZPHAERDOA(J, lay) / transmission_scatt_ir%OPDPSAER(J, lay)
            transmission_scatt_ir_ad%OPDPSAER(J, lay)  = transmission_scatt_ir_ad%OPDPSAER(J, lay) -      &
              & transmission_scatt_ir_ad%AZPHAERDOA(J, lay) * transmission_scatt_ir%AZPHAERDO(J, lay) /   &
              & transmission_scatt_ir%OPDPSAER(J, lay) ** 2
            transmission_scatt_ir_ad%AZPHAERUP(J, lay) = transmission_scatt_ir_ad%AZPHAERUP(J, lay) +      &
              & transmission_scatt_ir_ad%AZPHAERUPA(J, lay) / transmission_scatt_ir%OPDPSAER(J, lay)
            transmission_scatt_ir_ad%OPDPSAER(J, lay)  = transmission_scatt_ir_ad%OPDPSAER(J, lay) -      &
              & transmission_scatt_ir_ad%AZPHAERUPA(J, lay) * transmission_scatt_ir%AZPHAERUP(J, lay) /   &
              & transmission_scatt_ir%OPDPSAER(J, lay) ** 2
          ENDIF
          transmission_scatt_ir_ad%GPARAERA(J, lay) = transmission_scatt_ir_ad%GPARAERA(J, lay) +      &
            & transmission_scatt_ir_ad%GPARAER(J, lay) / transmission_scatt_ir%OPDPSAER(J, lay)
          transmission_scatt_ir_ad%OPDPSAER(J, lay) = transmission_scatt_ir_ad%OPDPSAER(J, lay) -      &
            & transmission_scatt_ir_ad%GPARAER(J, lay) * transmission_scatt_ir%GPARAERA(J, lay) /      &
            & transmission_scatt_ir%OPDPSAER(J, lay) ** 2
        ENDIF
      ENDDO
      DO lay = nlayers, 1,  - 1
        IF (opts%rt_ir%user_aer_opt_param) THEN
          IF (solar(j)) THEN
!-------------Average phase function for the downward scattered solar beam------------------
            MUSAT       =  - 1._jprb / raytracing%pathsat(lay, ipf)
            MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
            ZMINPHADIFF = 1._jprb / (aer_opt_param%minphadiff * deg2rad)

            PHASINT_AD = PHASINT_AD + transmission_scatt_ir_ad%azphaerdo(j, lay) * &
                       & aer_opt_param%sca(j,lay) * raytracing%LTICK(nlayers + 1 - lay, ipf)
            raytracing_ad%LTICK(nlayers + 1 - lay, ipf) = raytracing_ad%LTICK(nlayers + 1 - lay, ipf) + &
                       & transmission_scatt_ir_ad%azphaerdo(j, lay) * aer_opt_param%sca(j,lay) *        &
                       & transmission_scatt_ir%phasintdoref(j, lay, 1)

            CALL INT_PHASE_FN_AD(MUSAT, MUSAT_AD, MUSUN, MUSUN_AD, RELAZI, ZMINPHADIFF, &
                                 aer_opt_param%pha(j,lay,:), aer_opt_param%cosphangle,  &
                                 aer_opt_param%iphangle, PHASINT_AD)

            MUSAT_AD = -1._jprb * MUSAT_AD
            PHASINT_AD = 0._jprb
!-------------Average phase function for the upward scattered solar beam------
            MUSAT    = -1._jprb * MUSAT

            PHASINT_AD = PHASINT_AD + transmission_scatt_ir_ad%azphaerup(j, lay) * &
                       & aer_opt_param%sca(j,lay) * raytracing%LTICK(nlayers + 1 - lay, ipf)
            raytracing_ad%LTICK(nlayers + 1 - lay, ipf) = raytracing_ad%LTICK(nlayers + 1 - lay, ipf) + &
                       & transmission_scatt_ir_ad%azphaerup(j, lay) * aer_opt_param%sca(j,lay) *        &
                       & transmission_scatt_ir%phasintupref(j, lay, 1)

            CALL INT_PHASE_FN_AD(MUSAT, MUSAT_AD, MUSUN, MUSUN_AD, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                 aer_opt_param%pha(j,lay,:), aer_opt_param%cosphangle, &
                                 aer_opt_param%iphangle, PHASINT_AD)

            raytracing_ad%pathsat(lay, ipf) = raytracing_ad%pathsat(lay, ipf) - &
                                            & MUSAT_AD / raytracing%pathsat(lay, ipf) ** 2
            raytracing_ad%pathsun(lay, ipf) = raytracing_ad%pathsun(lay, ipf) + &
                                            & MUSUN_AD / raytracing%pathsun(lay, ipf) ** 2
            MUSAT_AD = 0._jprb
            MUSUN_AD = 0._jprb
            PHASINT_AD = 0._jprb
          ENDIF

          raytracing_ad%LTICK(nlayers + 1 - lay, IPF) = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) + &
                                                      & transmission_scatt_ir_ad%GPARAERA(J, lay) *   &
                                                      & aer_opt_param%sca(j,lay) * aer_opt_param%bpr(j,lay)
          raytracing_ad%LTICK(nlayers + 1 - lay, IPF) = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) + &
                                                      & transmission_scatt_ir_ad%OPDPSAER(J, lay) *   &
                                                      & aer_opt_param%sca(j,lay)
          raytracing_ad%LTICK(nlayers + 1 - lay, IPF) = raytracing_ad%LTICK(nlayers + 1 - lay, IPF) + &
                                                      & transmission_scatt_ir_ad%OPDPAAER(J, lay) *   &
                                                      & aer_opt_param%abs(j,lay)

        ELSE
          DO I = aux%iaernum(lay, ipf), 1,  - 1
            iae = aux%iaertyp(i, lay, ipf)
!-------------Repeat direct calculations--------------------------------------------------
            IF (coef_scatt_ir%fmv_aer_rh(iae) /= 1) THEN
              DO k = 1, coef_scatt_ir%fmv_aer_rh(iae) - 1
                IF (aux%relhum(lay, ipf) >= optp%optpaer(iae)%fmv_aer_rh_val(k) .AND.      &
                  & aux%relhum(lay, ipf) <= optp%optpaer(iae)%fmv_aer_rh_val(k + 1)) THEN
                  delth   = (optp%optpaer(iae)%fmv_aer_rh_val(K + 1) - optp%optpaer(iae)%fmv_aer_rh_val(K))
                  afac    = (optp%optpaer(iae)%abs(ich, k + 1) - optp%optpaer(iae)%abs(ich, k)) / delth
                  sfac    = (optp%optpaer(iae)%sca(ich, k + 1) - optp%optpaer(iae)%sca(ich, k)) / delth
                  gfac    = (optp%optpaer(iae)%bpr(ich, k + 1) - optp%optpaer(iae)%bpr(ich, k)) / delth
                  frach = (aux%relhum(lay, ipf) - optp%optpaer(iae)%fmv_aer_rh_val(k))
                  absch = optp%optpaer(iae)%abs(ich, k) + afac * frach
                  scach = optp%optpaer(iae)%sca(ich, k) + sfac * frach
                  bparh = optp%optpaer(iae)%bpr(ich, k) + gfac * frach
                  IF (solar(j)) THEN
                    ich1 = coef_scatt_ir%aer_pha_index(ich)
                    pfac(1:coef_scatt_ir%fmv_aer_ph)    = (                               &
                      & optp%optpaer(iae)%pha(ich1, K + 1, 1:coef_scatt_ir%fmv_aer_ph) -  &
                      & optp%optpaer(iae)%pha(ICH1, K, 1:coef_scatt_ir%fmv_aer_ph)) / delth
                    phash(1:coef_scatt_ir%fmv_aer_ph) = optp%optpaer(iae)%pha(ICH1, K, 1:coef_scatt_ir%fmv_aer_ph) + &
                      & pfac(1:coef_scatt_ir%fmv_aer_ph) * frach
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
                phash(1:coef_scatt_ir%fmv_aer_ph) = optp%optpaer(iae)%pha(ich1, 1, 1:coef_scatt_ir%fmv_aer_ph)
              ENDIF
            ENDIF
!-----------------------------------------------------------------------------------------
            IF (solar(j)) THEN
              ich1 = coef_scatt_ir%aer_pha_index(ich)
!-----------------Average phase function for the downward scattered solar beam------------
              MUSAT       =  - 1._jprb / raytracing%pathsat(lay, ipf)
              MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
              ZMINPHADIFF = 1._jprb / (coef_scatt_ir%fmv_aer_ph_val_min * deg2rad)

              profiles_ad(ipf)%aerosols(IAE, lay)         = profiles_ad(ipf)%aerosols(IAE, lay) +              &
                & transmission_scatt_ir_ad%AZPHAERDO(J, lay) * transmission_scatt_ir%PHASINTDOREF(J, lay, I) * &
                & SCACH * raytracing%LTICK(nlayers + 1 - lay, ipf)
              PHASINT_AD = PHASINT_AD +                                                                        &
                & transmission_scatt_ir_ad%AZPHAERDO(J, lay) * profiles(ipf)%aerosols(IAE, lay) * SCACH *      &
                & raytracing%LTICK(nlayers + 1 - lay, ipf)
              SCACH_AD = SCACH_AD + transmission_scatt_ir_ad%AZPHAERDO(J, lay) * profiles(ipf)%aerosols(IAE, lay) * &
                & transmission_scatt_ir%PHASINTDOREF(J, lay, I) * raytracing%LTICK(nlayers + 1 - lay, ipf)
              raytracing_ad%ltick(nlayers + 1 - lay, ipf) = raytracing_ad%ltick(nlayers + 1 - lay, ipf) +      &
                & transmission_scatt_ir_ad%AZPHAERDO(J, lay) * SCACH * profiles(ipf)%aerosols(IAE, lay) *      &
                & transmission_scatt_ir%PHASINTDOREF(J, lay, I)

              CALL INT_PHASE_FN_AD(MUSAT, MUSAT_AD, MUSUN, MUSUN_AD, RELAZI, ZMINPHADIFF, &
                                   PHASH, coef_scatt_ir%fmv_aer_ph_val_cos,               &
                                   coef_scatt_ir%ifmv_aer_ph_val, PHASINT_AD, PHASH_AD)

              MUSAT_AD = -1._jprb * MUSAT_AD
              PHASINT_AD = 0._jprb
!-------------Average phase function for the upward scattered solar beam------------------
              MUSAT    = -1._jprb * MUSAT

              profiles_ad(ipf)%aerosols(IAE, lay)         = profiles_ad(ipf)%aerosols(IAE, lay) +              &
                & transmission_scatt_ir_ad%AZPHAERUP(J, lay) * transmission_scatt_ir%PHASINTUPREF(J, lay, I) * &
                & SCACH * raytracing%LTICK(nlayers + 1 - lay, ipf)
              PHASINT_AD = PHASINT_AD +                                                                        &
                & transmission_scatt_ir_ad%AZPHAERUP(J, lay) * profiles(ipf)%aerosols(IAE, lay) * SCACH *      &
                & raytracing%LTICK(nlayers + 1 - lay, ipf)
              SCACH_AD = SCACH_AD + transmission_scatt_ir_ad%AZPHAERUP(J, lay) * profiles(ipf)%aerosols(IAE, lay) * &
                & transmission_scatt_ir%PHASINTUPREF(J, lay, I) * raytracing%LTICK(nlayers + 1 - lay, ipf)
              raytracing_ad%LTICK(nlayers + 1 - lay, ipf) = raytracing_ad%LTICK(nlayers + 1 - lay, ipf) +      &
                & transmission_scatt_ir_ad%AZPHAERUP(J, lay) * SCACH * profiles(ipf)%aerosols(IAE, lay) *      &
                & transmission_scatt_ir%PHASINTUPREF(J, lay, I)

              CALL INT_PHASE_FN_AD(MUSAT, MUSAT_AD, MUSUN, MUSUN_AD, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                   PHASH, coef_scatt_ir%fmv_aer_ph_val_cos, &
                                   coef_scatt_ir%ifmv_aer_ph_val, PHASINT_AD, PHASH_AD)

              raytracing_ad%pathsat(lay, ipf) = raytracing_ad%pathsat(lay, ipf) - &
                                              & MUSAT_AD / raytracing%pathsat(lay, ipf) ** 2
              raytracing_ad%pathsun(lay, ipf) = raytracing_ad%pathsun(lay, ipf) + &
                                              & MUSUN_AD / raytracing%pathsun(lay, ipf) ** 2

              MUSAT_AD = 0._jprb
              MUSUN_AD = 0._jprb
              PHASINT_AD = 0._jprb
            ENDIF
!-----------------------------------------------------------------------------------------
            profiles_ad(ipf)%aerosols(iae, lay)         = profiles_ad(ipf)%aerosols(iae, lay) +      &
              & transmission_scatt_ir_ad%GPARAERA(J, lay) * SCACH * BPARH * raytracing%ltick(nlayers + 1 - lay, ipf)
            SCACH_AD = SCACH_AD + transmission_scatt_ir_ad%GPARAERA(J, lay) * profiles(ipf)%aerosols(iae, lay) * &
              & raytracing%ltick(nlayers + 1 - lay, ipf) * BPARH
            raytracing_ad%ltick(nlayers + 1 - lay, ipf) = raytracing_ad%ltick(nlayers + 1 - lay, ipf) +      &
              & transmission_scatt_ir_ad%GPARAERA(J, lay) * SCACH * profiles(ipf)%aerosols(iae, lay) * BPARH
            BPARH_AD = BPARH_AD + transmission_scatt_ir_ad%GPARAERA(J, lay) * profiles(ipf)%aerosols(iae, lay) * &
              & raytracing%ltick(nlayers + 1 - lay, ipf) * SCACH
            profiles_ad(ipf)%aerosols(iae, lay)         = profiles_ad(ipf)%aerosols(iae, lay) +      &
              & transmission_scatt_ir_ad%OPDPSAER(J, lay) * SCACH * raytracing%ltick(nlayers + 1 - lay, ipf)
            SCACH_AD = SCACH_AD + transmission_scatt_ir_ad%OPDPSAER(J, lay) * profiles(ipf)%aerosols(iae, lay) * &
              & raytracing%ltick(nlayers + 1 - lay, ipf)
            raytracing_ad%ltick(nlayers + 1 - lay, ipf) = raytracing_ad%ltick(nlayers + 1 - lay, ipf) +      &
              & transmission_scatt_ir_ad%OPDPSAER(J, lay) * SCACH * profiles(ipf)%aerosols(iae, lay)
            profiles_ad(ipf)%aerosols(iae, lay)         = profiles_ad(ipf)%aerosols(iae, lay) +      &
              & transmission_scatt_ir_ad%OPDPAAER(J, lay) * ABSCH * raytracing%ltick(nlayers + 1 - lay, ipf)
            ABSCH_AD = ABSCH_AD + transmission_scatt_ir_ad%OPDPAAER(J, lay) * profiles(ipf)%aerosols(iae, lay) * &
              & raytracing%ltick(nlayers + 1 - lay, ipf)
            raytracing_ad%ltick(nlayers + 1 - lay, ipf) = raytracing_ad%ltick(nlayers + 1 - lay, ipf) +      &
              & transmission_scatt_ir_ad%OPDPAAER(J, lay) * ABSCH * profiles(ipf)%aerosols(iae, lay)
            IF (coef_scatt_ir%fmv_aer_rh(iae) /= 1_jpim) THEN
!---------------Interpolate scattering parameters to actual value of relative humidity--------
              DO k = coef_scatt_ir%fmv_aer_rh(iae) - 1, 1,  - 1
                IF (aux%relhum(lay, ipf) >= optp%optpaer(iae)%fmv_aer_rh_val(k) .AND.      &
                  & aux%relhum(lay, ipf) <= optp%optpaer(iae)%fmv_aer_rh_val(k + 1)) THEN
                  delth = (optp%optpaer(iae)%fmv_aer_rh_val(K + 1) - optp%optpaer(iae)%fmv_aer_rh_val(K))
                  afac  = (optp%optpaer(iae)%abs(ich, k + 1) - optp%optpaer(iae)%abs(ich, k)) / delth
                  sfac  = (optp%optpaer(iae)%sca(ich, k + 1) - optp%optpaer(iae)%sca(ich, k)) / delth
                  gfac  = (optp%optpaer(iae)%bpr(ich, k + 1) - optp%optpaer(iae)%bpr(ich, k)) / delth
                IF (solar(j)) THEN
                    ich1 = coef_scatt_ir%aer_pha_index(ich)
                    pfac(1:coef_scatt_ir%fmv_aer_ph) =                                         &
                      & (optp%optpaer(iae)%pha(ich1, K + 1, 1:coef_scatt_ir%fmv_aer_ph) -      &
                      &  optp%optpaer(iae)%pha(ICH1, K, 1:coef_scatt_ir%fmv_aer_ph)) / delth
                    DO kk = coef_scatt_ir%fmv_aer_ph, 1,  - 1
                      frach_ad     = frach_ad + phash_ad(kk) * pfac(kk)
                      phash_ad(kk) = 0._jprb
                    ENDDO
                  ENDIF
                  frach_ad = frach_ad + bparh_ad * gfac
                  frach_ad = frach_ad + scach_ad * sfac
                  frach_ad = frach_ad + absch_ad * afac
                  absch_ad = 0._jprb
                  scach_ad = 0._jprb
                  bparh_ad = 0._jprb
                  aux_ad%relhum(lay, ipf) = aux_ad%relhum(lay, ipf) + frach_ad
                  frach_ad = 0._jprb
                  EXIT
                ENDIF
              ENDDO
            ELSE
              IF (solar(j)) THEN
                phash_ad(1:coef_scatt_ir%fmv_aer_ph) = 0._jprb
              ENDIF
              absch_ad = 0._jprb
              scach_ad = 0._jprb
              bparh_ad = 0._jprb
            ENDIF
          ENDDO ! aer types
        ENDIF ! opts%rt_ir%user_aer_opt_param
      ENDDO ! layers
    ENDDO ! channels
    transmission_scatt_ir_ad%OPDPAERLA(:,:)   = 0._jprb
    transmission_scatt_ir_ad%GPARAERA(:,:)    = 0._jprb
    transmission_scatt_ir_ad%GPARAER(:,:)     = 0._jprb
    transmission_scatt_ir_ad%azphaerup(:,:)   = 0._jprb
    transmission_scatt_ir_ad%azphaerdo(:,:)   = 0._jprb
  ENDIF ! opts%rt_ir%addaerosl

  IF (opts%rt_ir%addaerosl .OR. opts%rt_ir%addclouds) THEN
    transmission_scatt_ir_ad%OPDPAAER(:,:)    = 0._jprb
    transmission_scatt_ir_ad%OPDPSAER(:,:)    = 0._jprb
    transmission_scatt_ir_ad%azphaerupa(:,:)  = 0._jprb
    transmission_scatt_ir_ad%azphaerdoa(:,:)  = 0._jprb
  ENDIF
!-----Compute relative humidity-----------------------------------------------------------
  IF (opts%rt_ir%addaerosl .AND. .NOT. opts%rt_ir%user_aer_opt_param) THEN
    DO j = 1, nprofiles
      DO lay = nlayers, 1,  - 1
        IF (aux%RELHUMREF(lay, j) > 99._jprb) THEN
          aux_ad%RELHUM(lay, j) = 0._jprb
        ENDIF
        ircld_ad%wmixave(lay, j) = ircld_ad%wmixave(lay, j) +                                      &
          & aux_ad%RELHUM(lay, j) * 100._jprb * 1e-6_jprb * 0.622_jprb * ircld%xpresave(lay, j) /  &
          & (ircld%PPV(lay, j) * (0.622_jprb + ircld%wmixave(lay, j) * 1e-6_jprb * 0.622_jprb))
        ircld_ad%wmixave(lay, j) = ircld_ad%wmixave(lay, j) -                                             &
          & aux_ad%RELHUM(lay, j) * 100._jprb * (1e-6_jprb * 0.622_jprb) ** 2 * ircld%xpresave(lay, j) *  &
          & ircld%wmixave(lay, j) * ircld%PPV(lay, j) /                                                   &
          & (ircld%PPV(lay, j) * (0.622_jprb + ircld%wmixave(lay, j) * 1e-6_jprb * 0.622_jprb)) ** 2
        ircld_ad%PPV(lay, j)     = ircld_ad%PPV(lay, j) -                                                 &
          & aux_ad%RELHUM(lay, j) * 100._jprb * ircld%wmixave(lay, j) *                                   &
          & 1e-6_jprb * 0.622_jprb * ircld%xpresave(lay, j) *                                             &
          & (0.622_jprb + ircld%wmixave(lay, j) * 1e-6_jprb * 0.622_jprb) /                               &
          & (ircld%PPV(lay, j) * (0.622_jprb + ircld%wmixave(lay, j) * 1e-6_jprb * 0.622_jprb)) ** 2
        IF(opts%interpolation%lgradp) ircld_ad%xpresave(lay, j) = ircld_ad%xpresave(lay, j) +             &
          &    100._jprb * ircld%wmixave(lay, j) * 1.e-6_jprb * 0.622_jprb * aux_ad%relhum(lay, j) /      &
          &   (ircld%ppv(lay, j) * (0.622_jprb + ircld%wmixave(lay, j) * 1.e-6_jprb * 0.622_jprb))
!---------Compute vater vapour partial pressure-------------------------------------------
        ircld_ad%PPV(lay, j)     = ircld_ad%PPV(lay, j) / 100._jprb
        IF (ircld%TAVE(lay, j) > T00) THEN
          ircld_ad%ESW(lay, j) = ircld_ad%ESW(lay, j) + ircld_ad%PPV(lay, j)
        ELSE IF (ircld%TAVE(lay, j) > TI .AND. ircld%TAVE(lay, j) <= T00) THEN
          ircld_ad%ESI(lay, j)  = ircld_ad%ESI(lay, j) + ircld_ad%PPV(lay, j)
          ircld_ad%ESW(lay, j)  =      &
            & ircld_ad%ESW(lay, j) + ircld_ad%PPV(lay, j) * ((ircld%TAVE(lay, j) - TI) / (T00 - TI)) ** 2
          ircld_ad%ESI(lay, j)  =      &
            & ircld_ad%ESI(lay, j) - ircld_ad%PPV(lay, j) * ((ircld%TAVE(lay, j) - TI) / (T00 - TI)) ** 2
          ircld_ad%TAVE(lay, j) = ircld_ad%TAVE(lay, j) +                           &
            & ircld_ad%PPV(lay, j) * (ircld%ESW(lay, j) - ircld%ESI(lay, j)) * 2 *  &
            & ((ircld%TAVE(lay, j) - TI) / (T00 - TI) ** 2)
        ELSE IF (ircld%TAVE(lay, j) <= TI) THEN
          ircld_ad%ESI(lay, j) = ircld_ad%ESI(lay, j) + ircld_ad%PPV(lay, j)
        ENDIF
        ircld_ad%TAVE(lay, j) = ircld_ad%TAVE(lay, j) +                                    &
          & ircld_ad%ESW(lay, j) * ircld%ESW(lay, j) * 17.502_jprb * (T00 - 32.19_jprb) /  &
          & (ircld%TAVE(lay, j) - 32.19_jprb) ** 2
        ircld_ad%TAVE(lay, j) = ircld_ad%TAVE(lay, j) +      &
          & ircld_ad%ESI(lay, j) * ircld%ESI(lay, j) * 22.587_jprb * (T00 + 0.7_jprb) /     &
          & (ircld%TAVE(lay, j) + 0.7_jprb) ** 2
!-----------------------------------------------------------------------------------------
      ENDDO
      DO lay = nlayers, 1,  - 1
        lev = lay + 1
        profiles_ad(j)%q(lev - 1) = profiles_ad(j)%q(lev - 1) + ircld_ad%wmixave(lay, j) / 2._jprb
        profiles_ad(j)%q(lev)     = profiles_ad(j)%q(lev) + ircld_ad%wmixave(lay, j) / 2._jprb
        profiles_ad(j)%t(lev - 1) = profiles_ad(j)%t(lev - 1) + ircld_ad%tave(lay, j) / 2._jprb
        profiles_ad(j)%t(lev)     = profiles_ad(j)%t(lev) + ircld_ad%tave(lay, j) / 2._jprb
        IF (opts%interpolation%lgradp) THEN
          profiles_ad(j)%p(lev - 1) = profiles_ad(j)%p(lev - 1) + ircld_ad%xpresave(lay, j) / 2._jprb
          profiles_ad(j)%p(lev)     = profiles_ad(j)%p(lev) + ircld_ad%xpresave(lay, j) / 2._jprb
        ENDIF
      ENDDO
    ENDDO
  ENDIF
!-----------------------------------------------------------------------------------------
  opdpcldl    = 0._jprb
  opdpaerl    = 0._jprb
  opdpcldlsun = 0._jprb
  opdpaerlsun = 0._jprb
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_AD', 1_jpim, ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE INT_PHASE_FN_AD(MUSAT, MUSAT_AD, MUSUN, MUSUN_AD, RELAZI, ZMINPHADIFF, &
                             PHA, COSPHA, IPHA, PHASINT_AD, PHA_AD)
    ! Interpolate phase function to scattering angle
    ! PHA_AD may be omitted if the phase function is static
    REAL(KIND=JPRB),           INTENT(IN)    :: MUSAT, MUSUN, RELAZI
    REAL(KIND=JPRB),           INTENT(INOUT) :: MUSAT_AD, MUSUN_AD
    REAL(KIND=JPRB),           INTENT(IN)    :: ZMINPHADIFF
    REAL(KIND=JPRB),           INTENT(IN)    :: PHA(:)
    REAL(KIND=JPRB),           INTENT(IN)    :: COSPHA(:)
    INTEGER(KIND=JPIM),        INTENT(IN)    :: IPHA(:)
    REAL(KIND=JPRB), OPTIONAL, INTENT(INOUT) :: PHA_AD(:)
    REAL(KIND=JPRB),           INTENT(INOUT) :: PHASINT_AD

    INTEGER(KIND=JPIM) :: IKK, KK
    REAL(KIND=JPRB)    :: ZTMPX, ZTMPX_AD
    REAL(KIND=JPRB)    :: SCATTANGLE, SCATTANGLE_AD, DELTAP, DELTAP_AD, DELTA

    ZTMPX = SQRT((1._jprb - MUSAT ** 2) * (1._jprb - MUSUN ** 2))

    ZTMPX_AD      = 0._JPRB
    SCATTANGLE_AD = 0._JPRB
    DELTAP_AD     = 0._JPRB

    SCATTANGLE    = MUSAT * MUSUN + ZTMPX * COS(RELAZI * DEG2RAD)
    IKK           = MAX(1_JPIM, INT(ACOS(SCATTANGLE) * ZMINPHADIFF, JPIM))
    KK            = IPHA(IKK) - 1_JPIM
    DELTAP        = PHA(KK + 1) - PHA(KK)
    DELTA         = COSPHA(KK) - COSPHA(KK + 1)

    IF (PRESENT(PHA_AD)) THEN
      PHA_AD(KK) = PHA_AD(KK) + PHASINT_AD
      DELTAP_AD = DELTAP_AD + PHASINT_AD * (COSPHA(KK) - SCATTANGLE) / DELTA
      SCATTANGLE_AD = SCATTANGLE_AD - DELTAP * PHASINT_AD / DELTA
      PHA_AD(KK + 1) = PHA_AD(KK + 1) + DELTAP_AD
      PHA_AD(KK) = PHA_AD(KK) - DELTAP_AD
    ELSE
      SCATTANGLE_AD = SCATTANGLE_AD - DELTAP * PHASINT_AD / DELTA
    ENDIF

    MUSAT_AD = MUSAT_AD + SCATTANGLE_AD * MUSUN
    MUSUN_AD = MUSUN_AD + SCATTANGLE_AD * MUSAT
    ZTMPX_AD = ZTMPX_AD + SCATTANGLE_AD * COS(RELAZI * DEG2RAD)

    IF (ABS(MUSAT) == 1._jprb .OR. ABS(MUSUN) == 1._jprb) THEN
      ZTMPX_AD = 0._jprb
    ELSE
      MUSAT_AD = MUSAT_AD - (1._jprb - MUSUN ** 2) * MUSAT * ZTMPX_AD / ZTMPX
      MUSUN_AD = MUSUN_AD - (1._jprb - MUSAT ** 2) * MUSUN * ZTMPX_AD / ZTMPX
    ENDIF

  END SUBROUTINE INT_PHASE_FN_AD

END SUBROUTINE rttov_opdpscattir_ad
