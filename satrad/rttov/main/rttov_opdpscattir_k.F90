!    Set up aerosols optical parameters for a climatological profile
SUBROUTINE rttov_opdpscattir_k( &
            & nlayers,                        &
            & chanprof,                       &
            & opts,                           &
            & aux,                            &
            & aux_k,                          &
            & profiles,                       &
            & profiles_k,                     &
            & aer_opt_param,                  &
            & cld_opt_param,                  &
            & solar,                          &
            & coef,                           &
            & coef_scatt_ir,                  &
            & raytracing,                     &
            & raytracing_k,                   &
            & transmission_scatt_ir,          &
            & transmission_scatt_ir_k,        &
            & transmission_scatt_ir_stream,   &
            & transmission_scatt_ir_stream_k, &
            & optp,                           &
            & ircld,                          &
            & ircld_k)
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
!     1.1         05/02/2007   Removed polarisation R Saunders
!     1.2         15/09/2009   User defined ToA. Layers distinct from levels (P.Rayer)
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
  TYPE(rttov_chanprof            ), INTENT(IN)    :: chanprof  (:)
  TYPE(rttov_options )            , INTENT(IN)    :: opts
  TYPE(profile_type              ), INTENT(IN)    :: profiles  (:)
  TYPE(profile_type              ), INTENT(INOUT) :: profiles_k(size(chanprof))
  TYPE(rttov_opt_param), OPTIONAL , INTENT(IN)    :: aer_opt_param
  TYPE(rttov_opt_param), OPTIONAL , INTENT(IN)    :: cld_opt_param
  LOGICAL(KIND=jplm)              , INTENT(IN)    :: solar(size(chanprof))
  TYPE(profile_aux               ), INTENT(IN)    :: aux
  TYPE(profile_aux               ), INTENT(INOUT) :: aux_k
  TYPE(rttov_coef                ), INTENT(IN)    :: coef
  TYPE(transmission_scatt_ir_type), INTENT(IN)    :: transmission_scatt_ir
  TYPE(transmission_scatt_ir_type), INTENT(INOUT) :: transmission_scatt_ir_k
  TYPE(transmission_scatt_ir_type), INTENT(IN)    :: transmission_scatt_ir_stream
  TYPE(transmission_scatt_ir_type), INTENT(INOUT) :: transmission_scatt_ir_stream_k
  TYPE(rttov_coef_scatt_ir       ), INTENT(IN)    :: coef_scatt_ir
  TYPE(rttov_optpar_ir           ), INTENT(IN)    :: optp
  TYPE(ircld_type),                 INTENT(IN)    :: ircld
  TYPE(ircld_type),                 INTENT(INOUT) :: ircld_k
  TYPE(raytracing_type), INTENT(IN)    :: raytracing
  TYPE(raytracing_type), INTENT(INOUT) :: raytracing_k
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
  REAL   (KIND=jprb) :: absch_k
  REAL   (KIND=jprb) :: scach_k
  REAL   (KIND=jprb) :: bparh_k
  REAL   (KIND=jprb) :: afac
  REAL   (KIND=jprb) :: sfac
  REAL   (KIND=jprb) :: gfac
  REAL   (KIND=jprb) :: deltaice
  REAL   (KIND=jprb) :: delth
  REAL   (KIND=jprb) :: frach_k
  REAL   (KIND=jprb) :: phasint_k
  REAL   (KIND=jprb) :: musat_k
  REAL   (KIND=jprb) :: musun_k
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
  REAL   (KIND=jprb) :: phash_k    (coef_scatt_ir%fmv_aer_ph)
  REAL   (KIND=jprb) :: phasice    (coef_scatt_ir%fmv_icl_ph)
  REAL   (KIND=jprb) :: phasice_k  (coef_scatt_ir%fmv_icl_ph)
  REAL   (KIND=jprb) :: deltap     (coef_scatt_ir%fmv_icl_ph)
  INTEGER(KIND=jpim) :: nchannels
  
  REAL(KIND=JPRB)  :: abso, abso_k
  REAL(KIND=JPRB)  :: sca,  sca_k
  REAL(KIND=JPRB)  :: bpr,  bpr_k
  REAL(KIND=JPRB)  :: asym, asym_k

  REAL   (KIND=JPRB) :: ZHOOK_HANDLE
!-----End of header-----------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_K', 0_jpim, ZHOOK_HANDLE)
  nchannels        = size(chanprof)
  OPD              = 0._jprb
  OPDSUN           = 0._jprb
  FRACH_K          = 0._jprb
  ABSCH_K          = 0._jprb
  SCACH_K          = 0._jprb
  BPARH_K          = 0._jprb
  PHASINT_K        = 0._jprb
  MUSAT_K          = 0._jprb
  MUSUN_K          = 0._jprb
  PHASH_K          = 0._jprb
  PHASICE_K        = 0._jprb
  opdpaerl(:,:)    = 0._jprb
  opdpaerlsun(:,:) = 0._jprb
  opdpcldl(:,:)    = 0._jprb
  opdpcldlsun(:,:) = 0._jprb
  abso_k           = 0._jprb
  sca_k            = 0._jprb
  bpr_k            = 0._jprb
  asym_k           = 0._jprb

  ! transmission_scatt_ir_k and transmission_scatt_ir_stream_k are initialised in rttov_k

!-----Compute optical parameters for each stream------------------------------------------
  DO j = nchannels, 1,  - 1
    ich = chanprof(j)%chan
    ipf = chanprof(j)%prof
    DO ist = ircld%nstream(ipf), 0,  - 1
      IF (ist == 0) THEN
        IF (opts%rt_ir%addaerosl) THEN
          DO lay = nlayers, 1,  - 1
            lev = lay + 1
            opd = opd + transmission_scatt_ir_stream_k%opdpac(IST, J, lev)
            transmission_scatt_ir_stream_k%opdpacl(ist, j, lay) =      &
              & transmission_scatt_ir_stream_k%opdpacl(ist, j, lay) + opd
            opdpaerl(j, lay)                                    =      &
              & opdpaerl(j, lay) + transmission_scatt_ir_stream_k%opdpacl(ist, j, lay)
            IF (solar(j)) THEN
              opdsun = opdsun + transmission_scatt_ir_stream_k%opdpacsun(ist, j, lev)
              transmission_scatt_ir_stream_k%opdpaclsun(ist, j, lay) =      &
                & transmission_scatt_ir_stream_k%opdpaclsun(ist, j, lay) + opdsun
              opdpaerlsun(j, lay)                                    =      &
                & opdpaerlsun(j, lay) + transmission_scatt_ir_stream_k%opdpaclsun(ist, j, lay)
              transmission_scatt_ir_k%opdpsaer(j, lay)               = transmission_scatt_ir_k%opdpsaer(j, lay) + &
                & transmission_scatt_ir_stream_k%opdpsca(ist, j, lay) *                                           &
                & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ich)
              raytracing_k%pathsat(lay, j)                           = raytracing_k%pathsat(lay, j) +             &
                & transmission_scatt_ir_stream_k%opdpsca(ist, j, lay) * transmission_scatt_ir%opdpsaer(j, lay) *  &
                & coef%ff_gam(ich)
              raytracing_k%pathsun(lay, j)                           = raytracing_k%pathsun(lay, j) +             &
                & transmission_scatt_ir_stream_k%opdpsca(ist, j, lay) * transmission_scatt_ir%opdpsaer(j, lay) *  &
                & coef%ff_gam(ich)
              transmission_scatt_ir_k%opdpaaer(j, lay)               = transmission_scatt_ir_k%opdpaaer(j, lay) + &
                & transmission_scatt_ir_stream_k%opdpabs(ist, j, lay) *                                           &
                & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ich)
              raytracing_k%pathsat(lay, j)                           = raytracing_k%pathsat(lay, j) +             &
                & transmission_scatt_ir_stream_k%opdpabs(ist, j, lay) * transmission_scatt_ir%opdpaaer(j, lay) *  &
                & coef%ff_gam(ich)
              raytracing_k%pathsun(lay, j)                           = raytracing_k%pathsun(lay, j) +             &
                & transmission_scatt_ir_stream_k%opdpabs(ist, j, lay) * transmission_scatt_ir%opdpaaer(j, lay) *  &
                & coef%ff_gam(ich)
              transmission_scatt_ir_k%azphaerdoa(j, lay)             =      &
                & transmission_scatt_ir_k%azphaerdoa(j, lay) + transmission_scatt_ir_stream_k%azphacdo(ist, j, lay)
              transmission_scatt_ir_k%azphaerupa(j, lay)             =      &
                & transmission_scatt_ir_k%azphaerupa(j, lay) + transmission_scatt_ir_stream_k%azphacup(ist, j, lay)
            ENDIF
          ENDDO
          opd = 0._jprb
          opdsun = 0._jprb
          transmission_scatt_ir_stream_k%opdpac(IST, J, 1)    = 0._jprb
          transmission_scatt_ir_stream_k%opdpacsun(IST, J, 1) = 0._jprb
        ELSE IF (opts%rt_ir%addclouds) THEN
          transmission_scatt_ir_stream_k%opdpaclsun(ist, j, :) = 0._jprb
          transmission_scatt_ir_stream_k%OPDPACSUN(IST, J, :)  = 0._jprb
          transmission_scatt_ir_stream_k%OPDPACL(IST, J, :)    = 0._jprb
          transmission_scatt_ir_stream_k%opdpac(ist, j, :)     = 0._jprb
          transmission_scatt_ir_stream_k%azphacup(ist, j, :)   = 0._jprb
          transmission_scatt_ir_stream_k%azphacdo(ist, j, :)   = 0._jprb
        ENDIF
      ELSE
        IF (opts%rt_ir%addclouds) THEN
          DO lay = nlayers, 1,  - 1
            lev = lay + 1
            opd = opd + transmission_scatt_ir_stream_k%opdpac(ist, j, lev)
            transmission_scatt_ir_stream_k%opdpacl(ist, j, lay) =      &
              & transmission_scatt_ir_stream_k%opdpacl(ist, j, lay) + opd
            opdpcldl(j, lay)                                    =      &
              & opdpcldl(j, lay) + transmission_scatt_ir_stream_k%opdpacl(ist, j, lay) * ircld%icldarr(ist, lay, ipf)
            opdpaerl(j, lay)                                    =      &
              & opdpaerl(j, lay) + transmission_scatt_ir_stream_k%opdpacl(ist, j, lay)
            IF (solar(j)) THEN
              opdsun = opdsun + transmission_scatt_ir_stream_k%opdpacsun(ist, j, lev)
              transmission_scatt_ir_stream_k%opdpaclsun(ist, j, lay) =      &
                & transmission_scatt_ir_stream_k%opdpaclsun(ist, j, lay) + opdsun
              opdpcldlsun(j, lay)                                    = opdpcldlsun(j, lay) +      &
                & transmission_scatt_ir_stream_k%opdpaclsun(ist, j, lay) * ircld%icldarr(ist, lay, ipf)
              opdpaerlsun(j, lay)                                    =      &
                & opdpaerlsun(j, lay) + transmission_scatt_ir_stream_k%opdpaclsun(ist, j, lay)
              IF ((ircld%icldarr(ist, lay, ipf) * transmission_scatt_ir%opdps(j, lay) +      &
                & transmission_scatt_ir%opdpsaer(j, lay)) /= 0._jprb) THEN
                raytracing_k%pathsun(lay, j)               = raytracing_k%pathsun(lay, j) +      &
                  & transmission_scatt_ir_stream_k%OPDPSCA(IST, J, lay) * coef%ff_gam(ICH) *     &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay)
                raytracing_k%pathsun(lay, j)               = raytracing_k%pathsun(lay, j) +      &
                  & transmission_scatt_ir_stream_k%OPDPSCA(IST, J, lay) * coef%ff_gam(ICH) *     &
                  & transmission_scatt_ir%OPDPSAER(J, lay)
                transmission_scatt_ir_k%OPDPS(J, lay)      = transmission_scatt_ir_k%OPDPS(J, lay) +      &
                  & transmission_scatt_ir_stream_k%OPDPSCA(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH)
                transmission_scatt_ir_k%OPDPSAER(J, lay)   = transmission_scatt_ir_k%OPDPSAER(J, lay) +      &
                  & transmission_scatt_ir_stream_k%OPDPSCA(IST, J, lay) *                                    &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH)
                raytracing_k%pathsat(lay, j)               = raytracing_k%pathsat(lay, j) +      &
                  & transmission_scatt_ir_stream_k%OPDPSCA(IST, J, lay) * coef%ff_gam(ICH) *     &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay)
                raytracing_k%pathsat(lay, j)               = raytracing_k%pathsat(lay, j) +      &
                  & transmission_scatt_ir_stream_k%OPDPSCA(IST, J, lay) * coef%ff_gam(ICH) *     &
                  & transmission_scatt_ir%OPDPSAER(J, lay)
                raytracing_k%pathsun(lay, j)               = raytracing_k%pathsun(lay, j) +      &
                  & transmission_scatt_ir_stream_k%OPDPABS(IST, J, lay) * coef%ff_gam(ICH) *     &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPA(J, lay)
                raytracing_k%pathsun(lay, j)               = raytracing_k%pathsun(lay, j) +      &
                  & transmission_scatt_ir_stream_k%OPDPABS(IST, J, lay) * coef%ff_gam(ICH) *     &
                  & transmission_scatt_ir%OPDPAAER(J, lay)
                transmission_scatt_ir_k%OPDPA(J, lay)      = transmission_scatt_ir_k%OPDPA(J, lay) +      &
                  & transmission_scatt_ir_stream_k%OPDPABS(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH)
                transmission_scatt_ir_k%OPDPAAER(J, lay)   = transmission_scatt_ir_k%OPDPAAER(J, lay) +      &
                  & transmission_scatt_ir_stream_k%OPDPABS(IST, J, lay) *                                    &
                  & (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH)
                raytracing_k%pathsat(lay, j)               = raytracing_k%pathsat(lay, j) +      &
                  & transmission_scatt_ir_stream_k%OPDPABS(IST, J, lay) * coef%ff_gam(ICH) *     &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPA(J, lay)
                raytracing_k%pathsat(lay, j)               = raytracing_k%pathsat(lay, j) +      &
                  & transmission_scatt_ir_stream_k%OPDPABS(IST, J, lay) * coef%ff_gam(ICH) *     &
                  & transmission_scatt_ir%OPDPAAER(J, lay)
                transmission_scatt_ir_k%OPDPSAER(J, lay)   = transmission_scatt_ir_k%OPDPSAER(J, lay) -            &
                  & transmission_scatt_ir_stream_k%AZPHACDO(IST, J, lay) * transmission_scatt_ir%AZPHDO(J, lay) *  &
                  & transmission_scatt_ir%OPDPS(J, lay) * ircld%ICLDARR(IST, lay, ipf) / (                         &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                           &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_k%OPDPS(J, lay)      = transmission_scatt_ir_k%OPDPS(J, lay) -       &
                  & transmission_scatt_ir_stream_k%AZPHACDO(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHDO(J, lay) * transmission_scatt_ir%OPDPS(J, lay) / (         &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                   &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_k%OPDPS(J, lay)      = transmission_scatt_ir_k%OPDPS(J, lay) +       &
                  & transmission_scatt_ir_stream_k%AZPHACDO(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHDO(J, lay) / (                                               &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                   &
                  & transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_k%AZPHDO(J, lay)     = transmission_scatt_ir_k%AZPHDO(J, lay) +             &
                  & transmission_scatt_ir_stream_k%AZPHACDO(IST, J, lay) * transmission_scatt_ir%OPDPS(J, lay) *  &
                  & ircld%ICLDARR(IST, lay, ipf) / (ircld%ICLDARR(IST, lay, ipf) *                                &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_k%OPDPSAER(J, lay)   = transmission_scatt_ir_k%OPDPSAER(J, lay) -    &
                  & transmission_scatt_ir_stream_k%AZPHACDO(IST, J, lay) *                                 &
                  & transmission_scatt_ir%AZPHAERDOA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (  &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                   &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_k%OPDPS(J, lay)      = transmission_scatt_ir_k%OPDPS(J, lay) -       &
                  & transmission_scatt_ir_stream_k%AZPHACDO(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHAERDOA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (  &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                   &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_k%OPDPSAER(J, lay)   = transmission_scatt_ir_k%OPDPSAER(J, lay) +    &
                  & transmission_scatt_ir_stream_k%AZPHACDO(IST, J, lay) *                                 &
                  & transmission_scatt_ir%AZPHAERDOA(J, lay) / (ircld%ICLDARR(IST, lay, ipf) *             &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_k%AZPHAERDOA(J, lay) = transmission_scatt_ir_k%AZPHAERDOA(J, lay) +  &
                  & transmission_scatt_ir_stream_k%AZPHACDO(IST, J, lay) *                                 &
                  & transmission_scatt_ir%OPDPSAER(J, lay) / (ircld%ICLDARR(IST, lay, ipf) *               &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_k%OPDPSAER(J, lay)   = transmission_scatt_ir_k%OPDPSAER(J, lay) -    &
                  & transmission_scatt_ir_stream_k%AZPHACUP(IST, J, lay) *                                 &
                  & transmission_scatt_ir%AZPHUP(J, lay) * transmission_scatt_ir%OPDPS(J, lay) *           &
                  & ircld%ICLDARR(IST, lay, ipf) / (ircld%ICLDARR(IST, lay, ipf) *                         &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_k%OPDPS(J, lay)      = transmission_scatt_ir_k%OPDPS(J, lay) -       &
                  & transmission_scatt_ir_stream_k%AZPHACUP(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHUP(J, lay) * transmission_scatt_ir%OPDPS(J, lay) / (         &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                   &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_k%OPDPS(J, lay)      = transmission_scatt_ir_k%OPDPS(J, lay) +       &
                  & transmission_scatt_ir_stream_k%AZPHACUP(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHUP(J, lay) / (                                               &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                   &
                  & transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_k%AZPHUP(J, lay)     = transmission_scatt_ir_k%AZPHUP(J, lay) +            &
                  & transmission_scatt_ir_stream_k%AZPHACUP(IST, J, lay) * transmission_scatt_ir%OPDPS(J, lay) * &
                  & ircld%ICLDARR(IST, lay, ipf) / (ircld%ICLDARR(IST, lay, ipf) *                               &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_k%OPDPSAER(J, lay)   = transmission_scatt_ir_k%OPDPSAER(J, lay) -    &
                  & transmission_scatt_ir_stream_k%AZPHACUP(IST, J, lay) *                                 &
                  & transmission_scatt_ir%AZPHAERUPA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (  &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                   &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_k%OPDPS(J, lay)      = transmission_scatt_ir_k%OPDPS(J, lay) -       &
                  & transmission_scatt_ir_stream_k%AZPHACUP(IST, J, lay) * ircld%ICLDARR(IST, lay, ipf) *  &
                  & transmission_scatt_ir%AZPHAERUPA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay) / (  &
                  & ircld%ICLDARR(IST, lay, ipf) * transmission_scatt_ir%OPDPS(J, lay) +                   &
                  & transmission_scatt_ir%OPDPSAER(J, lay)) ** 2
                transmission_scatt_ir_k%OPDPSAER(J, lay)   = transmission_scatt_ir_k%OPDPSAER(J, lay) +    &
                  & transmission_scatt_ir_stream_k%AZPHACUP(IST, J, lay) *                                 &
                  & transmission_scatt_ir%AZPHAERUPA(J, lay) / (ircld%ICLDARR(IST, lay, ipf) *             &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
                transmission_scatt_ir_k%AZPHAERUPA(J, lay) = transmission_scatt_ir_k%AZPHAERUPA(J, lay) +  &
                  & transmission_scatt_ir_stream_k%AZPHACUP(IST, J, lay) *                                 &
                  & transmission_scatt_ir%OPDPSAER(J, lay) / (ircld%ICLDARR(IST, lay, ipf) *               &
                  & transmission_scatt_ir%OPDPS(J, lay) + transmission_scatt_ir%OPDPSAER(J, lay))
              ELSE
                transmission_scatt_ir_stream_k%AZPHACUP(IST, J, lay) = 0._jprb
                transmission_scatt_ir_stream_k%AZPHACDO(IST, J, lay) = 0._jprb
                transmission_scatt_ir_stream_k%OPDPSCA(IST, J, lay)  = 0._jprb
                transmission_scatt_ir_stream_k%OPDPABS(IST, J, lay)  = 0._jprb
              ENDIF
            ENDIF
          ENDDO
          opd = 0._jprb
          opdsun = 0._jprb
          transmission_scatt_ir_stream_k%opdpac(ist, j, 1)    = 0._jprb
          transmission_scatt_ir_stream_k%opdpacsun(ist, j, 1) = 0._jprb
        ENDIF
      ENDIF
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
          transmission_scatt_ir_k%OPDPCLDLA(J, lay) = transmission_scatt_ir_k%OPDPCLDLA(J, lay) +    &
            & OPDPCLDLSUN(J, lay) * (raytracing%pathsat(lay, ipf) + raytracing%pathsun(lay, ipf)) * coef%ff_gam(ICH)
          raytracing_k%pathsat(lay, j)              = raytracing_k%pathsat(lay, j) +      &
            & OPDPCLDLSUN(J, lay) * transmission_scatt_ir%OPDPCLDLA(J, lay) * coef%ff_gam(ICH)
          raytracing_k%pathsun(lay, j)              = raytracing_k%pathsun(lay, j) +      &
            & OPDPCLDLSUN(J, lay) * transmission_scatt_ir%OPDPCLDLA(J, lay) * coef%ff_gam(ICH)
          IF (transmission_scatt_ir%OPDPS(J, lay) /= 0._JPRB) THEN
            transmission_scatt_ir_k%AZPHUPTOT(J, lay) = transmission_scatt_ir_k%AZPHUPTOT(J, lay) +  &
              & transmission_scatt_ir_k%AZPHUP(J, lay) / transmission_scatt_ir%OPDPS(J, lay)
            transmission_scatt_ir_k%OPDPS(J, lay)     = transmission_scatt_ir_k%OPDPS(J, lay) -      &
              & transmission_scatt_ir_k%AZPHUP(J, lay) * transmission_scatt_ir%AZPHUPTOT(J, lay) /   &
              & (transmission_scatt_ir%OPDPS(J, lay) ** 2)
            transmission_scatt_ir_k%AZPHDOTOT(J, lay) = transmission_scatt_ir_k%AZPHDOTOT(J, lay) +  &
              & transmission_scatt_ir_k%AZPHDO(J, lay) / transmission_scatt_ir%OPDPS(J, lay)
            transmission_scatt_ir_k%OPDPS(J, lay)     = transmission_scatt_ir_k%OPDPS(J, lay) -      &
              & transmission_scatt_ir_k%AZPHDO(J, lay) * transmission_scatt_ir%AZPHDOTOT(J, lay) /   &
              & (transmission_scatt_ir%OPDPS(J, lay) ** 2)
          ENDIF
        ENDIF
        transmission_scatt_ir_k%OPDPCLDLA(J, lay) = transmission_scatt_ir_k%OPDPCLDLA(J, lay) +  &
          & OPDPCLDL(J, lay) * raytracing%pathsat(lay, ipf) * coef%ff_gam(ICH)
        raytracing_k%pathsat(lay, j)              = raytracing_k%pathsat(lay, j) +               &
          & OPDPCLDL(J, lay) * transmission_scatt_ir%OPDPCLDLA(J, lay) * coef%ff_gam(ICH)
        transmission_scatt_ir_k%OPDPA(J, lay)     =      &
          & transmission_scatt_ir_k%OPDPA(J, lay) + transmission_scatt_ir_k%OPDPCLDLA(J, lay)
        transmission_scatt_ir_k%OPDPS(J, lay)     = transmission_scatt_ir_k%OPDPS(J, lay) +      &
          & transmission_scatt_ir_k%OPDPCLDLA(J, lay) * transmission_scatt_ir%GPAR(J, lay)
        transmission_scatt_ir_k%GPAR(J, lay)      = transmission_scatt_ir_k%GPAR(J, lay) +       &
          & transmission_scatt_ir_k%OPDPCLDLA(J, lay) * transmission_scatt_ir%OPDPS(J, lay)
        IF (transmission_scatt_ir%OPDPS(J, lay) /= 0._JPRB) THEN
          transmission_scatt_ir_k%GPARTOT(J, lay) = transmission_scatt_ir_k%GPARTOT(J, lay) +    &
            & transmission_scatt_ir_k%GPAR(J, lay) / transmission_scatt_ir%OPDPS(J, lay)
          transmission_scatt_ir_k%OPDPS(J, lay)   = transmission_scatt_ir_k%OPDPS(J, lay) -      &
            & transmission_scatt_ir_k%GPAR(J, lay) * transmission_scatt_ir%GPARTOT(J, lay) /     &
            & (transmission_scatt_ir%OPDPS(J, lay) ** 2)
        ENDIF

        IF (opts%rt_ir%user_cld_opt_param) THEN
          ! Input optical parameters are static

          IF (solar(j)) THEN
!-------------Average phase function for the downward scattered solar beam------------------
            MUSAT       =  - 1._jprb / raytracing%pathsat(lay, ipf)
            MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
            ZMINPHADIFF = 1._jprb / (cld_opt_param%minphadiff * deg2rad)

            PHASINT_K = PHASINT_K + transmission_scatt_ir_k%AZPHDOTOT(j, lay) * &
                      & cld_opt_param%sca(j,lay) * raytracing%LTICK(nlayers + 1 - lay, ipf)
            ! AZPHDOCLS(:,:,1) is the direct PHASINT
            raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) + &
                       & transmission_scatt_ir_k%AZPHDOTOT(j, lay) * cld_opt_param%sca(j,lay) *   &
                       & transmission_scatt_ir%AZPHDOCLS(j, lay, 1)

            CALL INT_PHASE_FN_K(MUSAT, MUSAT_K, MUSUN, MUSUN_K, RELAZI, ZMINPHADIFF,  &
                                cld_opt_param%pha(j,lay,:), cld_opt_param%cosphangle, &
                                cld_opt_param%iphangle, PHASINT_K)

            MUSAT_K = -1._jprb * MUSAT_K
            PHASINT_K = 0._jprb
!-------------Average phase function for the upward scattered solar beam------
            MUSAT     = -1._jprb * MUSAT

            PHASINT_K = PHASINT_K + transmission_scatt_ir_k%AZPHUPTOT(j, lay) * &
                      & cld_opt_param%sca(j,lay) * raytracing%LTICK(nlayers + 1 - lay, ipf)
            ! AZPHUPCLS(:,:,1) is the direct PHASINT
            raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) + &
                       & transmission_scatt_ir_k%AZPHUPTOT(j, lay) * cld_opt_param%sca(j,lay) *   &
                       & transmission_scatt_ir%AZPHUPCLS(j, lay, 1)

            CALL INT_PHASE_FN_K(MUSAT, MUSAT_K, MUSUN, MUSUN_K, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                cld_opt_param%pha(j,lay,:), cld_opt_param%cosphangle, &
                                cld_opt_param%iphangle, PHASINT_K)

            raytracing_k%pathsat(lay, j) = raytracing_k%pathsat(lay, j) - &
                                         & MUSAT_K / raytracing%pathsat(lay, ipf) ** 2
            raytracing_k%pathsun(lay, j) = raytracing_k%pathsun(lay, j) + &
                                         & MUSUN_K / raytracing%pathsun(lay, ipf) ** 2
            MUSAT_K = 0._jprb
            MUSUN_K = 0._jprb
            PHASINT_K = 0._jprb
          ENDIF

          raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) +   &
                                                   & transmission_scatt_ir_k%GPARTOT(J, lay) *    &
                                                   & cld_opt_param%sca(j,lay) * cld_opt_param%bpr(j,lay)
          raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) +   &
                                                   & transmission_scatt_ir_k%OPDPS(J, lay) *      &
                                                   & cld_opt_param%sca(j,lay)
          raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) +   &
                                                   & transmission_scatt_ir_k%OPDPA(J, lay) *      &
                                                   & cld_opt_param%abs(j,lay)
        ELSE
!-----------------------------------------------------------------------------------------
!                 For water clouds use stored optical parameters
!-----------------------------------------------------------------------------------------
          DO lctyp = 1, ncldtyp
            IF (ircld%cldtyp(lctyp, lay, ipf) /= 0) THEN
              ityp  = ircld%cldtyp(lctyp, lay, ipf)
              iconf = ityp
              IF (ITYP == 6_jpim .and. ish .EQ. 3_JPIM ) THEN
                CALL rttov_baran_calc_icloptpar (optp, ich, &
                       & profiles(IPF)%t(lay), profiles(IPF)%cloud(Ityp, lay), &
                       & abso, sca, bpr, asym)
              ENDIF

!-----------------Average phase function for the downward scattered solar beam------------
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
                        PHASICE(:)   = optp%optpicl(ish)%PHA(ICH1, k, :) +      &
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

                  transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%AZPHDOCLS(J, lay, ityp) *  &
                              & transmission_scatt_ir_k%AZPHDOTOT(J, lay)
                  transmission_scatt_ir_k%AZPHDOCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_k%AZPHDOCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%OPDPSCLS(J, lay, ityp) *    &
                              & transmission_scatt_ir_k%AZPHDOTOT(J, lay)
                  PHASINT_K = PHASINT_K + transmission_scatt_ir_k%AZPHDOCLS(J, lay, ityp)

                  CALL INT_PHASE_FN_K(MUSAT, MUSAT_K, MUSUN, MUSUN_K, RELAZI, ZMINPHADIFF, &
                                      PHASICE, coef_scatt_ir%fmv_icl_ph_val_cos,           &
                                      coef_scatt_ir%ifmv_icl_ph_val, PHASINT_K, PHASICE_K)

                  MUSAT_K = -1._jprb * MUSAT_K
                  PHASINT_K = 0._jprb
!-----------------Average phase function for the upward scattered solar beam--------------
                  MUSAT    = -1._jprb * MUSAT

                  transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%AZPHUPCLS(J, lay, ityp) *  &
                              & transmission_scatt_ir_k%AZPHUPTOT(J, lay)
                  transmission_scatt_ir_k%AZPHUPCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_k%AZPHUPCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%OPDPSCLS(J, lay, ityp) *    &
                              & transmission_scatt_ir_k%AZPHUPTOT(J, lay)
                  PHASINT_K = PHASINT_K + transmission_scatt_ir_k%AZPHUPCLS(J, lay, ityp)

                  CALL INT_PHASE_FN_K(MUSAT, MUSAT_K, MUSUN, MUSUN_K, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                      PHASICE, coef_scatt_ir%fmv_icl_ph_val_cos, &
                                      coef_scatt_ir%ifmv_icl_ph_val, PHASINT_K, PHASICE_K)

                  raytracing_k%pathsat(lay, j) = raytracing_k%pathsat(lay, j) - &
                                               & MUSAT_K / raytracing%pathsat(lay, ipf) ** 2
                  raytracing_k%pathsun(lay, j) = raytracing_k%pathsun(lay, j) + &
                                               & MUSUN_K / raytracing%pathsun(lay, ipf) ** 2

                  MUSAT_K = 0._jprb
                  MUSUN_K = 0._jprb
                  PHASINT_K = 0._jprb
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
                          aux_k%dg(lay, j) = aux_k%dg(lay, j) + PHASICE_K(kk) * deltap(kk) / DELTAice
                          PHASICE_K(kk)    = 0._jprb
                        ENDDO
                        EXIT
                      ENDIF
                    ENDDO
                  ELSE
                    ASYM_K = 0.0_JPRB
                    CALL RTTOV_BARAN_CALC_PHASE_AD( ASYM, ASYM_K, PHANGLE, PHASICE_K)
                  ENDIF

                ELSE
!-----------------------------------------------------------------------------------------
!                     Water clouds
!-----------------------------------------------------------------------------------------
                  ich1 = coef_scatt_ir%wcl_pha_index(ich)
!-----------------------Average phase function for the downward scattered solar beam------------
                  MUSAT       =  - 1._jprb / raytracing%pathsat(lay, ipf)
                  MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
                  ZMINPHADIFF = 1._jprb / (coef_scatt_ir%fmv_wcl_ph_val_min * deg2rad)

                  transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%AZPHDOCLS(J, lay, ityp) *  &
                              & transmission_scatt_ir_k%AZPHDOTOT(J, lay)
                  transmission_scatt_ir_k%AZPHDOCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_k%AZPHDOCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%OPDPSCLS(J, lay, ityp) *    &
                              & transmission_scatt_ir_k%AZPHDOTOT(J, lay)
                  PHASINT_K = PHASINT_K + transmission_scatt_ir_k%AZPHDOCLS(J, lay, ityp)

                  CALL INT_PHASE_FN_K(MUSAT, MUSAT_K, MUSUN, MUSUN_K, RELAZI, ZMINPHADIFF,                &
                                      optp%optpwcl(ityp)%PHA(ICH1,1,:), coef_scatt_ir%fmv_wcl_ph_val_cos, &
                                      coef_scatt_ir%ifmv_wcl_ph_val, PHASINT_K)

                  MUSAT_K = -1._jprb * MUSAT_K
                  PHASINT_K = 0._jprb
!-----------------Average phase function for the upward scattered solar beam--------------
                  MUSAT    = -1._jprb * MUSAT

                  transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%AZPHUPCLS(J, lay, ityp) *  &
                              & transmission_scatt_ir_k%AZPHUPTOT(J, lay)
                  transmission_scatt_ir_k%AZPHUPCLS(J, lay, ityp) =               &
                              & transmission_scatt_ir_k%AZPHUPCLS(J, lay, ityp) + &
                              & transmission_scatt_ir%OPDPSCLS(J, lay, ityp) *    &
                              & transmission_scatt_ir_k%AZPHUPTOT(J, lay)
                  PHASINT_K = PHASINT_K + transmission_scatt_ir_k%AZPHUPCLS(J, lay, ityp)

                  CALL INT_PHASE_FN_K(MUSAT, MUSAT_K, MUSUN, MUSUN_K, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                      optp%optpwcl(ityp)%PHA(ICH1,1,:), coef_scatt_ir%fmv_wcl_ph_val_cos, &
                                      coef_scatt_ir%ifmv_wcl_ph_val, PHASINT_K)

                  raytracing_k%pathsat(lay, j) = raytracing_k%pathsat(lay, j) - &
                                               & MUSAT_K / raytracing%pathsat(lay, ipf) ** 2
                  raytracing_k%pathsun(lay, j) = raytracing_k%pathsun(lay, j) + &
                                               & MUSUN_K / raytracing%pathsun(lay, ipf) ** 2

                  MUSAT_K = 0._jprb
                  MUSUN_K = 0._jprb
                  PHASINT_K = 0._jprb
                ENDIF
              ENDIF
              IF (ityp <= 5_jpim) THEN
                transmission_scatt_ir_k%GPAR(J, lay)           = 0._jprb
                transmission_scatt_ir_k%GPARCLS(J, lay, ityp)  = transmission_scatt_ir_k%GPARCLS(J, lay, ityp) +  &
                  & transmission_scatt_ir_k%GPARTOT(J, lay) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
                transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) = transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) + &
                  & transmission_scatt_ir_k%GPARTOT(J, lay) * transmission_scatt_ir%GPARCLS(J, lay, ityp)
                transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) =      &
                  & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) + transmission_scatt_ir_k%OPDPS(J, lay)
                profiles_k(j)%cloud(Ityp, lay)                 = profiles_k(j)%cloud(Ityp, lay) +      &
                  & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) * coef_scatt_ir%CONFAC(ICONF) *     &
                  & optp%optpwcl(ityp)%sca(ich, 1) * raytracing%LTICK(nlayers + 1 - lay, IPF)
                raytracing_k%LTICK(nlayers + 1 - lay, j)       = raytracing_k%LTICK(nlayers + 1 - lay, j) +      &
                  & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) * profiles(IPF)%cloud(Ityp, lay) *            &
                  & coef_scatt_ir%CONFAC(ICONF) * optp%optpwcl(ityp)%sca(ich, 1)
                transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) =      &
                  & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) + transmission_scatt_ir_k%OPDPA(J, lay)
                profiles_k(j)%cloud(Ityp, lay)                 = profiles_k(j)%cloud(Ityp, lay) +      &
                  & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) * coef_scatt_ir%CONFAC(ICONF) *     &
                  & optp%optpwcl(ityp)%abs(ich, 1) * raytracing%LTICK(nlayers + 1 - lay, IPF)
                raytracing_k%LTICK(nlayers + 1 - lay, j)       = raytracing_k%LTICK(nlayers + 1 - lay, j) +      &
                  & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) * profiles(IPF)%cloud(Ityp, lay) *            &
                  & coef_scatt_ir%CONFAC(ICONF) * optp%optpwcl(ityp)%abs(ich, 1)
              ELSE
!-----------------------------------------------------------------------------------------
!                 For ice clouds optical parameters are computed using regression
!                 coefficients
!-----------------------------------------------------------------------------------------
                IF( ish .LE. 2_JPIM ) THEN
                  transmission_scatt_ir_k%GPARCLS(J, lay, ityp)  =     &
                    & transmission_scatt_ir_k%GPARCLS(J, lay, ityp) +  &
                    & transmission_scatt_ir_k%GPARTOT(J, lay) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
                  transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) =     &
                    & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) + &
                    & transmission_scatt_ir_k%GPARTOT(J, lay) * transmission_scatt_ir%GPARCLS(J, lay, ityp)
                  aux_k%dg(lay, j)                               =     &
                    & aux_k%dg(lay, j) + transmission_scatt_ir_k%GPARCLS(J, lay, ityp) * &
                    & optp%optpicl(ish)%bpr(ich, 2)
                  aux_k%dg(lay, j)                               = aux_k%dg(lay, j) +      &
                    & transmission_scatt_ir_k%GPARCLS(J, lay, ityp) * 2 * aux%dg(lay, ipf) * &
                    & optp%optpicl(ish)%bpr(ich, 3)
                  aux_k%dg(lay, j)                               = aux_k%dg(lay, j) +      &
                    & transmission_scatt_ir_k%GPARCLS(J, lay, ityp) * 3 * aux%dg(lay, ipf) ** 2 * &
                    & optp%optpicl(ish)%bpr(ich, 4)
                  transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) =     &
                    & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) + transmission_scatt_ir_k%OPDPS(J, lay)
                  raytracing_k%LTICK(nlayers + 1 - lay, j)       = raytracing_k%LTICK(nlayers + 1 - lay, j) + &
                    & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) * profiles(IPF)%cloud(Ityp, lay) * (     &
                    & optp%optpicl(ish)%sca(ich, 1) + optp%optpicl(ish)%sca(ich, 2) * aux%dg(lay, ipf) +      &
                    & optp%optpicl(ish)%sca(ich, 3) / aux%dg(lay, ipf) +                                      &
                    & optp%optpicl(ish)%sca(ich, 4) / aux%dg(lay, ipf) ** 2)
                  aux_k%dg(lay, j)                               = aux_k%dg(lay, j) -                        &
                    & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) * optp%optpicl(ish)%sca(ich, 4) *       &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF) * 2._jprb /  &
                    & aux%dg(lay, ipf) ** 3
                  aux_k%dg(lay, j)                               = aux_k%dg(lay, j) -                   &
                    & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) * optp%optpicl(ish)%sca(ich, 3) *  &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF) /       &
                    & aux%dg(lay, ipf) ** 2
                  aux_k%dg(lay, j)                               = aux_k%dg(lay, j) +                   &
                    & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) * optp%optpicl(ish)%sca(ich, 2) *  &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF)
                  profiles_k(j)%cloud(Ityp, lay)                 = profiles_k(j)%cloud(Ityp, lay) +      &
                    & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) * (                                 &
                    & optp%optpicl(ish)%sca(ich, 1) + optp%optpicl(ish)%sca(ich, 2) * aux%dg(lay, ipf) + &
                    & optp%optpicl(ish)%sca(ich, 3) / aux%dg(lay, ipf) +                                 &
                    & optp%optpicl(ish)%sca(ich, 4) / aux%dg(lay, ipf) ** 2) *                           &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF)
                  transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) =      &
                    & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) + transmission_scatt_ir_k%OPDPA(J, lay)
                  raytracing_k%LTICK(nlayers + 1 - lay, j)       = raytracing_k%LTICK(nlayers + 1 - lay, j) + &
                    & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) * profiles(IPF)%cloud(Ityp, lay) * (     &
                    & optp%optpicl(ish)%abs(ich, 1) + optp%optpicl(ish)%abs(ich, 2) * aux%dg(lay, ipf) +      &
                    & optp%optpicl(ish)%abs(ich, 3) / aux%dg(lay, ipf) +                                      &
                    & optp%optpicl(ish)%abs(ich, 4) / aux%dg(lay, ipf) ** 2)
                  aux_k%dg(lay, j)                               = aux_k%dg(lay, j) -                        &
                    & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) * optp%optpicl(ish)%abs(ich, 4) *       &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF) * 2._jprb /  &
                    & aux%dg(lay, ipf) ** 3
                  aux_k%dg(lay, j)                               = aux_k%dg(lay, j) -                   &
                    & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) * optp%optpicl(ish)%abs(ich, 3) *  &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF) /       &
                    & aux%dg(lay, ipf) ** 2
                  aux_k%dg(lay, j)                               = aux_k%dg(lay, j) +                   &
                    & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) * optp%optpicl(ish)%abs(ich, 2) *  &
                    & profiles(IPF)%cloud(Ityp, lay) * raytracing%LTICK(nlayers + 1 - lay, IPF)
                  profiles_k(j)%cloud(Ityp, lay)                 = profiles_k(j)%cloud(Ityp, lay) +     &
                    & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) * (optp%optpicl(ish)%abs(ich, 1) + &
                    & optp%optpicl(ish)%abs(ich, 2) * aux%dg(lay, ipf) +                                &
                    & optp%optpicl(ish)%abs(ich, 3) / aux%dg(lay, ipf) +                                &
                    & optp%optpicl(ish)%abs(ich, 4) / aux%dg(lay, ipf) ** 2) *                          &
                    & raytracing%LTICK(nlayers + 1 - lay, IPF)
                ELSE
                  transmission_scatt_ir_k%GPARCLS(J, lay, ityp)  =    &
                    & transmission_scatt_ir_k%GPARCLS(J, lay, ityp) + &
                    & transmission_scatt_ir_k%GPARTOT(J, lay) * transmission_scatt_ir%OPDPSCLS(J, lay, ityp)
                  transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) =     &
                    & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) + &
                    & transmission_scatt_ir_k%GPARTOT(J, lay) * transmission_scatt_ir%GPARCLS(J, lay, ityp)

                  bpr_k = 0.0_JPRB
                  bpr_k = bpr_k + transmission_scatt_ir_k%GPARCLS(J, lay, ityp)

                  transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) = &
                      & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp) +transmission_scatt_ir_k%OPDPS(J, lay)

                  sca_k = 0.0_JPRB
                  sca_k = sca_k + &
                     & transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp)* raytracing%LTICK(nlayers + 1 - lay, ipf)
                  raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) + &
                     & sca * transmission_scatt_ir_k%OPDPSCLS(J, lay, ityp)

                  transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) =     &
                    & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) + &
                    & transmission_scatt_ir_k%OPDPA(J, lay)

                  abso_k =0.0_JPRB
                  abso_k= abso_k + &
                     & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) * raytracing%LTICK(nlayers + 1 - lay, ipf)
                  raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) + &
                    & transmission_scatt_ir_k%OPDPACLS(J, lay, ityp) * abso

                  CALL rttov_baran_calc_icloptpar_ad (optp, ich, &
                         & profiles(IPF)%t(lay), profiles(IPF)%cloud(Ityp, lay), &
                         & profiles_k(j)%t(lay), profiles_k(j)%cloud(Ityp, lay), &
                         & abso_k, sca_k, bpr_k, asym_k)
                  abso_k           = 0._jprb
                  sca_k            = 0._jprb
                  bpr_k            = 0._jprb
                  asym_k           = 0._jprb

                ENDIF
              ENDIF
            ENDIF ! cldtyp
          ENDDO ! ncldtyp
        ENDIF ! opts%rt_ir%user_cld_opt_param
        transmission_scatt_ir_k%azphup(j, lay) = 0._jprb
        transmission_scatt_ir_k%azphdo(j, lay) = 0._jprb
!         transmission_scatt_ir_k%OPDPA(j, lay)  = 0._jprb
!         transmission_scatt_ir_k%OPDPS(j, lay)  = 0._jprb
!         transmission_scatt_ir_k%GPAR(j, lay)   = 0._jprb
      ENDDO
    ENDDO
    transmission_scatt_ir_k%OPDPA(:,:)       = 0._jprb
    transmission_scatt_ir_k%OPDPS(:,:)       = 0._jprb
!     transmission_scatt_ir_k%OPDPACLS(:,:,:)  = 0._jprb
!     transmission_scatt_ir_k%OPDPSCLS(:,:,:)  = 0._jprb
    transmission_scatt_ir_k%GPAR(:,:)        = 0._jprb
    transmission_scatt_ir_k%GPARTOT(:,:)     = 0._jprb
!     transmission_scatt_ir_k%GPARCLS(:,:,:)   = 0._jprb
    transmission_scatt_ir_k%azphupcls(:,:,:) = 0._jprb
    transmission_scatt_ir_k%azphdocls(:,:,:) = 0._jprb
    transmission_scatt_ir_k%azphuptot(:,:)   = 0._jprb
    transmission_scatt_ir_k%azphdotot(:,:)   = 0._jprb
  ENDIF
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
          transmission_scatt_ir_k%OPDPAERLA(J, lay) = transmission_scatt_ir_k%OPDPAERLA(J, lay) +      &
            & OPDPAERLSUN(J, lay) * (raytracing%pathsun(lay, ipf) + raytracing%pathsat(lay, ipf)) * coef%ff_gam(ich)
          raytracing_k%pathsat(lay, j)              = raytracing_k%pathsat(lay, j) +      &
            & OPDPAERLSUN(J, lay) * transmission_scatt_ir%OPDPAERLA(J, lay) * coef%ff_gam(ich)
          raytracing_k%pathsun(lay, j)              = raytracing_k%pathsun(lay, j) +      &
            & OPDPAERLSUN(J, lay) * transmission_scatt_ir%OPDPAERLA(J, lay) * coef%ff_gam(ich)
        ENDIF
        transmission_scatt_ir_k%OPDPAERLA(J, lay) = transmission_scatt_ir_k%OPDPAERLA(J, lay) + &
          & OPDPAERL(J, lay) * raytracing%pathsat(lay, ipf) * coef%ff_gam(ich)
        raytracing_k%pathsat(lay, j)              = raytracing_k%pathsat(lay, j) +              &
          & OPDPAERL(J, lay) * transmission_scatt_ir%OPDPAERLA(J, lay) * coef%ff_gam(ich)
        transmission_scatt_ir_k%OPDPAAER(J, lay)  =      &
          & transmission_scatt_ir_k%OPDPAAER(J, lay) + transmission_scatt_ir_k%OPDPAERLA(J, lay)
        transmission_scatt_ir_k%OPDPSAER(J, lay)  = transmission_scatt_ir_k%OPDPSAER(J, lay) +  &
          & transmission_scatt_ir_k%OPDPAERLA(J, lay) * transmission_scatt_ir%GPARAER(J, lay)
        transmission_scatt_ir_k%GPARAER(J, lay)   = transmission_scatt_ir_k%GPARAER(J, lay) +   &
          & transmission_scatt_ir_k%OPDPAERLA(J, lay) * transmission_scatt_ir%OPDPSAER(J, lay)
        IF (transmission_scatt_ir%opdpsaer(j, lay) /= 0._jprb) THEN
          IF (solar(j)) THEN
            transmission_scatt_ir_k%AZPHAERDO(J, lay) = transmission_scatt_ir_k%AZPHAERDO(J, lay) +     &
              & transmission_scatt_ir_k%AZPHAERDOA(J, lay) / transmission_scatt_ir%OPDPSAER(J, lay)
            transmission_scatt_ir_k%OPDPSAER(J, lay)  = transmission_scatt_ir_k%OPDPSAER(J, lay) -      &
              & transmission_scatt_ir_k%AZPHAERDOA(J, lay) * transmission_scatt_ir%AZPHAERDO(J, lay) /  &
              & transmission_scatt_ir%OPDPSAER(J, lay) ** 2
            transmission_scatt_ir_k%AZPHAERUP(J, lay) = transmission_scatt_ir_k%AZPHAERUP(J, lay) +     &
              & transmission_scatt_ir_k%AZPHAERUPA(J, lay) / transmission_scatt_ir%OPDPSAER(J, lay)
            transmission_scatt_ir_k%OPDPSAER(J, lay)  = transmission_scatt_ir_k%OPDPSAER(J, lay) -      &
              & transmission_scatt_ir_k%AZPHAERUPA(J, lay) * transmission_scatt_ir%AZPHAERUP(J, lay) /  &
              & transmission_scatt_ir%OPDPSAER(J, lay) ** 2
          ENDIF
          transmission_scatt_ir_k%GPARAERA(J, lay) = transmission_scatt_ir_k%GPARAERA(J, lay) +      &
            & transmission_scatt_ir_k%GPARAER(J, lay) / transmission_scatt_ir%OPDPSAER(J, lay)
          transmission_scatt_ir_k%OPDPSAER(J, lay) = transmission_scatt_ir_k%OPDPSAER(J, lay) -      &
            & transmission_scatt_ir_k%GPARAER(J, lay) * transmission_scatt_ir%GPARAERA(J, lay) /     &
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

            PHASINT_K = PHASINT_K + transmission_scatt_ir_k%azphaerdo(j, lay) * &
                      & aer_opt_param%sca(j,lay) * raytracing%LTICK(nlayers + 1 - lay, ipf)
            raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) + &
                       & transmission_scatt_ir_k%azphaerdo(j, lay) * aer_opt_param%sca(j,lay) *        &
                       & transmission_scatt_ir%phasintdoref(j, lay, 1)

            CALL INT_PHASE_FN_K(MUSAT, MUSAT_K, MUSUN, MUSUN_K, RELAZI, ZMINPHADIFF,  &
                                aer_opt_param%pha(j,lay,:), aer_opt_param%cosphangle, &
                                aer_opt_param%iphangle, PHASINT_K)

            MUSAT_K = -1._jprb * MUSAT_K
            PHASINT_K = 0._jprb
!-------------Average phase function for the upward scattered solar beam------
            MUSAT    = -1._jprb * MUSAT

            PHASINT_K = PHASINT_K + transmission_scatt_ir_k%azphaerup(j, lay) * &
                      & aer_opt_param%sca(j,lay) * raytracing%LTICK(nlayers + 1 - lay, ipf)
            raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) + &
                       & transmission_scatt_ir_k%azphaerup(j, lay) * aer_opt_param%sca(j,lay) *        &
                       & transmission_scatt_ir%phasintupref(j, lay, 1)

            CALL INT_PHASE_FN_K(MUSAT, MUSAT_K, MUSUN, MUSUN_K, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                aer_opt_param%pha(j,lay,:), aer_opt_param%cosphangle, &
                                aer_opt_param%iphangle, PHASINT_K)

            raytracing_k%pathsat(lay, j) = raytracing_k%pathsat(lay, j) - &
                                         & MUSAT_K / raytracing%pathsat(lay, ipf) ** 2
            raytracing_k%pathsun(lay, j) = raytracing_k%pathsun(lay, j) + &
                                         & MUSUN_K / raytracing%pathsun(lay, ipf) ** 2

            MUSAT_K = 0._jprb
            MUSUN_K = 0._jprb
            PHASINT_K = 0._jprb
          ENDIF

          raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) +    &
                                                   & transmission_scatt_ir_k%GPARAERA(J, lay) * &
                                                   & aer_opt_param%sca(j,lay) * aer_opt_param%bpr(j,lay)
          raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) +    &
                                                   & transmission_scatt_ir_k%OPDPSAER(J, lay) * &
                                                   & aer_opt_param%sca(j,lay)
          raytracing_k%LTICK(nlayers + 1 - lay, j) = raytracing_k%LTICK(nlayers + 1 - lay, j) +    &
                                                   & transmission_scatt_ir_k%OPDPAAER(J, lay) * &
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
                    PHASH(1:coef_scatt_ir%fmv_aer_ph) =                                   &
                      & optp%optpaer(iae)%pha(ICH1, K, 1:coef_scatt_ir%fmv_aer_ph) +      &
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
                PHASH(1:coef_scatt_ir%fmv_aer_ph) = optp%optpaer(iae)%pha(ich1, 1, 1:coef_scatt_ir%fmv_aer_ph)
              ENDIF
            ENDIF
!-----------------------------------------------------------------------------------------
            IF (solar(j)) THEN
              ich1 = coef_scatt_ir%aer_pha_index(ich)
!-----------------Average phase function for the downward scattered solar beam------------
              MUSAT       =  - 1._jprb / raytracing%pathsat(lay, ipf)
              MUSUN       =  - 1._jprb / raytracing%pathsun(lay, ipf)
              ZMINPHADIFF = 1._jprb / (coef_scatt_ir%fmv_aer_ph_val_min * deg2rad)

              profiles_k(j)%aerosols(IAE, lay)         = profiles_k(j)%aerosols(IAE, lay) +                   &
                & transmission_scatt_ir_k%AZPHAERDO(J, lay) * transmission_scatt_ir%PHASINTDOREF(J, lay, I) * &
                & SCACH * raytracing%LTICK(nlayers + 1 - lay, ipf)
              PHASINT_K = PHASINT_K +                                                                         &
                & transmission_scatt_ir_k%AZPHAERDO(J, lay) * profiles(ipf)%aerosols(IAE, lay) * SCACH *      &
                & raytracing%LTICK(nlayers + 1 - lay, ipf)
              SCACH_K = SCACH_K + transmission_scatt_ir_k%AZPHAERDO(J, lay) * profiles(ipf)%aerosols(IAE, lay) * &
                & transmission_scatt_ir%PHASINTDOREF(J, lay, I) * raytracing%LTICK(nlayers + 1 - lay, ipf)
              raytracing_k%ltick(nlayers + 1 - lay, j) = raytracing_k%ltick(nlayers + 1 - lay, j) +           &
                & transmission_scatt_ir_k%AZPHAERDO(J, lay) * SCACH * profiles(ipf)%aerosols(IAE, lay) *      &
                & transmission_scatt_ir%PHASINTDOREF(J, lay, I)

              CALL INT_PHASE_FN_K(MUSAT, MUSAT_K, MUSUN, MUSUN_K, RELAZI, ZMINPHADIFF, &
                                  PHASH, coef_scatt_ir%fmv_aer_ph_val_cos,             &
                                  coef_scatt_ir%ifmv_aer_ph_val, PHASINT_K, PHASH_K)

              MUSAT_K = -1._jprb * MUSAT_K
              PHASINT_K = 0._jprb
!-------------Average phase function for the upward scattered solar beam------------------
              MUSAT    = -1._jprb * MUSAT

              profiles_k(j)%aerosols(IAE, lay)         = profiles_k(j)%aerosols(IAE, lay) +                   &
                & transmission_scatt_ir_k%AZPHAERUP(J, lay) * transmission_scatt_ir%PHASINTUPREF(J, lay, I) * &
                & SCACH * raytracing%LTICK(nlayers + 1 - lay, ipf)
              PHASINT_K = PHASINT_K +                                                                         &
                & transmission_scatt_ir_k%AZPHAERUP(J, lay) * profiles(ipf)%aerosols(IAE, lay) * SCACH *      &
                & raytracing%LTICK(nlayers + 1 - lay, ipf)
              SCACH_K = SCACH_K + transmission_scatt_ir_k%AZPHAERUP(J, lay) * profiles(ipf)%aerosols(IAE, lay) * &
                & transmission_scatt_ir%PHASINTUPREF(J, lay, I) * raytracing%LTICK(nlayers + 1 - lay, ipf)
              raytracing_k%ltick(nlayers + 1 - lay, j) = raytracing_k%ltick(nlayers + 1 - lay, j) +           &
                & transmission_scatt_ir_k%AZPHAERUP(J, lay) * SCACH * profiles(ipf)%aerosols(IAE, lay) *      &
                & transmission_scatt_ir%PHASINTUPREF(J, lay, I)

              CALL INT_PHASE_FN_K(MUSAT, MUSAT_K, MUSUN, MUSUN_K, 180.0_jprb - RELAZI, ZMINPHADIFF, &
                                  PHASH, coef_scatt_ir%fmv_aer_ph_val_cos, &
                                  coef_scatt_ir%ifmv_aer_ph_val, PHASINT_K, PHASH_K)

              raytracing_k%pathsat(lay, j) = raytracing_k%pathsat(lay, j) - &
                                           & MUSAT_K / raytracing%pathsat(lay, ipf) ** 2
              raytracing_k%pathsun(lay, j) = raytracing_k%pathsun(lay, j) + &
                                           & MUSUN_K / raytracing%pathsun(lay, ipf) ** 2

              MUSAT_K = 0._jprb
              MUSUN_K = 0._jprb
              PHASINT_K = 0._jprb
            ENDIF
!-----------------------------------------------------------------------------------------
            profiles_k(j)%aerosols(iae, lay)         = profiles_k(j)%aerosols(iae, lay) +      &
              & transmission_scatt_ir_k%GPARAERA(J, lay) * SCACH * BPARH * raytracing%ltick(nlayers + 1 - lay, ipf)
            SCACH_K = SCACH_K + transmission_scatt_ir_k%GPARAERA(J, lay) * profiles(ipf)%aerosols(iae, lay) *  &
              & raytracing%ltick(nlayers + 1 - lay, ipf) * BPARH
            raytracing_k%ltick(nlayers + 1 - lay, j) = raytracing_k%ltick(nlayers + 1 - lay, j) +      &
              & transmission_scatt_ir_k%GPARAERA(J, lay) * SCACH * profiles(ipf)%aerosols(iae, lay) * BPARH
            BPARH_K = BPARH_K + transmission_scatt_ir_k%GPARAERA(J, lay) * profiles(ipf)%aerosols(iae, lay) *  &
              & raytracing%ltick(nlayers + 1 - lay, ipf) * SCACH
            profiles_k(j)%aerosols(iae, lay)         = profiles_k(j)%aerosols(iae, lay) +      &
              & transmission_scatt_ir_k%OPDPSAER(J, lay) * SCACH * raytracing%ltick(nlayers + 1 - lay, ipf)
            SCACH_K = SCACH_K + transmission_scatt_ir_k%OPDPSAER(J, lay) * profiles(ipf)%aerosols(iae, lay) *  &
              & raytracing%ltick(nlayers + 1 - lay, ipf)
            raytracing_k%ltick(nlayers + 1 - lay, j) = raytracing_k%ltick(nlayers + 1 - lay, j) +      &
              & transmission_scatt_ir_k%OPDPSAER(J, lay) * SCACH * profiles(ipf)%aerosols(iae, lay)
            profiles_k(j)%aerosols(iae, lay)         = profiles_k(j)%aerosols(iae, lay) +      &
              & transmission_scatt_ir_k%OPDPAAER(J, lay) * ABSCH * raytracing%ltick(nlayers + 1 - lay, ipf)
            ABSCH_K = ABSCH_K + transmission_scatt_ir_k%OPDPAAER(J, lay) * profiles(ipf)%aerosols(iae, lay) *  &
              & raytracing%ltick(nlayers + 1 - lay, ipf)
            raytracing_k%ltick(nlayers + 1 - lay, j) = raytracing_k%ltick(nlayers + 1 - lay, j) +      &
              & transmission_scatt_ir_k%OPDPAAER(J, lay) * ABSCH * profiles(ipf)%aerosols(iae, lay)
            IF (coef_scatt_ir%fmv_aer_rh(iae) /= 1_jpim) THEN
!---------------Interpolate scattering parameters to actual value of relative humidity-------
              DO k = coef_scatt_ir%fmv_aer_rh(iae) - 1, 1,  - 1
                IF (aux%relhum(lay, ipf) >= optp%optpaer(iae)%fmv_aer_rh_val(k) .AND.      &
                  & aux%relhum(lay, ipf) <= optp%optpaer(iae)%fmv_aer_rh_val(k + 1)) THEN
                  delth = (optp%optpaer(iae)%fmv_aer_rh_val(K + 1) - optp%optpaer(iae)%fmv_aer_rh_val(K))
                  afac  = (optp%optpaer(iae)%abs(ich, k + 1) - optp%optpaer(iae)%abs(ich, k)) / delth
                  sfac  = (optp%optpaer(iae)%sca(ich, k + 1) - optp%optpaer(iae)%sca(ich, k)) / delth
                  gfac  = (optp%optpaer(iae)%bpr(ich, k + 1) - optp%optpaer(iae)%bpr(ich, k)) / delth
                  IF (solar(j)) THEN
                    ich1 = coef_scatt_ir%aer_pha_index(ich)
                    pfac(1:coef_scatt_ir%fmv_aer_ph) = &
                      & (optp%optpaer(iae)%pha(ich1, K + 1, 1:coef_scatt_ir%fmv_aer_ph) &
                      &  - optp%optpaer(iae)%pha(ICH1, K, 1:coef_scatt_ir%fmv_aer_ph)) / delth
                    DO kk = coef_scatt_ir%fmv_aer_ph, 1,  - 1
                      frach_k     = frach_k + PHASH_K(kk) * pfac(kk)
                      PHASH_K(kk) = 0._jprb
                    ENDDO
                  ENDIF
                  frach_k                = frach_k + bparh_k * gfac
                  frach_k                = frach_k + scach_k * sfac
                  frach_k                = frach_k + absch_k * afac
                  absch_k                = 0._jprb
                  scach_k                = 0._jprb
                  bparh_k                = 0._jprb
                  aux_k%relhum(lay, j) = aux_k%relhum(lay, j) + frach_k
                  frach_k                = 0._jprb
                  EXIT
                ENDIF
              ENDDO
            ELSE
              IF (solar(j)) THEN
                PHASH_K(1:coef_scatt_ir%fmv_aer_ph) = 0._jprb
              ENDIF
              absch_k = 0._jprb
              scach_k = 0._jprb
              bparh_k = 0._jprb
            ENDIF
          ENDDO ! aer types
        ENDIF ! opts%rt_ir%user_aer_opt_param
      ENDDO ! layers
    ENDDO ! channels
    transmission_scatt_ir_k%OPDPAERLA(:,:)   = 0._jprb
    transmission_scatt_ir_k%GPARAERA(:,:)    = 0._jprb
    transmission_scatt_ir_k%GPARAER(:,:)     = 0._jprb
    transmission_scatt_ir_k%azphaerup(:,:)   = 0._jprb
    transmission_scatt_ir_k%azphaerdo(:,:)   = 0._jprb
  ENDIF ! opts%rt_ir%addaerosl

  IF (opts%rt_ir%addaerosl .OR. opts%rt_ir%addclouds) THEN
    transmission_scatt_ir_k%OPDPAAER(:,:)    = 0._jprb
    transmission_scatt_ir_k%OPDPSAER(:,:)    = 0._jprb
    transmission_scatt_ir_k%azphaerupa(:,:)  = 0._jprb
    transmission_scatt_ir_k%azphaerdoa(:,:)  = 0._jprb
  ENDIF
!-----Compute relative humidity-----------------------------------------------------------
  IF (opts%rt_ir%addaerosl .AND. .NOT. opts%rt_ir%user_aer_opt_param) THEN
    DO j = 1, nchannels
      ipf = chanprof(j)%prof
      DO lay = nlayers, 1,  - 1
        lev = lay + 1
        IF (aux%RELHUMREF(lay, ipf) > 99._jprb) THEN
          aux_k%RELHUM(lay, j) = 0._jprb
        ENDIF
        ircld_k%wmixave(lay, j) = ircld_k%wmixave(lay, j) +                                         &
          & aux_k%RELHUM(lay, j) * 100._jprb * 1e-6_jprb * 0.622_jprb * ircld%xpresave(lay, ipf) /  &
          & (ircld%PPV(lay, ipf) * (0.622_jprb + ircld%wmixave(lay, ipf) * 1e-6_jprb * 0.622_jprb))
        ircld_k%wmixave(lay, j) = ircld_k%wmixave(lay, j) -                                                &
          & aux_k%RELHUM(lay, j) * 100._jprb * (1e-6_jprb * 0.622_jprb) ** 2 * ircld%xpresave(lay, ipf) *  &
          & ircld%wmixave(lay, ipf) * ircld%PPV(lay, ipf) /                                                &
          & (ircld%PPV(lay, ipf) * (0.622_jprb + ircld%wmixave(lay, ipf) * 1e-6_jprb * 0.622_jprb)) ** 2
        ircld_k%PPV(lay, j)     = ircld_k%PPV(lay, j) -                                                    &
          & aux_k%RELHUM(lay, j) * 100._jprb * ircld%wmixave(lay, ipf) *                                   &
          & 1e-6_jprb * 0.622_jprb * ircld%xpresave(lay, ipf) *                                            &
          & (0.622_jprb + ircld%wmixave(lay, ipf) * 1e-6_jprb * 0.622_jprb) /                              &
          & (ircld%PPV(lay, ipf) * (0.622_jprb + ircld%wmixave(lay, ipf) * 1e-6_jprb * 0.622_jprb)) ** 2
        IF(opts%interpolation%lgradp) ircld_k%xpresave(lay, j) = ircld_k%xpresave(lay, j) + &
          &    100._jprb * ircld%wmixave(lay, ipf) * 1.e-6_jprb * 0.622_jprb * aux_k%relhum(lay, j) /      &
          &   (ircld%ppv(lay, ipf) * (0.622_jprb + ircld%wmixave(lay, ipf) * 1.e-6_jprb * 0.622_jprb))
!---------Compute vater vapour partial pressure-------------------------------------------
        ircld_k%PPV(lay, j)     = ircld_k%PPV(lay, j) / 100._jprb
        IF (ircld%TAVE(lay, ipf) > T00) THEN
          ircld_k%ESW(lay, j) = ircld_k%ESW(lay, j) + ircld_k%PPV(lay, j)
        ELSE IF (ircld%TAVE(lay, ipf) > TI .AND. ircld%TAVE(lay, ipf) <= T00) THEN
          ircld_k%ESI(lay, j)  = ircld_k%ESI(lay, j) + ircld_k%PPV(lay, j)
          ircld_k%ESW(lay, j)  =      &
            & ircld_k%ESW(lay, j) + ircld_k%PPV(lay, j) * ((ircld%TAVE(lay, ipf) - TI) / (T00 - TI)) ** 2
          ircld_k%ESI(lay, j)  =      &
            & ircld_k%ESI(lay, j) - ircld_k%PPV(lay, j) * ((ircld%TAVE(lay, ipf) - TI) / (T00 - TI)) ** 2
          ircld_k%TAVE(lay, j) = ircld_k%TAVE(lay, j) +                                &
            & ircld_k%PPV(lay, j) * (ircld%ESW(lay, ipf) - ircld%ESI(lay, ipf)) * 2 *  &
            & ((ircld%TAVE(lay, ipf) - TI) / (T00 - TI) ** 2)
        ELSE IF (ircld%TAVE(lay, ipf) <= TI) THEN
          ircld_k%ESI(lay, j) = ircld_k%ESI(lay, j) + ircld_k%PPV(lay, j)
        ENDIF
        ircld_k%TAVE(lay, j) = ircld_k%TAVE(lay, j) +                                       &
          & ircld_k%ESW(lay, j) * ircld%ESW(lay, ipf) * 17.502_jprb * (T00 - 32.19_jprb) /  &
          & (ircld%TAVE(lay, ipf) - 32.19_jprb) ** 2
        ircld_k%TAVE(lay, j) = ircld_k%TAVE(lay, j) +                                     &
          & ircld_k%ESI(lay, j) * ircld%ESI(lay, ipf) * 22.587_jprb * (T00 + 0.7_jprb) /  &
          & (ircld%TAVE(lay, ipf) + 0.7_jprb) ** 2
!-----------------------------------------------------------------------------------------
        profiles_k(j)%q(lev - 1) = profiles_k(j)%q(lev - 1) + ircld_k%wmixave(lay, j) / 2._jprb
        profiles_k(j)%q(lev)     = profiles_k(j)%q(lev) + ircld_k%wmixave(lay, j) / 2._jprb
        profiles_k(j)%t(lev - 1) = profiles_k(j)%t(lev - 1) + ircld_k%tave(lay, j) / 2._jprb
        profiles_k(j)%t(lev)     = profiles_k(j)%t(lev) + ircld_k%tave(lay, j) / 2._jprb
        IF (opts%interpolation%lgradp) THEN
          profiles_k(j)%p(lev - 1) = profiles_k(j)%p(lev - 1) + ircld_k%xpresave(lay, j) / 2._jprb
          profiles_k(j)%p(lev)     = profiles_k(j)%p(lev) + ircld_k%xpresave(lay, j) / 2._jprb
        ENDIF
      ENDDO
    ENDDO
  ENDIF
!-----------------------------------------------------------------------------------------
  opdpcldl    = 0._jprb
  opdpaerl    = 0._jprb
  opdpcldlsun = 0._jprb
  opdpaerlsun = 0._jprb
  IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_K', 1_jpim, ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE INT_PHASE_FN_K(MUSAT, MUSAT_K, MUSUN, MUSUN_K, RELAZI, ZMINPHADIFF, &
                            PHA, COSPHA, IPHA, PHASINT_K, PHA_K)
    ! Interpolate phase function to scattering angle
    ! PHA_K may be omitted if the phase function is static
    REAL(KIND=JPRB),           INTENT(IN)    :: MUSAT, MUSUN, RELAZI
    REAL(KIND=JPRB),           INTENT(INOUT) :: MUSAT_K, MUSUN_K
    REAL(KIND=JPRB),           INTENT(IN)    :: ZMINPHADIFF
    REAL(KIND=JPRB),           INTENT(IN)    :: PHA(:)
    REAL(KIND=JPRB),           INTENT(IN)    :: COSPHA(:)
    INTEGER(KIND=JPIM),        INTENT(IN)    :: IPHA(:)
    REAL(KIND=JPRB), OPTIONAL, INTENT(INOUT) :: PHA_K(:)
    REAL(KIND=JPRB),           INTENT(INOUT) :: PHASINT_K

    INTEGER(KIND=JPIM) :: IKK, KK
    REAL(KIND=JPRB)    :: ZTMPX, ZTMPX_K
    REAL(KIND=JPRB)    :: SCATTANGLE, SCATTANGLE_K, DELTAP, DELTAP_K, DELTA

    ZTMPX = SQRT((1._jprb - MUSAT ** 2) * (1._jprb - MUSUN ** 2))

    ZTMPX_K      = 0._JPRB
    SCATTANGLE_K = 0._JPRB
    DELTAP_K     = 0._JPRB

    SCATTANGLE    = MUSAT * MUSUN + ZTMPX * COS(RELAZI * DEG2RAD)
    IKK           = MAX(1_JPIM, INT(ACOS(SCATTANGLE) * ZMINPHADIFF, JPIM))
    KK            = IPHA(IKK) - 1_JPIM
    DELTAP        = PHA(KK + 1) - PHA(KK)
    DELTA         = COSPHA(KK) - COSPHA(KK + 1)

    IF (PRESENT(PHA_K)) THEN
      PHA_K(KK) = PHA_K(KK) + PHASINT_K
      DELTAP_K = DELTAP_K + PHASINT_K * (COSPHA(KK) - SCATTANGLE) / DELTA
      SCATTANGLE_K = SCATTANGLE_K - DELTAP * PHASINT_K / DELTA
      PHA_K(KK + 1) = PHA_K(KK + 1) + DELTAP_K
      PHA_K(KK) = PHA_K(KK) - DELTAP_K
    ELSE
      SCATTANGLE_K = SCATTANGLE_K - DELTAP * PHASINT_K / DELTA
    ENDIF

    MUSAT_K = MUSAT_K + SCATTANGLE_K * MUSUN
    MUSUN_K = MUSUN_K + SCATTANGLE_K * MUSAT
    ZTMPX_K = ZTMPX_K + SCATTANGLE_K * COS(RELAZI * DEG2RAD)

    IF (ABS(MUSAT) == 1._jprb .OR. ABS(MUSUN) == 1._jprb) THEN
      ZTMPX_K = 0._jprb
    ELSE
      MUSAT_K = MUSAT_K - (1._jprb - MUSUN ** 2) * MUSAT * ZTMPX_K / ZTMPX
      MUSUN_K = MUSUN_K - (1._jprb - MUSAT ** 2) * MUSUN * ZTMPX_K / ZTMPX
    ENDIF

  END SUBROUTINE INT_PHASE_FN_K

END SUBROUTINE rttov_opdpscattir_k
