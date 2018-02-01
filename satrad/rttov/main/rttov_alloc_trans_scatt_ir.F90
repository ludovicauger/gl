! Description:
!> @file
!!   Allocate/deallocate internal transmission_scatt_ir structure.
!
!> @brief
!!   Allocate/deallocate internal transmission_scatt_ir structure.
!!
!! @details
!!   This structure holds information related to VIS/IR scattering
!!   simulations.
!!
!!   Some arrays are only required by the direct model instance
!!   of this structure: these are allocated if the optional "direct"
!!   argument is TRUE. If omitted, it is assumed to be FALSE.
!!
!! @param[out]    err                    status on exit
!! @param[in]     opts                   options to configure the simulations
!! @param[in,out] transmission_scatt_ir  transmission_scatt_ir structure to (de)allocate
!! @param[in]     nchanprof              total number of channels being simulated (SIZE(chanprof))
!! @param[in]     nlayers                number of input profile layers (nlevels-1)
!! @param[in]     asw                    1_jpim => allocate; 0_jpim => deallocate
!! @param[in]     dynamic                if TRUE then allocate dynamically-sized arrays (i.e. those with
!!                                          an "nstreams" - cloud columns - dimension), optional
!! @param[in]     nstreams               number of cloud streams (columns) as calculated by rttov_cldstr, optional
!! @param[in]     dom_nstr               number of DOM streams used if DOM solver is being used, optional
!! @param[in]     thermal                per-channel flag to indicate if thermal (emissive) simulations are being
!!                                          performed, optional
!! @param[in]     solar                  per-channel flag to indicate if any solar simulations are being performed, optional
!! @param[in]     init                   set .TRUE. to initialise newly allocated structures, optional
!! @param[in]     direct                 if FALSE then direct-model-only arrays are not allocated, optional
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
!    Copyright 2016, EUMETSAT, All Rights Reserved.
!
SUBROUTINE rttov_alloc_trans_scatt_ir( &
              err,                   &
              opts,                  &
              transmission_scatt_ir, &
              nchanprof,             &
              nlayers,               &
              asw,                   &
              dynamic,               &
              nstreams,              &
              dom_nstr,              &
              thermal,               &
              solar,                 &
              init,                  &
              direct)

!INTF_OFF
#include "throw.h"
!INTF_ON

  USE rttov_types, ONLY : rttov_transmission_scatt_ir, rttov_options
  USE parkind1, ONLY : jpim, jplm
!INTF_OFF
  USE rttov_const, ONLY : ncldtyp, naer_max, vis_scatt_dom, vis_scatt_single, ir_scatt_dom, ir_scatt_chou
!INTF_ON
  IMPLICIT NONE

  INTEGER(KIND=jpim),                INTENT(OUT)          :: err
  TYPE(rttov_options),               INTENT(IN)           :: opts
  TYPE(rttov_transmission_scatt_ir), INTENT(INOUT)        :: transmission_scatt_ir
  INTEGER(KIND=jpim),                INTENT(IN)           :: nchanprof
  INTEGER(KIND=jpim),                INTENT(IN)           :: nlayers
  INTEGER(KIND=jpim),                INTENT(IN)           :: asw                  ! 1=allocate, 0=deallocate
  LOGICAL(KIND=jplm),                INTENT(IN), OPTIONAL :: dynamic
  INTEGER(KIND=jpim),                INTENT(IN), OPTIONAL :: nstreams
  INTEGER(KIND=jpim),                INTENT(IN), OPTIONAL :: dom_nstr
  LOGICAL(KIND=jplm),                INTENT(IN), OPTIONAL :: thermal(nchanprof)
  LOGICAL(KIND=jplm),                INTENT(IN), OPTIONAL :: solar(nchanprof)
  LOGICAL(KIND=jplm),                INTENT(IN), OPTIONAL :: init
  LOGICAL(KIND=jplm),                INTENT(IN), OPTIONAL :: direct
!INTF_END
#include "rttov_errorreport.intfb.h"
#include "rttov_init_trans_scatt_ir.intfb.h"

  INTEGER(KIND=jpim) :: nlevels, sl, su, i, naer
  LOGICAL(KIND=jplm) :: init1, dynamic1, direct1
  LOGICAL(KIND=jplm) :: do_dom, do_chou, do_dom_ir, do_dom_vis, do_single_scatt
!- End of header --------------------------------------------------------
  TRY

  IF (asw == 1) THEN
    CALL nullify_struct()

    nlevels = nlayers + 1
    init1   = .FALSE.
    direct1 = .FALSE.
    dynamic1 = .FALSE.
    IF (PRESENT(init)) init1   = init
    IF (PRESENT(direct)) direct1 = direct
    IF (PRESENT(dynamic)) dynamic1 = dynamic
    IF (dynamic1 .AND. (.NOT. PRESENT(nstreams) .OR. .NOT. PRESENT(dom_nstr) .OR. &
                        .NOT. PRESENT(thermal) .OR. .NOT. PRESENT(solar))) THEN
      err = errorstatus_fatal
      THROWM(err.NE.0, "nstreams, dom_nstr, thermal and solar arguments required")
    ENDIF

    do_dom_vis = opts%rt_ir%addsolar .AND. opts%rt_ir%vis_scatt_model == vis_scatt_dom
    do_dom_ir = opts%rt_ir%ir_scatt_model == ir_scatt_dom
    do_dom = do_dom_ir .OR. do_dom_vis
    do_chou = opts%rt_ir%ir_scatt_model == ir_scatt_chou
    do_single_scatt = opts%rt_ir%addsolar .AND. opts%rt_ir%vis_scatt_model == vis_scatt_single

    IF (opts%rt_ir%addaerosl) THEN
      sl = 0
    ELSE
      sl = 1
    ENDIF
    IF (opts%rt_ir%addclouds) THEN
      su = 1
    ELSE
      su = 0
    ENDIF

    ! Layer quantities take one of two values in each stream: non-cloudy and cloudy.
    ! 0:0 if aerosol-only, 1:1 if cloud-only, 0:1 for aer+cld
    ! NB in cloud-only case the clear (non-cloudy) stream values are all zero for scattering particles

    IF (dynamic1) THEN
      ALLOCATE (transmission_scatt_ir%OPDPAC(nlevels, 0:nstreams, nchanprof), STAT=err)
      THROWM(err.NE.0, "mem allocation error")

      IF (opts%rt_ir%addsolar) THEN
        ALLOCATE (transmission_scatt_ir%OPDPACSUN(nlevels, 0:nstreams, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")
      ENDIF

      IF (do_dom) THEN
        ALLOCATE (transmission_scatt_ir%PHASEFN(nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")
        DO i = 1, nchanprof
          NULLIFY(transmission_scatt_ir%PHASEFN(i)%LEGCOEF)
          IF ((do_dom_ir .AND. thermal(i)) .OR. (do_dom_vis .AND. solar(i))) THEN
            ALLOCATE (transmission_scatt_ir%PHASEFN(i)%LEGCOEF(0:dom_nstr, sl:su, nlayers), STAT=err)
            THROWM(err.NE.0, "mem allocation error")
          ENDIF
        ENDDO
      ENDIF
    ELSE

      ALLOCATE (transmission_scatt_ir%OPDPACL(0:su, nlayers, nchanprof), STAT=err)
      THROWM(err.NE.0, "mem allocation error")

      IF (opts%rt_ir%addsolar) THEN
        ALLOCATE (transmission_scatt_ir%OPDPACLSUN(0:su, nlayers, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")
      ENDIF

      ALLOCATE (transmission_scatt_ir%OPDPAAER(nlayers, nchanprof), STAT=err)
      THROWM(err.NE.0, "mem allocation error")
      ALLOCATE (transmission_scatt_ir%OPDPSAER(nlayers, nchanprof), STAT=err)
      THROWM(err.NE.0, "mem allocation error")

      IF (do_dom .OR. do_single_scatt) THEN
        ALLOCATE (transmission_scatt_ir%OPDPABS(0:su, nlayers, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")
        ALLOCATE (transmission_scatt_ir%OPDPSCA(0:su, nlayers, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")
      ENDIF

      IF (do_dom) THEN
        IF (do_dom_vis) THEN
          ALLOCATE (transmission_scatt_ir%SSA_SOLAR(sl:su, nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")

          ALLOCATE (transmission_scatt_ir%AZPHACUP(0:su, nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")

          IF (opts%rt_ir%addaerosl) THEN
            IF (opts%rt_ir%user_aer_opt_param) THEN
              naer = 1
            ELSE
              naer = naer_max
            ENDIF
            IF (direct1) THEN
              ALLOCATE (transmission_scatt_ir%PHASINTUPAER(naer, nlayers, nchanprof), STAT=err)
              THROWM(err.NE.0, "mem allocation error")
            ENDIF
            ALLOCATE (transmission_scatt_ir%AZPHAERUP(nlayers, nchanprof), STAT=err)
            THROWM(err.NE.0, "mem allocation error")
          ENDIF

          IF (opts%rt_ir%addclouds) THEN
            ALLOCATE (transmission_scatt_ir%AZPHCLDUPLA(nlayers, nchanprof), STAT=err)
            THROWM(err.NE.0, "mem allocation error")
            ALLOCATE (transmission_scatt_ir%AZPHCLDUP(nlayers, nchanprof), STAT=err)
            THROWM(err.NE.0, "mem allocation error")
            ALLOCATE (transmission_scatt_ir%PHASINTUPCLD(ncldtyp, nlayers, nchanprof), STAT=err)
            THROWM(err.NE.0, "mem allocation error")
          ENDIF
        ENDIF
        IF (do_dom_ir) THEN
          ALLOCATE (transmission_scatt_ir%SSA_THERMAL(sl:su, nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
        ENDIF
        IF (direct1) THEN
          IF (do_dom_vis) THEN
            ALLOCATE (transmission_scatt_ir%LAYEROD_SOLAR(0:su, nlayers, nchanprof), STAT=err)
            THROWM(err.NE.0, "mem allocation error")
          ENDIF
          IF (do_dom_ir) THEN
            ALLOCATE (transmission_scatt_ir%LAYEROD_THERMAL(0:su, nlayers, nchanprof), STAT=err)
            THROWM(err.NE.0, "mem allocation error")
          ENDIF
        ENDIF
      ENDIF

      IF (do_single_scatt) THEN
        ALLOCATE (transmission_scatt_ir%OPDPEXT(0:su, nlayers, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")
        ALLOCATE (transmission_scatt_ir%SSA_SOLAR(0:su, nlayers, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")

        ALLOCATE (transmission_scatt_ir%AZPHACUP(0:su, nlayers, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")
        ALLOCATE (transmission_scatt_ir%AZPHACDO(0:su, nlayers, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")
      ENDIF

      IF (opts%rt_ir%addaerosl) THEN
        ALLOCATE (transmission_scatt_ir%OPDPAERLA(nlayers, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")

        IF (opts%rt_ir%addsolar) THEN
          ALLOCATE (transmission_scatt_ir%OPDPAERLASUN(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
        ENDIF

        IF (do_chou) THEN
          ALLOCATE (transmission_scatt_ir%GPARAER(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
          ALLOCATE (transmission_scatt_ir%GPARAERLA(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
        ENDIF

        IF (do_dom) THEN
          ALLOCATE (transmission_scatt_ir%SCAAER(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
        ENDIF

        IF (do_single_scatt) THEN
          IF (opts%rt_ir%user_aer_opt_param) THEN
            naer = 1
          ELSE
            naer = naer_max
          ENDIF
          IF (direct1) THEN
            ALLOCATE (transmission_scatt_ir%PHASINTUPAER(naer, nlayers, nchanprof), STAT=err)
            THROWM(err.NE.0, "mem allocation error")
            ALLOCATE (transmission_scatt_ir%PHASINTDOAER(naer, nlayers, nchanprof), STAT=err)
            THROWM(err.NE.0, "mem allocation error")
          ENDIF
          ALLOCATE (transmission_scatt_ir%AZPHAERUP(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
          ALLOCATE (transmission_scatt_ir%AZPHAERDO(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
        ENDIF
      ENDIF

      IF (opts%rt_ir%addclouds) THEN
        ALLOCATE (transmission_scatt_ir%OPDPACLD(nlayers, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")
        ALLOCATE (transmission_scatt_ir%OPDPSCLD(nlayers, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")

        ALLOCATE (transmission_scatt_ir%OPDPCLDLA(nlayers, nchanprof), STAT=err)
        THROWM(err.NE.0, "mem allocation error")

        IF (opts%rt_ir%addsolar) THEN
          ALLOCATE (transmission_scatt_ir%OPDPCLDLASUN(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
        ENDIF

        IF (do_chou) THEN
          ALLOCATE (transmission_scatt_ir%GPARCLD(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
          ALLOCATE (transmission_scatt_ir%GPARCLDLA(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
        ENDIF

        IF (do_dom) THEN
          ALLOCATE (transmission_scatt_ir%SCACLD(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
        ENDIF

        IF (do_single_scatt) THEN
          ALLOCATE (transmission_scatt_ir%AZPHCLDUPLA(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
          ALLOCATE (transmission_scatt_ir%AZPHCLDDOLA(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
          ALLOCATE (transmission_scatt_ir%AZPHCLDUP(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
          ALLOCATE (transmission_scatt_ir%AZPHCLDDO(nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
          ALLOCATE (transmission_scatt_ir%PHASINTUPCLD(ncldtyp, nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
          ALLOCATE (transmission_scatt_ir%PHASINTDOCLD(ncldtyp, nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
        ENDIF

        IF (.NOT. opts%rt_ir%user_cld_opt_param) THEN
          ALLOCATE (transmission_scatt_ir%OPDPSCLS(ncldtyp, nlayers, nchanprof), STAT=err)
          THROWM(err.NE.0, "mem allocation error")
          IF (do_chou) THEN
            ALLOCATE (transmission_scatt_ir%GPARCLS(ncldtyp, nlayers, nchanprof), STAT=err)
            THROWM(err.NE.0, "mem allocation error")
          ENDIF
        ENDIF
      ENDIF
    ENDIF

    IF (init1) CALL rttov_init_trans_scatt_ir(transmission_scatt_ir)
  ENDIF

  IF (asw == 0) THEN
    IF (ASSOCIATED(transmission_scatt_ir%PHASEFN)) THEN
      DO i = 1, nchanprof
        IF (ASSOCIATED(transmission_scatt_ir%PHASEFN(i)%LEGCOEF)) &
            DEALLOCATE (transmission_scatt_ir%PHASEFN(i)%LEGCOEF, STAT=err)
        THROWM(err.NE.0, "mem deallocation error")
      ENDDO
      DEALLOCATE (transmission_scatt_ir%PHASEFN, STAT=err)
      THROWM(err.NE.0, "mem deallocation error")
    ENDIF

    IF (ASSOCIATED(transmission_scatt_ir%SSA_SOLAR)) DEALLOCATE (transmission_scatt_ir%SSA_SOLAR, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%SSA_THERMAL)) DEALLOCATE (transmission_scatt_ir%SSA_THERMAL, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%LAYEROD_SOLAR)) DEALLOCATE (transmission_scatt_ir%LAYEROD_SOLAR, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%LAYEROD_THERMAL)) DEALLOCATE (transmission_scatt_ir%LAYEROD_THERMAL, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPAAER)) DEALLOCATE (transmission_scatt_ir%OPDPAAER, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPSAER)) DEALLOCATE (transmission_scatt_ir%OPDPSAER, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%GPARAER)) DEALLOCATE (transmission_scatt_ir%GPARAER, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%GPARAERLA)) DEALLOCATE (transmission_scatt_ir%GPARAERLA, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPAERLA)) DEALLOCATE (transmission_scatt_ir%OPDPAERLA, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPAERLASUN)) DEALLOCATE (transmission_scatt_ir%OPDPAERLASUN, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%SCAAER)) DEALLOCATE (transmission_scatt_ir%SCAAER, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPACLD)) DEALLOCATE (transmission_scatt_ir%OPDPACLD, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPSCLD)) DEALLOCATE (transmission_scatt_ir%OPDPSCLD, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%GPARCLD)) DEALLOCATE (transmission_scatt_ir%GPARCLD, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%GPARCLDLA)) DEALLOCATE (transmission_scatt_ir%GPARCLDLA, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPCLDLA)) DEALLOCATE (transmission_scatt_ir%OPDPCLDLA, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPCLDLASUN)) DEALLOCATE (transmission_scatt_ir%OPDPCLDLASUN, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%SCACLD)) DEALLOCATE (transmission_scatt_ir%SCACLD, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPABS)) DEALLOCATE (transmission_scatt_ir%OPDPABS, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPSCA)) DEALLOCATE (transmission_scatt_ir%OPDPSCA, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPACLSUN)) DEALLOCATE (transmission_scatt_ir%OPDPACLSUN, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPACSUN)) DEALLOCATE (transmission_scatt_ir%OPDPACSUN, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPACL)) DEALLOCATE (transmission_scatt_ir%OPDPACL, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPAC)) DEALLOCATE (transmission_scatt_ir%OPDPAC, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%OPDPSCLS)) DEALLOCATE (transmission_scatt_ir%OPDPSCLS, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%GPARCLS)) DEALLOCATE (transmission_scatt_ir%GPARCLS, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")

    IF (ASSOCIATED(transmission_scatt_ir%OPDPEXT)) DEALLOCATE (transmission_scatt_ir%OPDPEXT, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%PHASINTUPAER)) DEALLOCATE (transmission_scatt_ir%PHASINTUPAER, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%PHASINTDOAER)) DEALLOCATE (transmission_scatt_ir%PHASINTDOAER, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%AZPHAERUP)) DEALLOCATE (transmission_scatt_ir%AZPHAERUP, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%AZPHAERDO)) DEALLOCATE (transmission_scatt_ir%AZPHAERDO, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%AZPHCLDUPLA)) DEALLOCATE (transmission_scatt_ir%AZPHCLDUPLA, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%AZPHCLDDOLA)) DEALLOCATE (transmission_scatt_ir%AZPHCLDDOLA, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%PHASINTUPCLD)) DEALLOCATE (transmission_scatt_ir%PHASINTUPCLD, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%PHASINTDOCLD)) DEALLOCATE (transmission_scatt_ir%PHASINTDOCLD, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%AZPHCLDUP)) DEALLOCATE (transmission_scatt_ir%AZPHCLDUP, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%AZPHCLDDO)) DEALLOCATE (transmission_scatt_ir%AZPHCLDDO, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%AZPHACUP)) DEALLOCATE (transmission_scatt_ir%AZPHACUP, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")
    IF (ASSOCIATED(transmission_scatt_ir%AZPHACDO)) DEALLOCATE (transmission_scatt_ir%AZPHACDO, STAT=err)
    THROWM(err.NE.0, "mem deallocation error")

    CALL nullify_struct()
  ENDIF
  CATCH

CONTAINS

  SUBROUTINE nullify_struct()
    NULLIFY (transmission_scatt_ir%PHASEFN)
    NULLIFY (transmission_scatt_ir%SSA_SOLAR)
    NULLIFY (transmission_scatt_ir%SSA_THERMAL)
    NULLIFY (transmission_scatt_ir%LAYEROD_SOLAR)
    NULLIFY (transmission_scatt_ir%LAYEROD_THERMAL)
    NULLIFY (transmission_scatt_ir%OPDPAAER)
    NULLIFY (transmission_scatt_ir%OPDPSAER)
    NULLIFY (transmission_scatt_ir%GPARAER)
    NULLIFY (transmission_scatt_ir%GPARAERLA)
    NULLIFY (transmission_scatt_ir%OPDPAERLA)
    NULLIFY (transmission_scatt_ir%OPDPAERLASUN)
    NULLIFY (transmission_scatt_ir%SCAAER)
    NULLIFY (transmission_scatt_ir%OPDPACLD)
    NULLIFY (transmission_scatt_ir%OPDPSCLD)
    NULLIFY (transmission_scatt_ir%GPARCLDLA)
    NULLIFY (transmission_scatt_ir%GPARCLD)
    NULLIFY (transmission_scatt_ir%OPDPSCLS)
    NULLIFY (transmission_scatt_ir%GPARCLS)
    NULLIFY (transmission_scatt_ir%OPDPCLDLA)
    NULLIFY (transmission_scatt_ir%OPDPCLDLASUN)
    NULLIFY (transmission_scatt_ir%SCACLD)
    NULLIFY (transmission_scatt_ir%OPDPABS)
    NULLIFY (transmission_scatt_ir%OPDPSCA)
    NULLIFY (transmission_scatt_ir%OPDPACLSUN)
    NULLIFY (transmission_scatt_ir%OPDPACSUN)
    NULLIFY (transmission_scatt_ir%OPDPACL)
    NULLIFY (transmission_scatt_ir%OPDPAC)

    NULLIFY (transmission_scatt_ir%OPDPEXT)
    NULLIFY (transmission_scatt_ir%PHASINTUPAER)
    NULLIFY (transmission_scatt_ir%PHASINTDOAER)
    NULLIFY (transmission_scatt_ir%AZPHAERUP)
    NULLIFY (transmission_scatt_ir%AZPHAERDO)
    NULLIFY (transmission_scatt_ir%AZPHCLDUPLA)
    NULLIFY (transmission_scatt_ir%AZPHCLDDOLA)
    NULLIFY (transmission_scatt_ir%PHASINTUPCLD)
    NULLIFY (transmission_scatt_ir%PHASINTDOCLD)
    NULLIFY (transmission_scatt_ir%AZPHCLDUP)
    NULLIFY (transmission_scatt_ir%AZPHCLDDO)
    NULLIFY (transmission_scatt_ir%AZPHACUP)
    NULLIFY (transmission_scatt_ir%AZPHACDO)
  END SUBROUTINE nullify_struct

END SUBROUTINE rttov_alloc_trans_scatt_ir
