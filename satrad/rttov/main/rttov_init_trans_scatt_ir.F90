! Description:
!> @file
!!   Initialise internal transmission_scatt_ir structure.
!
!> @brief
!!   Initialise internal transmission_scatt_ir structure.
!!
!! @param[in,out] transmission_scatt_ir  transmission_scatt_ir structure to initialise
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
SUBROUTINE rttov_init_trans_scatt_ir(transmission_scatt_ir)

  USE rttov_types, ONLY : rttov_transmission_scatt_ir
!INTF_OFF
  USE parkind1, ONLY : jprb, jpim
!INTF_ON
  IMPLICIT NONE

  TYPE(rttov_transmission_scatt_ir), INTENT(INOUT) :: transmission_scatt_ir
!INTF_END
  INTEGER(jpim) :: i

  IF (ASSOCIATED(transmission_scatt_ir%OPDPAAER)    ) transmission_scatt_ir%OPDPAAER     = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPSAER)    ) transmission_scatt_ir%OPDPSAER     = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%GPARAER)     ) transmission_scatt_ir%GPARAER      = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%GPARAERLA)   ) transmission_scatt_ir%GPARAERLA    = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPAERLA)   ) transmission_scatt_ir%OPDPAERLA    = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPACLD)    ) transmission_scatt_ir%OPDPACLD     = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPSCLD)    ) transmission_scatt_ir%OPDPSCLD     = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%GPARCLD)     ) transmission_scatt_ir%GPARCLD      = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%GPARCLDLA)   ) transmission_scatt_ir%GPARCLDLA    = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPSCLS)    ) transmission_scatt_ir%OPDPSCLS     = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%GPARCLS)     ) transmission_scatt_ir%GPARCLS      = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPCLDLA)   ) transmission_scatt_ir%OPDPCLDLA    = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPACL)     ) transmission_scatt_ir%OPDPACL      = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPAC)      ) transmission_scatt_ir%OPDPAC       = 0._jprb

  IF (ASSOCIATED(transmission_scatt_ir%PHASEFN)) THEN
    DO i = 1, SIZE(transmission_scatt_ir%PHASEFN)
      IF (ASSOCIATED(transmission_scatt_ir%PHASEFN(i)%LEGCOEF)) transmission_scatt_ir%PHASEFN(i)%LEGCOEF = 0._jprb
    ENDDO
  ENDIF
  IF (ASSOCIATED(transmission_scatt_ir%OPDPAERLASUN)) transmission_scatt_ir%OPDPAERLASUN = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%SCAAER)      ) transmission_scatt_ir%SCAAER       = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPCLDLASUN)) transmission_scatt_ir%OPDPCLDLASUN = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%SCACLD)      ) transmission_scatt_ir%SCACLD       = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPACLSUN)  ) transmission_scatt_ir%OPDPACLSUN   = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPACSUN)   ) transmission_scatt_ir%OPDPACSUN    = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPABS)     ) transmission_scatt_ir%OPDPABS      = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%OPDPSCA)     ) transmission_scatt_ir%OPDPSCA      = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%SSA_SOLAR)   ) transmission_scatt_ir%SSA_SOLAR    = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%SSA_THERMAL) ) transmission_scatt_ir%SSA_THERMAL  = 0._jprb

  IF (ASSOCIATED(transmission_scatt_ir%OPDPEXT)     ) transmission_scatt_ir%OPDPEXT      = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%PHASINTUPAER)) transmission_scatt_ir%PHASINTUPAER = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%PHASINTDOAER)) transmission_scatt_ir%PHASINTDOAER = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%AZPHAERUP)   ) transmission_scatt_ir%AZPHAERUP    = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%AZPHAERDO)   ) transmission_scatt_ir%AZPHAERDO    = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%AZPHCLDUPLA) ) transmission_scatt_ir%AZPHCLDUPLA  = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%AZPHCLDDOLA) ) transmission_scatt_ir%AZPHCLDDOLA  = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%PHASINTUPCLD)) transmission_scatt_ir%PHASINTUPCLD = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%PHASINTDOCLD)) transmission_scatt_ir%PHASINTDOCLD = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%AZPHCLDUP)   ) transmission_scatt_ir%AZPHCLDUP    = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%AZPHCLDDO)   ) transmission_scatt_ir%AZPHCLDDO    = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%AZPHACUP)    ) transmission_scatt_ir%AZPHACUP     = 0._jprb
  IF (ASSOCIATED(transmission_scatt_ir%AZPHACDO)    ) transmission_scatt_ir%AZPHACDO     = 0._jprb
END SUBROUTINE
