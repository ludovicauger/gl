! Description:
!> @file
!!   Copy a PC components structure.
!
!> @brief
!!   Copy a PC components structure.
!!
!! @param[in,out] pccomp1    copy of PC components structure
!! @param[in]     pccomp2    input PC components structure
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
SUBROUTINE rttov_copy_pccomp(pccomp1, pccomp2)

  USE rttov_types, ONLY : rttov_pccomp
  TYPE(rttov_pccomp), INTENT(INOUT) :: pccomp1
  TYPE(rttov_pccomp), INTENT(IN)    :: pccomp2
!INTF_END
    IF (ASSOCIATED(pccomp1%pcscores) .AND. ASSOCIATED(pccomp2%pcscores)) THEN
      pccomp1%pcscores = pccomp2%pcscores
    ENDIF
    IF (ASSOCIATED(pccomp1%bt_pccomp) .AND. ASSOCIATED(pccomp2%bt_pccomp)) THEN
      pccomp1%bt_pccomp = pccomp2%bt_pccomp
    ENDIF
    IF (ASSOCIATED(pccomp1%total_pccomp) .AND. ASSOCIATED(pccomp2%total_pccomp)) THEN
      pccomp1%total_pccomp = pccomp2%total_pccomp
    ENDIF
END SUBROUTINE 
