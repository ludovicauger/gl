SUBROUTINE rttov_distribute_coefs(ioproc, coefs)
! Description:
!   Distribute the coefficients structure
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
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
! 2011/01 Initial version Tomas Wilhelmsson
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".

  USE parkind1, ONLY : jpim, jprb
  USE rttov_types, ONLY : rttov_coefs
!INTF_OFF
  USE yomhook, ONLY : LHOOK, DR_HOOK
!INTF_ON
  IMPLICIT NONE

  INTEGER(KIND=JPIM), INTENT(IN)    :: ioproc
  TYPE(rttov_coefs),  INTENT(INOUT) :: coefs  
!INTF_END

#include "rttov_distribute_coef.intfb.h"
#include "rttov_distribute_coef_pccomp.intfb.h"
#include "rttov_distribute_coef_scatt_ir.intfb.h"
#include "rttov_distribute_optpar_ir.intfb.h"

  REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  
  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_COEFS', 0_jpim, ZHOOK_HANDLE)

  CALL rttov_distribute_coef(ioproc, coefs%coef)
  CALL rttov_distribute_coef_pccomp(ioproc, coefs%coef_pccomp)
  CALL rttov_distribute_coef_scatt_ir(ioproc, coefs%coef_scatt_ir)
  CALL rttov_distribute_optpar_ir(ioproc, coefs%optp)
  
  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_COEFS', 1_jpim, ZHOOK_HANDLE)

END SUBROUTINE 
