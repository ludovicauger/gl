SUBROUTINE rttov_distribute_optpar_ir(ioproc, optp)
! Description:
!   Distribute the IR optical parameter coefficient structure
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
! 2014/03 Dangling pointers fixed - Alan Geer
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
#include "throw.h"
  USE parkind1, ONLY : jpim, jprb
  USE rttov_types, ONLY : rttov_optpar_ir
!INTF_OFF
  USE rttov_distribute_mod, ONLY: rttov_distribute
  USE yomhook, ONLY : LHOOK, DR_HOOK
!INTF_ON
  IMPLICIT NONE
  INTEGER(KIND=JPIM),    INTENT(IN)    :: ioproc
  TYPE(rttov_optpar_ir), INTENT(INOUT) :: optp
!INTF_END

#include "rttov_distribute_coef_scatt_ir.intfb.h"
#include "rttov_nullify_coef_scatt_ir.intfb.h"

  INTEGER(KIND=JPIM) :: n, ndim, err
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

  TRY

  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_OPTPAR_IR', 0_jpim, ZHOOK_HANDLE)


  IF (ASSOCIATED(optp%optpaer)) THEN
    ndim = UBOUND(optp%optpaer,DIM=1)
  ELSE
    ndim = -1
  ENDIF
  CALL rttov_distribute(ioproc, ndim)
  IF (ndim > 0) THEN
    IF (.NOT. ASSOCIATED(optp%optpaer)) THEN
      ALLOCATE (optp%optpaer(ndim), STAT = ERR)
      THROWM( ERR .NE. 0, "allocation of optp %optpaer arrays")
      DO n = 1, ndim
        call rttov_nullify_coef_scatt_ir(optp%optpaer(n))
      ENDDO
    ENDIF
    DO n = 1, ndim
      CALL rttov_distribute_coef_scatt_ir(ioproc, optp%optpaer(n)) 
    ENDDO
  ENDIF

  IF (ASSOCIATED(optp%optpwcl)) THEN
    ndim = UBOUND(optp%optpwcl,DIM=1)
  ELSE
    ndim = -1
  ENDIF
  CALL rttov_distribute(ioproc, ndim)  
  IF (ndim > 0) THEN
    IF (.NOT. ASSOCIATED(optp%optpwcl)) THEN
      ALLOCATE (optp%optpwcl(ndim), STAT = ERR)
      THROWM( ERR .NE. 0, "allocation of optp %optpwcl arrays")
      DO n = 1, ndim
        call rttov_nullify_coef_scatt_ir(optp%optpwcl(n))
      ENDDO
    ENDIF
    DO n = 1, ndim
      CALL rttov_distribute_coef_scatt_ir(ioproc, optp%optpwcl(n))
    ENDDO
  ENDIF

  IF (ASSOCIATED(optp%optpicl)) THEN
    ndim = UBOUND(optp%optpicl,DIM=1)
  ELSE
    ndim = -1
  ENDIF
  CALL rttov_distribute(ioproc, ndim)
  IF (NDIM > 0) THEN
    IF (.NOT. ASSOCIATED(optp%optpicl)) THEN
      ALLOCATE (optp%optpicl(ndim), STAT = ERR)
      THROWM( ERR .NE. 0, "allocation of optp %optpicl arrays")
      DO n = 1, ndim
        call rttov_nullify_coef_scatt_ir(optp%optpicl(n))
      ENDDO
    ENDIF
    DO n = 1, ndim
      CALL rttov_distribute_coef_scatt_ir(ioproc, optp%optpicl(n))
    ENDDO
  ENDIF
    
  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_OPTPAR_IR', 1_jpim, ZHOOK_HANDLE)
  CATCH
  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_OPTPAR_IR', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE 
