!> Handle trajectory for observation operators (aka GOM5)

MODULE OBSTRAJ_MOD

USE PARKIND1, ONLY: JPRB, JPIM
USE YOMHOOK,  ONLY: LHOOK, DR_HOOK
USE YOMLUN,   ONLY: NULERR
USE GOM4OOPS_MOD, ONLY: TYPE_GOM4OOPS
USE GOM_MOD, ONLY: GOM_DESTROY

IMPLICIT NONE
PRIVATE
PUBLIC :: OBSTRAJ, OBSTRAJ_SETUP, OBSTRAJ_DELETE

! ------------------------------------------------------------------------------

TYPE OBSTRAJ
  TYPE(TYPE_GOM4OOPS), POINTER :: GOM5
END TYPE OBSTRAJ

! ------------------------------------------------------------------------------

INTEGER, SAVE :: ICOUNT = 0

! ------------------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------------------

SUBROUTINE OBSTRAJ_SETUP(SELF)
IMPLICIT NONE
TYPE(OBSTRAJ),  INTENT(INOUT) :: SELF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!#include "sugoms.intfb.h"
#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('OBSTRAJ_MOD:OBSTRAJ_SETUP',0,ZHOOK_HANDLE)

ICOUNT=ICOUNT+1
!IF (ICOUNT>1) CALL ABOR1('OBSTRAJ_MOD:OBSTRAJ_SETUP: Only one GOM5 in IFS')
ALLOCATE(SELF%GOM5)
SELF%GOM5%LLINEAR=.FALSE.
SELF%GOM5%LNEED_SETUP=.TRUE.

IF (LHOOK) CALL DR_HOOK('OBSTRAJ_MOD:OBSTRAJ_SETUP',1,ZHOOK_HANDLE)
END SUBROUTINE OBSTRAJ_SETUP

! ------------------------------------------------------------------------------

SUBROUTINE OBSTRAJ_DELETE(SELF)
IMPLICIT NONE
TYPE(OBSTRAJ), INTENT(INOUT) :: SELF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('OBSTRAJ_MOD:OBSTRAJ_DELETE',0,ZHOOK_HANDLE)

ICOUNT=ICOUNT-1
IF (ICOUNT<0) CALL ABOR1('OBSTRAJ_MOD:OBSTRAJ_DELETE: icount<0')
WRITE(NULERR,*)'OBSTRAJ_MOD:OBSTRAJ_DELETE: Cannot delete GOM5 in IFS'
CALL GOM_DESTROY(SELF%GOM5%GOM) ! AJGDB Does this fix the memory leak?
NULLIFY(SELF%GOM5) ! **** Memory leak ****

IF (LHOOK) CALL DR_HOOK('OBSTRAJ_MOD:OBSTRAJ_DELETE',1,ZHOOK_HANDLE)
END SUBROUTINE OBSTRAJ_DELETE

! ------------------------------------------------------------------------------

END MODULE OBSTRAJ_MOD
