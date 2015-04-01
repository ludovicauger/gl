!> Handle trajectory for observation operators (aka GOM5)

module obstraj_mod

use parkind1, only: jprb, jpim
use yomhook,  only: lhook, dr_hook
USE yomlun,   ONLY: NULERR
USE GOM_MOD, ONLY: TYPE_GOM, GOM_DESTROY

implicit none
private
public :: obstraj, obstraj_setup, obstraj_delete

! ------------------------------------------------------------------------------

TYPE OBSTRAJ
  TYPE(TYPE_GOM), POINTER :: GOM5
END TYPE OBSTRAJ

! ------------------------------------------------------------------------------

integer, save :: icount = 0

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

SUBROUTINE OBSTRAJ_SETUP(SELF)
IMPLICIT NONE
TYPE(OBSTRAJ), INTENT(INOUT) :: SELF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sugoms.intfb.h"
#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('OBSTRAJ_MOD:OBSTRAJ_SETUP',0,ZHOOK_HANDLE)

icount=icount+1
if (icount>1) CALL ABOR1('OBSTRAJ_MOD:OBSTRAJ_SETUP: Only one GOM5 in IFS')
ALLOCATE(SELF%GOM5)
CALL SUGOMS(SELF%GOM5, .false.)

IF (LHOOK) CALL DR_HOOK('OBSTRAJ_MOD:OBSTRAJ_SETUP',1,ZHOOK_HANDLE)
END SUBROUTINE OBSTRAJ_SETUP

! ------------------------------------------------------------------------------

SUBROUTINE OBSTRAJ_DELETE(SELF)
IMPLICIT NONE
TYPE(OBSTRAJ), INTENT(INOUT) :: SELF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('OBSTRAJ_MOD:OBSTRAJ_DELETE',0,ZHOOK_HANDLE)

icount=icount-1
if (icount<0) CALL ABOR1('OBSTRAJ_MOD:OBSTRAJ_DELETE: icount<0')
WRITE(NULERR,*)'OBSTRAJ_MOD:OBSTRAJ_DELETE: Cannot delete GOM5 in IFS'
CALL GOM_DESTROY(SELF%GOM5) ! AJGDB Does this fix the memory leak?
NULLIFY(SELF%GOM5) ! **** Memory leak ****

IF (LHOOK) CALL DR_HOOK('OBSTRAJ_MOD:OBSTRAJ_DELETE',1,ZHOOK_HANDLE)
END SUBROUTINE OBSTRAJ_DELETE

! ------------------------------------------------------------------------------

end module obstraj_mod
