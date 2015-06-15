!
! Copyright 2011 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

!> Handle model configuration for the IFS model

MODULE MTRAJ_MOD

USE YOMGFL5, ONLY : TGFL5
USE YOMGMV5, ONLY : TGMV5
IMPLICIT NONE
PRIVATE

PUBLIC :: MTRAJ, MTRAJ_SET, MTRAJ_UNSET, MTRAJ_CREATE, MTRAJ_DELETE

! ------------------------------------------------------------------------------

TYPE :: MTRAJ
  TYPE(TGMV5)  :: YRGMV5
  TYPE(TGFL5)  :: YRGFL5
END TYPE MTRAJ

! ------------------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------------------

SUBROUTINE MTRAJ_SET(SELF)
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
!!USE YOMGFL5  , ONLY : YRGFL5 !! now obsolete
!!USE YOMGMV5  , ONLY : YRGMV5 !! now obsolete
IMPLICIT NONE

TYPE(MTRAJ), TARGET, INTENT(IN) :: SELF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MTRAJ_MOD:MTRAJ_SET',0,ZHOOK_HANDLE)

!!YRGMV5  => SELF%YRGMV5 !! now obsolete
!!YRGFL5  => SELF%YRGFL5 !! now obsolete

IF (LHOOK) CALL DR_HOOK('MTRAJ_MOD:MTRAJ_SET',1,ZHOOK_HANDLE)

END SUBROUTINE MTRAJ_SET

! ------------------------------------------------------------------------------

SUBROUTINE MTRAJ_UNSET(SELF)
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
!!USE YOMGFL5  , ONLY : YRGFL5 !! now obsolete
!!USE YOMGMV5  , ONLY : YRGMV5 !! now obsolete
IMPLICIT NONE

TYPE(MTRAJ), INTENT(INOUT) :: SELF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MTRAJ_MOD:MTRAJ_UNSET',0,ZHOOK_HANDLE) 

!!NULLIFY(YRGMV5) !! now obsolete
!!NULLIFY(YRGFL5) !! now obsolete

IF (LHOOK) CALL DR_HOOK('MTRAJ_MOD:MTRAJ_UNSET',1,ZHOOK_HANDLE)

END SUBROUTINE MTRAJ_UNSET

! ------------------------------------------------------------------------------

SUBROUTINE MTRAJ_CREATE(SELF)
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
IMPLICIT NONE

TYPE(MTRAJ), INTENT(INOUT) :: SELF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MTRAJ_MOD:MTRAJ_CREATE',0,ZHOOK_HANDLE)

WRITE(0,*)'MTRAJ_MOD:MTRAJ_CREATE NOT IMPLEMENTED'

IF (LHOOK) CALL DR_HOOK('MTRAJ_MOD:MTRAJ_CREATE',1,ZHOOK_HANDLE)

END SUBROUTINE MTRAJ_CREATE

! ------------------------------------------------------------------------------

SUBROUTINE MTRAJ_DELETE(SELF)
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
IMPLICIT NONE
TYPE(MTRAJ), POINTER, INTENT(INOUT) :: SELF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MTRAJ_MOD:MTRAJ_DELETE',0,ZHOOK_HANDLE)

CALL MTRAJ_UNSET(SELF)

IF (ASSOCIATED(SELF)) DEALLOCATE(SELF)

IF (LHOOK) CALL DR_HOOK('MTRAJ_MOD:MTRAJ_DELETE',1,ZHOOK_HANDLE)

END SUBROUTINE MTRAJ_DELETE

! ------------------------------------------------------------------------------

END MODULE MTRAJ_MOD
