SUBROUTINE RANDOM_CTLVEC(YDCV,LDINIT,LDMERR,LDTOVS,LDLAM,LDPARA)

!     Purpose.
!     --------
!       Generate random control vector.
!
!     Author.
!     -------
!       Y.Tremolet
!
!     Modifications.
!     --------------
!        Original : 18-Mar-2004
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE RANDOM_NUMBERS
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDCV 
LOGICAL, INTENT(IN) :: LDINIT 
LOGICAL, INTENT(IN) :: LDMERR 
LOGICAL, INTENT(IN) :: LDTOVS 
LOGICAL, INTENT(IN) :: LDLAM 
LOGICAL, INTENT(IN) :: LDPARA 

LOGICAL, SAVE :: LLINIT=.TRUE.
TYPE(randomNumberStream), SAVE :: YL_RANDOM_STREAM

REAL(KIND=JPRB), ALLOCATABLE :: ZTMP(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "setimzero.intfb.h"
#include "setran.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RANDOM_CTLVEC',0,ZHOOK_HANDLE)

!--- First call only: Initialize a private random number stream

IF (LLINIT) THEN
  CALL SETRAN(0,YL_RANDOM_STREAM)
  LLINIT=.FALSE.
ENDIF

ALLOCATE(ZTMP(YDCV%nsizeg))
call gaussian_distribution(ZTMP,YL_RANDOM_STREAM)
YDCV=ZTMP
DEALLOCATE(ZTMP)

IF (YDCV%linitcv .AND. .NOT.LDINIT) YDCV%initcv(:) = 0.0_JPRB
IF (YDCV%lmoderr .AND. .NOT.LDMERR) YDCV%moderr(:) = 0.0_JPRB
IF (YDCV%ltovscv .AND. .NOT.LDTOVS) YDCV%tovscv(:) = 0.0_JPRB
IF (YDCV%lam1d   .AND. .NOT.LDLAM ) YDCV%lamcv(:)  = 0.0_JPRB
IF (YDCV%npara>0 .AND. .NOT.LDPARA) YDCV%params(:) = 0.0_JPRB
CALL SETIMZERO(YDCV)

IF (LHOOK) CALL DR_HOOK('RANDOM_CTLVEC',1,ZHOOK_HANDLE)
END SUBROUTINE RANDOM_CTLVEC
