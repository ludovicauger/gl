SUBROUTINE DEALGES

!****-------------------------------------------------------------------
!**** DEALGES : Deallocate arrays used in computation of first guess
!****           constraint and CANARI.
!**** called by FREEMEM
!****-------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE QASSET   , ONLY : ESIG

!-----------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: J

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DEALGES',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
!*        1.    DEALLOCATE
!               ----------

IF (ALLOCATED(ESIG    )) DEALLOCATE(ESIG    )

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DEALGES',1,ZHOOK_HANDLE)
END SUBROUTINE DEALGES
