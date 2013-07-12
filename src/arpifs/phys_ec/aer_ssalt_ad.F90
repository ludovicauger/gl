SUBROUTINE AER_SSALT_AD 
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE
!-----------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_SSALT_AD',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_SSALT_AD',1,ZHOOK_HANDLE)
END SUBROUTINE AER_SSALT_AD

