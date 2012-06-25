SUBROUTINE AER_BDGTMSS_TL 
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

!-----------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_BDGTMSS_TL',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_BDGTMSS_TL',1,ZHOOK_HANDLE)
END SUBROUTINE AER_BDGTMSS_TL

