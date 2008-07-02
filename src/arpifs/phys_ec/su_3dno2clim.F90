#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!pgi$r opt=0 
SUBROUTINE SU_3DNO2CLIM

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU_3DNO2CLIM',0,ZHOOK_HANDLE)

IF (LHOOK) CALL DR_HOOK('SU_3DNO2CLIM',1,ZHOOK_HANDLE)
END SUBROUTINE SU_3DNO2CLIM

