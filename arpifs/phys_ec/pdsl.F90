FUNCTION PDSL(P_S,P_SIGMA)

!***  DETERMINE PROBABILITY DISTRIBUTION OF SLOPES

!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     S              REAL         SLOPE
!     SIGMA          REAL         RMS SLOPE

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

REAL(KIND=JPRB) :: P_S
REAL(KIND=JPRB) :: P_SIGMA

REAL(KIND=JPRB) :: PDSL

REAL(KIND=JPRB) :: Z_PI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*    1.0  DETERMINE PROBABILITY DISTRIBUTION.
!          -----------------------------------

IF (LHOOK) CALL DR_HOOK('PDSL',0,ZHOOK_HANDLE)
Z_PI = 4._JPRB*ATAN(1.0_JPRB)
PDSL  = 1.0_JPRB/(P_SIGMA*SQRT(2.0_JPRB*Z_PI))*EXP(-0.5_JPRB*(P_S/P_SIGMA)**2)

IF (LHOOK) CALL DR_HOOK('PDSL',1,ZHOOK_HANDLE)
END FUNCTION PDSL
