FUNCTION ERF(P_V)

!***  DETERMINE ERROR FUNCTION

!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     V              REAL         SHADE PARAMETER

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

REAL(KIND=JPRB) :: P_V

REAL(KIND=JPRB) :: ERF

REAL(KIND=JPRB) :: Z_A1, Z_A2, Z_A3, Z_P, Z
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*    1. DETERMINE SHADOW FACTOR.
!     ---------------------------

IF (LHOOK) CALL DR_HOOK('ERF',0,ZHOOK_HANDLE)
Z_P  = .47047_JPRB
Z_A1 = .3480242_JPRB
Z_A2 = -.0958798_JPRB
Z_A3 = .7478556_JPRB

Z = 1.0_JPRB/(1.0_JPRB+Z_P*P_V)

ERF = 1.0_JPRB -(Z_A1*Z+Z_A2*Z**2+Z_A3*Z**3)*EXP(-P_V**2)

IF (LHOOK) CALL DR_HOOK('ERF',1,ZHOOK_HANDLE)
END FUNCTION ERF
