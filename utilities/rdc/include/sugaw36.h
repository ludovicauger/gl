SUBROUTINE SUGAW36(KOUTENV,PCST,KN,PFN,PL,PDL,PW)
!     ------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARKIND2  ,ONLY : JPRH
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!     ------------------------------------------------------------------
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN) :: KOUTENV(2)
REAL(KIND=JPRB),INTENT(IN) :: PCST(2)
INTEGER(KIND=JPIM),INTENT(IN) :: KN
REAL(KIND=JPRB),INTENT(IN) :: PFN(0:KN/2)
REAL(KIND=JPRB),INTENT(OUT) :: PL(KN)
REAL(KIND=JPRH),INTENT(OUT) :: PDL(KN)
REAL(KIND=JPRB),INTENT(OUT) :: PW(KN)
!     ------------------------------------------------------------------
END SUBROUTINE SUGAW36
