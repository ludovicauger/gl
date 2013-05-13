INTERFACE
SUBROUTINE COMPACT(PVALCO_COMPACT,KNELEM,KBITEXPONENT,KBITRADICAL,PVALCO)
!     ------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPRB
IMPLICIT NONE
!     ------------------------------------------------------------------
REAL(KIND=JPRB), DIMENSION(:), INTENT(IN) :: PVALCO_COMPACT
INTEGER(KIND=4), INTENT(INOUT) :: KNELEM
INTEGER(KIND=4), INTENT(IN)    :: KBITEXPONENT,KBITRADICAL
REAL(KIND=8)   , INTENT(OUT)   :: PVALCO(:)
!     ------------------------------------------------------------------
END SUBROUTINE COMPACT
END INTERFACE
