INTERFACE
SUBROUTINE UNCOMPACT(PVALCO_COMPACT,KNELEM,KBITEXPONENT,KBITRADICAL,KPACK)
!     ------------------------------------------------------------------
IMPLICIT NONE
!     ------------------------------------------------------------------
REAL(KIND=8), INTENT(OUT)   :: PVALCO_COMPACT(:)
INTEGER(KIND=4), INTENT(IN) :: KNELEM
INTEGER(KIND=4), INTENT(IN) :: KBITEXPONENT,KBITRADICAL
INTEGER(KIND=8), INTENT(IN) :: KPACK(1:KNELEM)
!     ------------------------------------------------------------------
END SUBROUTINE UNCOMPACT
END INTERFACE
