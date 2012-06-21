MODULE YOMCOSJB

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Cost function management of first guess constraint
!*    (for data assimilation)

! FJBCOST  :  VALUE OF THE COST-FUNCTION

REAL(KIND=JPRB) :: FJBCOST

!     ------------------------------------------------------------------
END MODULE YOMCOSJB
