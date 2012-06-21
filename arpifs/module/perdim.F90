MODULE PERDIM

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! === Dimensions of the relatives adresses and length arrays ===

INTEGER(KIND=JPIM), PARAMETER :: JPN1SP=2

!     Dimension for reading alpha function parameters
INTEGER(KIND=JPIM), PARAMETER :: JPALFNM=10

!     ------------------------------------------------------------------
END MODULE PERDIM
