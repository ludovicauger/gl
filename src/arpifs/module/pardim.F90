MODULE PARDIM

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     JPMXLE : MAXIMUM NUMBER OF LEVELS
!     JPMXGL : MAXIMUM NUMBER OF GAUSSIAN LATITUDES 
!     JPSLWIDE: maximum allowed number of rows for interpolation halos.
!     JPFPPYX : Maximum number of fields in catalogue cilipdy

INTEGER(KIND=JPIM), PARAMETER :: JPMXLE=200
INTEGER(KIND=JPIM), PARAMETER :: JPMXGL=4000
INTEGER(KIND=JPIM), PARAMETER :: JPSLWIDE=48
INTEGER(KIND=JPIM), PARAMETER :: JPFPPYX=17
INTEGER(KIND=JPIM), PARAMETER :: JPNULNAM=4

!     ------------------------------------------------------------------
END MODULE PARDIM
