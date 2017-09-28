MODULE YOMFPEZO

USE PARKIND1  ,ONLY : JPIM, JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    variables related to postprocessing on ezone of output geometry

! NSTREFP  : number of processors for the DM computations of pp. ext. zone
! RCO_EZO  : number of rows to shift the virtual extension zone from the limits
!            toward the center of the input domain

INTEGER(KIND=JPIM) :: NSTREFP = 0
REAL(KIND=JPRB) :: RCO_EZO = 80.0_JPRB

END MODULE YOMFPEZO
