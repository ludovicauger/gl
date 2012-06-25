MODULE YOMCT3

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for the model  (changed at level 3)

! NSTEP       : current timestep of model
! LGPQINSP    : .TRUE. if grid-point Q initialized from spectral field

INTEGER(KIND=JPIM) :: NSTEP
LOGICAL :: LGPQINSP

!     ------------------------------------------------------------------
END MODULE YOMCT3
