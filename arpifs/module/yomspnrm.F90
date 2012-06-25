MODULE YOMSPNRM

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

! ----------------------------------------------------------------------

! * AVNRM[X]: Spectral norms computed under SPNORM
!   [X]=DIV for divergence

REAL(KIND=JPRB) :: AVNRMDIV

! ----------------------------------------------------------------------

END MODULE YOMSPNRM
