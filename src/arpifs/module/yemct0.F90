MODULE YEMCT0

USE PARKIND1  ,ONLY : JPRB 

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for the job - constant within job

!========== ALADIN SWITCH   =========================
!  LEQLIMSAT : switch to call sueqlimsat in cnt3 in order to force
!              relative humidity between 0. and 100 %    

LOGICAL :: LEQLIMSAT
!     ------------------------------------------------------------------
END MODULE YEMCT0
