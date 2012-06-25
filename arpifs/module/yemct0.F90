MODULE YEMCT0

USE PARKIND1  ,ONLY : JPRB 

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for the job - constant within job

!========== ALADIN SWITCH   =========================
!  LEQLIMSAT : switch to call sueqlimsat in cnt3 in order to force
!              relative humidity between 0. and 100 %    
!  LSMIXBC : spectrally mix bg field with first boundary file (canari)
!  ERESBC : grid resolution of boundary file before interpolation (in degrees)
!  VEXPLSMIX : exponent in vertical profile for LSMIXBC option

LOGICAL :: LEQLIMSAT

LOGICAL :: LSMIXBC
REAL(KIND=JPRB) :: ERESBC
REAL(KIND=JPRB) :: VEXPLSMIX
!     ------------------------------------------------------------------
END MODULE YEMCT0
