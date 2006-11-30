MODULE YOMRADACT

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!*     *yomradact* Used in radact to save temporary variables

REAL(KIND=JPRB) :: CFOZQ(11)
REAL(KIND=JPRB) :: CFOZH(11)
REAL(KIND=JPRB) :: CFAES(21)
REAL(KIND=JPRB) :: CFAEL(21)
REAL(KIND=JPRB) :: CFAEU(21)
REAL(KIND=JPRB) :: CFAED(21)

REAL(KIND=JPRB) :: VZSIN
LOGICAL :: LFIRST
!     ------------------------------------------------------------------
END MODULE YOMRADACT
