MODULE PARNUMC


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!*    PARNUMC - NUMERICAL CONSTANTS PARAMETERS

!        D. VASILJEVIC    ECMWF    19/09/94


!     NUMERICAL CONSTANTS PARAMETERS:
!     -------------------------------

!     JPMXBIT     MAX. NO. BITS PER COMPUTER WORD


INTEGER(KIND=JPIM) :: JPMXBIT
PARAMETER (JPMXBIT=32)

!-----------------------------------------------------------------------

END MODULE PARNUMC
