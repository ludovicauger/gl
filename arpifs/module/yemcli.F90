MODULE YEMCLI

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

#ifdef DOC

! MODULE *YEMCLI* : new configuration E923

! Coordinates of the 2 corners of the input grid in a global one, 
! for the case LGLOBE=.FALSE.

#endif

INTEGER(KIND=JPIM) :: NILCLI1
INTEGER(KIND=JPIM) :: NILCLI2
INTEGER(KIND=JPIM) :: NJLCLI1
INTEGER(KIND=JPIM) :: NJLCLI2

END MODULE YEMCLI
