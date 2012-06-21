SUBROUTINE INI2SCAN2M(KVDAUX1,KFLDSGT1AUX)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NUNDEFLD  ,NFLEVG
USE YOMAUX   , ONLY : LVDAUX

!-------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(OUT) :: KVDAUX1
INTEGER_M,INTENT(OUT) :: KFLDSGT1AUX

!-------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IPTR, IPTX

!-------------------------------------------------------------------

! Initialise pointers to sensible values to avoid array bounds violations

KVDAUX1=NUNDEFLD


IPTX=1

IF (LVDAUX) THEN
  KVDAUX1= IPTX
  IPTX = IPTX+NFLEVG
ENDIF

KFLDSGT1AUX=IPTX-1

END SUBROUTINE INI2SCAN2M
