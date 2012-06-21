MODULE PARTRMM


#include "tsmbkind.h"

IMPLICIT NONE


!*    PARTRMM - TRMM PARAMETERS

!        E. GERARD        ECMWF    12/05/1999


!     NAME                    MEANING
!     ----                    -------
!     JPMXTMLI    MAX NUMBER OF TRMM LINES IN 1 ORBIT
!     JPMXTMEL    MAX NUMBER OF ELEMENTS IN 1 SCANT

INTEGER_M :: JPMXTMLI
INTEGER_M :: JPMXTMEL
PARAMETER (JPMXTMLI=4000)
PARAMETER (JPMXTMEL=208)

!-----------------------------------------------------------------------

END MODULE PARTRMM
