MODULE YOMIOMI


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    variables and switches for minimisation IO scheme.
! LWARM   : .T. = WARM RESTART OF THE MINIMISATION
!           .F. = COLD RESTART OF THE MINIMISATION
! CFVATRA: full pathname for the hessian work file (warm start)
! NMUPD   : NUMBER OF UPDATES IN MINIMISATION CODES (specified if .not.linmem.)
CHARACTER CFVATRA*128
INTEGER_M :: NMUPD
LOGICAL LWARM
!     ------------------------------------------------------------------
END MODULE YOMIOMI
