MODULE QACOBS


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!--------------------------------------------------------------------
!    QACOBS: CANARI OBSERVATION PARAMETERS
!--------------------------------------------------------------------

!     NAME    TYPE     MEANING
!     ----    ----     -------

!     OROLIM   R   MAXIMUM ALTITUDE FOR SURFACE OBS USE
!     ORODIF   R   MAXIMUM ALTITUDE DIFFERENCE BETWEEN OBS AND MODEL
!--------------------------------------------------------------------

REAL_B :: OROLIM
REAL_B :: ORODIF

!     ------------------------------------------------------------------

END MODULE QACOBS
