MODULE QACOBS


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!--------------------------------------------------------------------
!  CD QACOBS: CANARI OBSERVATION PARAMETERS
!--------------------------------------------------------------------

!     NAME    TYPE     MEANING
!     ----    ----     -------

!     OBNLAT   R   NORTHERN BOUNDARY OF OBSERVATION AREA
!     OBSLAT   R   SOUTHERN BOUNDARY OF OBSERVATION AREA
!     OBWLON   R   WESTERN BOUNDARY OF OBSERVATION AREA
!     OBELON   R   EASTERN BOUNDARY OF OBSERVATION AREA
REAL_B :: OBNLAT
REAL_B :: OBSLAT
REAL_B :: OBWLON
REAL_B :: OBELON

!     ------------------------------------------------------------------

END MODULE QACOBS
