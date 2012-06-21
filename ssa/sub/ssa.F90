PROGRAM ssa

!     Surface and Screene-level Analysis :: The main driver program

!     S.Saarinen - ECMWF; 1995-96, 1997-

!     SSA     - snow surface analysis (1995-1996 winter)
!     T2M     - 2 meter temperature analysis (Fall 1997)
!     RH2M    - 2 meter relative humidity analysis (Fall 1997)
!     T2DP    - 2 meter dew point analysis (planned ?)
!     PRECIP  - precipitation analysis (planned ?)


#include "tsmbkind.h"
USE YOMERRTRAP

IMPLICIT NONE


CALL SET_ERR_TRAP
CALL CONTROL_SSA

END PROGRAM SSA



