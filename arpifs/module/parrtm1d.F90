MODULE PARRTM1D

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!     Parameters for 1-D radiation only computations from operational
!      library routines
!     991007  JJMorcrette
!     ------------------------------------------------------------------

INTEGER_M, PARAMETER :: JP_LON  = 5
INTEGER_M, PARAMETER :: JP_IDIA = 1
INTEGER_M, PARAMETER :: JP_FDIA = JP_LON-JP_IDIA+1
INTEGER_M, PARAMETER :: JP_TDIA = 1
INTEGER_M, PARAMETER :: JP_LEV  = 19
INTEGER_M, PARAMETER :: JP_LW   = 6
INTEGER_M, PARAMETER :: JP_SW   = 4
INTEGER_M, PARAMETER :: JP_NUA  = 24
INTEGER_M, PARAMETER :: JP_MODE = 1
INTEGER_M, PARAMETER :: JP_AER  = 6
INTEGER_M, PARAMETER :: JP_LEVP1= JP_LEV+1

!     ------------------------------------------------------------------
END MODULE PARRTM1D
