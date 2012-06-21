MODULE YOMMUL


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Multi-tasking control

!     M      : ZONAL WAVE NUMBER
!     MLAT   : LATITUDE
!     N      : TOTAL WAVE NUMBER
!     NVEROU : MULTI-TASKING LOCK
!     MCSET  : OBSERVATION SET NUMBER


INTEGER_M, PARAMETER :: JPTASKS=16
INTEGER_M :: NTSKCA(9,JPTASKS)
INTEGER_M :: M
INTEGER_M :: MLAT
INTEGER_M :: N
INTEGER_M :: NVEROU
INTEGER_M :: MCSET
INTEGER_M :: NCGPC
INTEGER_M :: NTSKCAP
INTEGER_M :: NSTKSZ
INTEGER_M :: NSTKINC


!     ------------------------------------------------------------------
END MODULE YOMMUL
