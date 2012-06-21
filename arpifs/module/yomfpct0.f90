MODULE YOMFPCT0


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control of post-processing

! NFPCT0 : kind of call to CNT0 : 
!          =1 : standard post-processing
!          =0 : second (internal) part of so-called config. 927
!          =-1: last call to CNT0 in first part of so-called config. 927
!          =-2: last but one call to CNT0 in first part of so-called config. 927
! FPINCR : increment value while bogussing

INTEGER_M :: NFPCT0=1
REAL_B    :: FPINCR
!     ------------------------------------------------------------------
END MODULE YOMFPCT0
