MODULE YOECND


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     -----------------------------------------------------------------
REAL_B,ALLOCATABLE:: CEVAPCU(:)

REAL_B :: REPFLM
REAL_B :: REPFLS
REAL_B :: REPQMI


!     -----------------------------------------------------------------
!*    CONTROL PARAMETERS FOR MOIST PROCESSES

! CEVAPCU(NFLEVG):
! REPFLM :  Minimum flux to avoid zero division in ice proportion
!           computations
! REPFLS :  Square-root of previous flux
! REPQMI :  Minimum specific humidity (security within QNEGAT)
!     -----------------------------------------------------------------
END MODULE YOECND
