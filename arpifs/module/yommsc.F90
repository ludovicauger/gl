MODULE YOMMSC


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Basic parameters

! NINTLEN             - length of INTEGER_M variables in bytes
! NLOGLEN             - length of logicals in bytes
! NREALEN             - length of REAL_B variables in bytes
! NDBLLEN             - length of REAL_H variables in bytes
! N_REAL_B_KIND       - The KIND value of REAL_B
! N_DEFAULT_REAL_KIND - The KIND value of the default REAL kind
! N_DOUBLE_KIND       - The KIND value of double precision

INTEGER_M :: NINTLEN
INTEGER_M :: NREALEN
INTEGER_M :: NLOGLEN
INTEGER_M :: NDBLLEN
INTEGER_M :: N_REAL_B_KIND
INTEGER_M :: N_REAL_H_KIND
INTEGER_M :: N_DEFAULT_REAL_KIND
INTEGER_M :: N_DOUBLE_KIND

!     ------------------------------------------------------------------
END MODULE YOMMSC
