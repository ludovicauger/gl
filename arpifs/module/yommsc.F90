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
! N_DEFAULT_REAL_KIND - The KIND value of the default REAL kind
! N_DOUBLE_KIND       - The KIND value of double precision

INTEGER_M :: NINTLEN
INTEGER_M :: NREALEN
INTEGER_M :: NLOGLEN
INTEGER_M :: NDBLLEN

REAL, PRIVATE             :: Z_DEFAULT_REAL      ! intentionally not REAL_B
INTEGER_M, PARAMETER :: N_DEFAULT_REAL_KIND = KIND(Z_DEFAULT_REAL)

DOUBLE PRECISION, PRIVATE :: DL_DOUBLE_PRECISION ! intentionally not REAL_H
INTEGER_M, PARAMETER :: N_DOUBLE_KIND       = KIND(DL_DOUBLE_PRECISION)


!     ------------------------------------------------------------------
END MODULE YOMMSC
