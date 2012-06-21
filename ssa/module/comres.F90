MODULE COMRES


#include "tsmbkind.h"

IMPLICIT NONE


!*     COMRES - RESOLUTION PARAMETERS

!     JAN HASELER     ECMWF     6/7/84 (original)
!     SAMI SAARINEN   ECMWF    5/12/95 (rewritten)

!     NAME    TYPE     PURPOSE
!     ----    ----     -------

!     NDGL     I   Number of latitudes
!     NDLON    I   Max. number of longitudes 
!                  - reduced gaussian grid: in equator
!                  -    full gaussian grid: every latitude row
!     NSMAX    I   Max. number of spectral coeffs. (e.g. 106 or 213)
!     NLOEN    I   Array of number of longitudes
!     NLAT_PTR I   Array of pointers to the beginning of each LAT-row
!     ARESOL   R   Resolution in degrees per each latitude row

INTEGER_M :: NDGL
INTEGER_M :: NDLON
INTEGER_M :: NSMAX
INTEGER_M,ALLOCATABLE:: NLOEN(:)
INTEGER_M,ALLOCATABLE:: NLAT_PTR(:)
REAL_B,ALLOCATABLE:: ARESOL(:)

!-----------------------------------------------------------------------

END MODULE COMRES
