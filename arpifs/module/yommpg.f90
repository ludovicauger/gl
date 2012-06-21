MODULE YOMMPG


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Global view variables mainly used to handle reading and
!     writing of grib data

! NPOSSP    : Defines partitioning of global spectral fields among PEs
! NPOSCP    : As NPOSSP for NCMAX arrays
! NPOSTP    : As NPOSSP for NTMAX arrays
! NDIM0G    : Defines partitioning of global spectral fields among PEs 


INTEGER_M,ALLOCATABLE:: NPOSSP(:)
INTEGER_M,ALLOCATABLE:: NPOSCP(:)
INTEGER_M,ALLOCATABLE:: NPOSTP(:)
INTEGER_M,ALLOCATABLE:: NDIM0G(:)


END MODULE YOMMPG
