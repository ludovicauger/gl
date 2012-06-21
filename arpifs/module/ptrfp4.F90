MODULE PTRFP4


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! === PHYSICS AND FLUXES ===

!     NFLDFPP : field pointer
!     NBITFPP : number of bit when writing output file
!     NDOMFPP : number of subdomains for each field
!     NINDFPP : indexes of subdomains for each field

INTEGER_M,ALLOCATABLE:: NBITFPP(:)
INTEGER_M,ALLOCATABLE:: NFLDFPP(:)
INTEGER_M,ALLOCATABLE:: NDOMFPP(:)
INTEGER_M,ALLOCATABLE:: NINDFPP(:,:)

!     ------------------------------------------------------------------
END MODULE PTRFP4
