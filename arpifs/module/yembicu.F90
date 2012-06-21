MODULE YEMBICU


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!  ----------------------------------------------------------------------

!* Define the relaxation coefficients

!     EALFA :  Relaxation coefficients alpha.
!     EALFAL,EALFAM: derivatives of EALFA

!     NEAL,NNAL, NMAL, REPA :  Constants used to compute relaxation
!                                    coefficients.


!     Arrays for relaxation

REAL_B,ALLOCATABLE:: EALFA(:,:)
REAL_B,ALLOCATABLE:: EALFAL(:,:)
REAL_B,ALLOCATABLE:: EALFAM(:,:)

REAL_B,ALLOCATABLE:: REPA(:)
INTEGER_M,ALLOCATABLE:: NFALFA(:)
INTEGER_M,ALLOCATABLE:: NEAL(:)
INTEGER_M,ALLOCATABLE:: NNAL(:)
INTEGER_M,ALLOCATABLE:: NMAL(:)

!     POINTER statements :


!      containing pointers :

!  ------------------------------------------------------------------
END MODULE YEMBICU
