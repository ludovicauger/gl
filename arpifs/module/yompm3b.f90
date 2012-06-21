MODULE YOMPM3B


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ----------------------------------------------------------------
REAL_B,ALLOCATABLE:: RESU(:,:,:)
REAL_B,ALLOCATABLE:: RH(:)
REAL_B,ALLOCATABLE:: RPOUR(:,:,:)
REAL_B,ALLOCATABLE:: RPOZ(:,:,:)
REAL_B,ALLOCATABLE:: RNU(:,:,:)
REAL_B,ALLOCATABLE:: RNORM(:)
REAL_B,ALLOCATABLE:: VARI(:,:)
REAL_B,ALLOCATABLE:: QVALH(:)
REAL_B,ALLOCATABLE:: QVBH(:)

INTEGER_M,ALLOCATABLE:: NVERT(:)
!     ----------------------------------------------------------------
!     ----------------------------------------------------------------
END MODULE YOMPM3B
