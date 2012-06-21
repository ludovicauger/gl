MODULE PTRGPNH


#include "tsmbkind.h"

IMPLICIT NONE

SAVE


!*    Grid point array for non hydrostatic : strangers
!     used in the ALADIN project

REAL_B,ALLOCATABLE:: GPNH(:,:)

! -   Splitting of the array GPNH

!  === Strangers ===

REAL_B,ALLOCATABLE:: GPN3Y(:,:)
REAL_B,ALLOCATABLE:: GPNRR(:,:)
REAL_B,ALLOCATABLE:: GPNGL(:,:)
REAL_B,ALLOCATABLE:: GPNGM(:,:)
REAL_B,ALLOCATABLE:: GPNWW(:,:)

END MODULE PTRGPNH
