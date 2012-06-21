MODULE YOMVCGL


!     ------------------------------------------------------------------

!*     Global arrays for intermediate results of the forecast error
!      calculation

#include "tsmbkind.h"

USE YOM_DISTRIBUTED_VECTORS , ONLY : distributed_vector


IMPLICIT NONE

SAVE

TYPE (distributed_vector), ALLOCATABLE, DIMENSION(:) ::VCGLPC, VCGLWK, VCGLEV

REAL_B,ALLOCATABLE:: RCGLPC(:)
REAL_B,ALLOCATABLE:: RCGLEV(:)

INTEGER_M :: NVCGLPC
INTEGER_M :: NVCGLEV


END MODULE YOMVCGL
