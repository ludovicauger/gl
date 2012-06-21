MODULE YOMVCGL

!     ------------------------------------------------------------------

!*     Global arrays for intermediate results of the forecast error
!      calculation

#include "tsmbkind.h"

USE CONTROL_VECTORS , ONLY : control_vector

IMPLICIT NONE
SAVE

TYPE(control_vector), ALLOCATABLE, DIMENSION(:), SAVE :: VCGLPC, VCGLEV

REAL_B, ALLOCATABLE :: RCGLPC(:)
REAL_B, ALLOCATABLE :: RCGLEV(:)

INTEGER_M :: NVCGLPC
INTEGER_M :: NVCGLEV

END MODULE YOMVCGL
