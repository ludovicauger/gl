MODULE YOMVPOS


#include "tsmbkind.h"

USE FULLPOS_TYPES, ONLY : fullpos_request

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for vertical post-processing

!     XFPLEV    : values of post-processing levels
!     NXFPLEV   : number of post-processing levels

INTEGER_M :: NXFPLEV

REAL_B,ALLOCATABLE:: XFPLEV(:)

TYPE(fullpos_request) :: QFPTYPE

!     ------------------------------------------------------------------
END MODULE YOMVPOS
