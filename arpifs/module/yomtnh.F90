MODULE YOMTNH


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!   -----------------------------------------------------------------

!*   Buffer for trajectory array at time t-dt (nonhydrostatic dynamics)

!    NLENNH95B                    : length of buffer for 3D fields
!    TRAJNH(0:NSTOP,NLENNH95B)    : buffer for 3D fields
!    NSTANH95B(NDGSA:NDGEN)       : start adresses for packets within 
!                                   buffer

INTEGER_M :: NLENNH95B

REAL_B,ALLOCATABLE:: TRAJNH(:,:)
INTEGER_M,ALLOCATABLE:: NSTANH95B(:)

!     containing pointers


!   ----------------------------------------------------------------
END MODULE YOMTNH
