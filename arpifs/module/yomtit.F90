MODULE YOMTIT


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!   -----------------------------------------------------------------

!*   Buffer for trajectory array for the iteration in nonhydro. dynamics

!    NLENIT15B                    : length of buffer for 3D fields
!    TRAJIT(0:NSTOP,NLENIT15B)    : buffer for 3D fields
!    NSTAIT15B(NDGSA:NDGEN)       : start adresses for packets within
!                                   buffer

INTEGER_M :: NLENIT15B

REAL_B,ALLOCATABLE:: TRAJIT(:,:)
INTEGER_M,ALLOCATABLE:: NSTAIT15B(:)

!     containing pointers


!   ----------------------------------------------------------------
END MODULE YOMTIT
