MODULE YOMGT5B


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array for trajectory

! NLENGT5B              : length of buffer
! GT5BUF(NLENGT5B)      : buffer
! NSTAGT5B(NDGSA:NDGEN) : start adresses for latitudes within buffer

INTEGER_M :: NLENGT5B

REAL_B,ALLOCATABLE:: GT5BUF(:)
INTEGER_M,ALLOCATABLE:: NSTAGT5B(:)

! NGPSTROW              : grid-point start row
! NGPENDROW             : grid-point end row
! GPTRAJ                : grid point trajectory
! GPTRAJPK              : grid point trajectory - packed version
!                         Either GPTRAJ or GPTRAJPK is used

INTEGER_M :: NGPSTROW
INTEGER_M :: NGPENDROW

REAL_B,ALLOCATABLE:: GPTRAJ(:,:,:,:), GPTRAJPK(:,:,:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGT5B
