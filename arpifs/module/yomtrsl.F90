MODULE YOMTRSL


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!   -----------------------------------------------------------------

!*   Buffer for trajectory array at time t-dt
!    (used for tangent-linear and adjoint of semi-Lagrangian)

!    NLENGTSLB                    : length of buffer for 3D fields
!    NTRSLTYPE                    : trajectory storage method -
!                                   =0 no storage (only works for LELTRA=T)
!                                   =1 minimum storage
!                                   =2 more storage, less computation
!    TRAJSL(0:NSTOP,NLENGTSLB)    : buffer for 3D fields
!    NSTAGTSLB(NDGSA:NDGEN)       : start adresses for packets within buffer
!                                   for 3D fields

INTEGER_M :: NLENGTSLB
INTEGER_M :: NTRSLTYPE

REAL_B,ALLOCATABLE:: TRAJSL(:,:)
INTEGER_M,ALLOCATABLE:: NSTAGTSLB(:)

!   ----------------------------------------------------------------
END MODULE YOMTRSL
