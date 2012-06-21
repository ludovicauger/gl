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
!       ** N.B. Only NTRSLTYPE=2 is supported in the 3-d model **
!    NPCKSLTRAJ                   : packing factor (<=2) for SL trajectory
!    TRAJSL(0:NSTOP,NLENGTSLB)    : buffer for 3D fields
!    NSTAGTSLB(NDGSA:NDGEN)       : start adresses for packets within buffer
!                                   for 3D fields

INTEGER_M :: NLENGTSLB
INTEGER_M :: NTRSLTYPE
INTEGER_M :: NPCKSLTRAJ

REAL_B,ALLOCATABLE:: TRAJSL(:,:)
INTEGER_M,ALLOCATABLE:: NSTAGTSLB(:)

!   ----------------------------------------------------------------
END MODULE YOMTRSL
