MODULE YOMTPHY


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!   -----------------------------------------------------------------

!*   Buffer for trajectory array at time t-dt

!    NLENGT95B                    : length of buffer for 3D fields
!    NLENGTT5B                    : length of buffer for phys.tendencies
!    NLENGTS5B                    : length of buffer for surface fields
!    TRAJPHYS(0:NSTOP,NLENGT95B)  : buffer for 3D fields
!    TRAJPHTE(0:NSTOP,NLENGTT5B)  : buffer for 3D phys.tendencies
!    TRAJPHSF(0:NSTOP+1,NLENGTS5B): buffer for surface fields
!    NSTAGT95B(NDGSA:NDGEN)       : start adresses for packets within buffer
!                                   for 3D fields
!    NSTAGTT5B(NDGSA:NDGEN)       : start adresses for packets within buffer
!                                   for 3D phys. tendencies 
!    NSTAGTS5B(NDGSA:NDGEN)       : start adresses for packets within buffer
!                                   for surface fields

INTEGER_M :: NLENGT95B
INTEGER_M :: NLENGTT5B
INTEGER_M :: NLENGTS5B

REAL_B,ALLOCATABLE:: TRAJPHYS(:,:)
INTEGER_M,ALLOCATABLE:: NSTAGT95B(:)
REAL_B,ALLOCATABLE:: TRAJPHTE(:,:)
INTEGER_M,ALLOCATABLE:: NSTAGTT5B(:)
REAL_B,ALLOCATABLE:: TRAJPHSF(:,:)
INTEGER_M,ALLOCATABLE:: NSTAGTS5B(:)

!     containing pointers


!   ----------------------------------------------------------------
END MODULE YOMTPHY
