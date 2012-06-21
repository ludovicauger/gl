MODULE YOMTPHY


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!   -----------------------------------------------------------------

!*   Buffer for trajectory array at time t-dt

!    NLENGT95B                    : length of buffer for 3D fields
!    NLENGTT5B                    : length of buffer for phys.tendencies
!    NLENGTS5B                    : length of buffer for surface fields
!    TRAJPHYS(NLENGT95B,0:NSTOP)  : buffer for 3D fields
!    TRAJPHTE(NLENGTT5B,0:NSTOP)  : buffer for 3D phys.tendencies
!    TRAJPHSF(NLENGTS5B,0:NSTOP+1): buffer for surface fields
!    NSTAGT95B(NDGSAG:NDGENG)     : start adresses for packets within buffer
!                                   for 3D fields
!    NSTAGTT5B(NDGSAG:NDGENG)     : start adresses for packets within buffer
!                                   for 3D phys. tendencies 
!    NSTAGTS5B(NDGSAG:NDGENG)     : start adresses for packets within buffer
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
