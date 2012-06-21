MODULE YOMGTNB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array time - acc. of physical tendencies (NMI)

! NLENGTNB : length of buffer
! NWFADT   : number of fourier components on computational sphere
!            to be retained consistent with filtering parameters on
!            real sphere taking into account rotation and stretching
! GTNBUF(NLENGTNB)      : buffer
! NSTAGTNB(NDGSAG:NDGENG) : start adresses for packets within buffer

INTEGER_M :: NLENGTNB
INTEGER_M :: NWFADT

REAL_B,ALLOCATABLE:: GTNBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAGTNB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGTNB
