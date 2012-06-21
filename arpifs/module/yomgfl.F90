MODULE YOMGFL

#include "tsmbkind.h"

IMPLICIT NONE
SAVE

!     -------------------------------------------------------------------------

!*    GFL gridpoint arrays 
!     For the part of GFL that maps into spectral space see yomsp.F90 (SPGFL etc.)
!     All arrays have the layout(NPROMA,NFLEVG,"number of variables",NGPBLKS)

! GFL        - main GFL array holding t0 and t1 GFL variables
! GFLT1      - GFL array for t+dt quantities
! GFLSLP     - GFL array for use in semi-lagrangian physics
! GFL5       - trajectory GFL array
! GFL_DEPART - used in 3-D FGAT (LIDMODEL)

!     -------------------------------------------------------------------------

REAL_B,ALLOCATABLE :: GFL        (:,:,:,:)
REAL_B,ALLOCATABLE :: GFLT1      (:,:,:,:)
REAL_B,ALLOCATABLE :: GFLSLP     (:,:,:,:)
REAL_B,ALLOCATABLE :: GFL5       (:,:,:,:)
REAL_B,ALLOCATABLE :: GFL_DEPART (:,:,:,:)

!     -------------------------------------------------------------------------
END MODULE YOMGFL
