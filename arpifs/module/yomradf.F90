MODULE YOMRADF

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

! EMTD    - ?
! TRSW    - ?
! EMTC    - ?
! TRSC    - ?

! SRSWD   - downward SW radiation at the surface 
! SRLWD   - downward LW radiation at the surface
! SRSWDCS - clear-sky downward SW radiation at the surface
! SRLWDCS - clear-sky downward LW radiation at the surface 
! SRSWDV  - downward SW visible radiation at the surface
! SRSWDUV - downward SW ultraviolet radiation at the surface

REAL_B,ALLOCATABLE :: EMTD(:,:,:)
REAL_B,ALLOCATABLE :: TRSW(:,:,:)
REAL_B,ALLOCATABLE :: EMTC(:,:,:)
REAL_B,ALLOCATABLE :: TRSC(:,:,:)

REAL_B,ALLOCATABLE :: SRSWD(:,:)
REAL_B,ALLOCATABLE :: SRLWD(:,:)
REAL_B,ALLOCATABLE :: SRSWDCS(:,:)
REAL_B,ALLOCATABLE :: SRLWDCS(:,:)
REAL_B,ALLOCATABLE :: SRSWDV(:,:)
REAL_B,ALLOCATABLE :: SRSWDUV(:,:)
REAL_B,ALLOCATABLE :: EDRO(:,:)


END MODULE YOMRADF
