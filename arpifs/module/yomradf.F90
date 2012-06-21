MODULE YOMRADF

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

! EMTD    - longwave emissivity
! TRSW    - shortwave absorptivity
! EMTC    - clear-sky longwave emissivity
! TRSC    - clear-sky shortwave absorptivity

! SRSWD   - downward SW radiation at the surface 
! SRLWD   - downward LW radiation at the surface
! SRSWDCS - clear-sky downward SW radiation at the surface
! SRLWDCS - clear-sky downward LW radiation at the surface 
! SRSWDV  - downward SW visible radiation at the surface
! SRSWDUV - downward SW ultraviolet/visible radiation at the surface
! SRSWPAR - downward SW PAR radiation at the surface
! SRSWUVB - downward UV-B radiation at the surface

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
REAL_B,ALLOCATABLE :: SRSWPAR(:,:)
REAL_B,ALLOCATABLE :: SRSWUVB(:,:)


END MODULE YOMRADF
