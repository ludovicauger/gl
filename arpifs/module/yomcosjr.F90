MODULE YOMCOSJR


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Cost function management for a reference (for data assimilation)

! FALTSEL  :  1 IF VALUE TO BE CONSIDERED FOR THE MINIMIZATION
!                    0 IF NOT
! FSURSEL  :  AS FALTSEL

! - Cost function splitted by wave number.

! FSPALT(.,.,JM)  :  VALUE OF THE COST-FUNCTION (BY LOCAL WAVE NUMBER)
! FSPSUR(.,JM)    :  AS FSPALT BUT FOR SURFACE FIELDS

!     REAL FALTSEL(NFLEVG,NF3D)
!     REAL FSURSEL(NFD2D)

!     REAL FSPALT(NFLEVL,NF3D,NUMP)
!     REAL FSPSUR(NFD2D,NUMP)

REAL_B,ALLOCATABLE:: FALTSEL(:,:)
REAL_B,ALLOCATABLE:: FSURSEL(:)

REAL_B,ALLOCATABLE:: FSPALT(:,:,:)
REAL_B,ALLOCATABLE:: FSPSUR(:,:)





!     ------------------------------------------------------------------
END MODULE YOMCOSJR
