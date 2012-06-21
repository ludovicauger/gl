MODULE YOMDMOBA


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!*
!      YOMDMOBA (lat,lon) CORNERS OF OBS AREA

!        D. PARADIS   METEO-FRANCE     10/11/97

!      NAME       TYPE       MEANING
!      ----       ----       -------
!    ROBLATNW     REAL     North-West latitude of the obs area associated
!                          to each proc.
!    ROBLONNW     REAL     North-West longitude
!    ROBLATSE     REAL     South-East latitude
!    ROBLONSE     REAL     South-East longitude
! all these arrays will be dimensionned at (NPROC).

REAL_B    , ALLOCATABLE :: ROBLATNW(:), ROBLONNW(:)
REAL_B    , ALLOCATABLE :: ROBLATSE(:), ROBLONSE(:)

!     ------------------------------------------------------------------
END MODULE YOMDMOBA
