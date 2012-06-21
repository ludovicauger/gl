MODULE YOMCOSJO1


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!*
!     YOMCOSJO1 - JO TABLES

!     D. VASILJEVIC    90/02/21  ECMWF

! FJO(2,NMXOTP  ,NMXSOBT ,NMXVAR  ,NMXAREA )
! FJOS(NMXSET)

REAL_B,ALLOCATABLE:: FJO(:,:,:,:,:)
REAL_B,ALLOCATABLE:: FJOS(:)



!     ------------------------------------------------------------------
END MODULE YOMCOSJO1
