MODULE YOMPPW


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    POST PROCESSING WORKING 

! XPLEV(NFLEVG)  : array containing pressure levels (in Pascal)
! NFPP3E : number of "extra" 3-D  fields in pres.lev. post-processing
! NFMP3E : number of "extra" 3-D  fields in model lev. post-processing
! NG3D1P : number of 3-D fields in pressure level post-processing
! NG3D1M : number of 3-D fields in model level post-processing

REAL_B,ALLOCATABLE:: XPLEV(:)
INTEGER_M :: NFPP3E
INTEGER_M :: NG3D1P
INTEGER_M :: NFMP3E
INTEGER_M :: NG3D1M





!     ------------------------------------------------------------------
END MODULE YOMPPW
