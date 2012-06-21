MODULE YOMFPEZO



#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------


!*    variables related to postprocessing on ezone of output geometry

! NFPEL    : number of gridpoints  in local ezone
! NFPEX    : maximum number of gridpoints  in local ezone
! NFPEG    : number of gridpoints  in global ezone
! NFPSTAE  : start indexes of local extension zones within global extension zone
! NSTREFP  : number of processors for the DM computations of pp. ext. zone
! NFPEBLKS : number of blocks in local extension zone buffer
! NFPROMEL : max; lenght of a block in local extension zone buffer
! NEFPSTART: Start index of points in a working array
! NEFPEND  : End index of points in a working array
! EFPGM    : map-factor over local/global extension zone  
! EFPNORX  : compass (first component)  over local/global extension zone
! EFPNORY  : compass (second component)  over local/global extension zon


INTEGER_M :: NFPEL
INTEGER_M :: NFPEX
INTEGER_M :: NFPEG
INTEGER_M :: NSTREFP
INTEGER_M :: NFPEBLKS
INTEGER_M :: NFPROMEL

INTEGER_M, ALLOCATABLE:: NFPSTAE(:)
INTEGER_M,ALLOCATABLE :: NEFPSTART(:)
INTEGER_M,ALLOCATABLE :: NEFPEND(:)
REAL_B, ALLOCATABLE:: EFPGM(:)
REAL_B, ALLOCATABLE:: EFPNORX(:)
REAL_B, ALLOCATABLE:: EFPNORY(:)


END MODULE YOMFPEZO
