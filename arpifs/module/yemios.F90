MODULE YEMIOS


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

! -----------------------------------------------------------------
!      CEIOLS : Path name for lateral boundary  I/O work file.

!      NEIOLS : MIO package file reference for lateral boundary
!               work file. (logical unit number)

!      NEBLIO3 : Buffer length for I/O on lateral boundary work file

!      NEIOBF3 : Number of buffers for I/O on lateral boundary work file

!      GEIOLS(NPROMA,NG3D3*NFLEV+NG2D3) : Storage array for lateral boundary fields.

! -------- NON HYDROSTATIC GRIDPOINT WORKFILE  -------------

! CIOGPNH  : PATHNAME FOR WORK FILE
! NIOGPNH  : MIO PACKAGE FILE REFERENCE FOR WORK FILE
! NPCKFGN  : PACKING FACTOR
! NEXPBGN  : NUMBER OF BITS USED FOR EXPONENT WHEN PACKING


CHARACTER*120 CEIOLS
CHARACTER*120 CIOGPNH


INTEGER_M :: NEIOLS
INTEGER_M :: NEBLIO3
INTEGER_M :: NEIOBF3
INTEGER_M :: NIOGPNH
INTEGER_M :: NPCKFGN
INTEGER_M :: NEXPBGN

REAL_B,ALLOCATABLE:: GEIOLS(:,:)

! - Common containing pointers


! -------------------------------------------------------------------------
END MODULE YEMIOS
