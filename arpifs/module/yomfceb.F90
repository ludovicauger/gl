MODULE YOMFCEB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for forecast error variances

! NLENFCEB              : length of buffer
! FCEBUF(NLENFCEB)      : buffer
! NSTAFCEB(NDGSA:NDGEN) : start adresses for packets within buffer
! NFCEBVO               : locates vorticity errors in buffer
! NFCEBZ                : locates geopotential errors in buffer
! NFCEBQ                : locates Q errors in buffer
! NFCEBTU               : locates unbalanced T errors in buffer
! NFCEBD                : locates divergence errors in buffer
! NFCEBO3               : locates unbalanced ozone errors in buffer
! NFCEBSPU              : locates unbalanced surface pressure errors

INTEGER_M :: NLENFCEB
INTEGER_M :: NFCEBVO
INTEGER_M :: NFCEBZ
INTEGER_M :: NFCEBQ
INTEGER_M :: NFCEBTU
INTEGER_M :: NFCEBD
INTEGER_M :: NFCEBO3
INTEGER_M :: NFCEBSPU

REAL_B,ALLOCATABLE:: FCEBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAFCEB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMFCEB
