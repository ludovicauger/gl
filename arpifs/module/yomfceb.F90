MODULE YOMFCEB


#include "tsmbkind.h"

USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for forecast error variances

! FCEBUF(NLENFCEB)      : buffer
! NFCEBVO               : locates vorticity errors in buffer
! NFCEBZ                : locates geopotential errors in buffer
! NFCEBQ                : locates Q errors in buffer
! NFCEBTU               : locates unbalanced T errors in buffer
! NFCEBD                : locates divergence errors in buffer
! NFCEBO3               : locates unbalanced ozone errors in buffer
! NFCEBSPU              : locates unbalanced surface pressure errors

INTEGER_M :: NFCEBVO
INTEGER_M :: NFCEBZ
INTEGER_M :: NFCEBQ
INTEGER_M :: NFCEBTU
INTEGER_M :: NFCEBD
INTEGER_M :: NFCEBO3
INTEGER_M :: NFCEBSPU

TYPE(gridpoint_buffer) :: FCEBUF

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMFCEB
