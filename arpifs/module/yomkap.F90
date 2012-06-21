MODULE YOMKAP


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ---------------------------------------------------------------
!*     YOMKAP
!     Authors : Y.Bouteloup at COMPAS & F.Bouttier at GMAP 02 june 1993
!     ---------------------------------------------------------------
INTEGER_M, PARAMETER :: JPARLOC=100
INTEGER_M :: NPARLOC
INTEGER_M :: NSPECIF
INTEGER_M :: MLOCDEF(4,JPARLOC)
INTEGER_M :: NDIMLOC
INTEGER_M :: NPARACOV
INTEGER_M :: NSELTRAJ
LOGICAL LVARONLY
LOGICAL LEXPCOV
LOGICAL LCHKPRO
LOGICAL LCHKADJ


!     ---------------------------------------------------------------
END MODULE YOMKAP
