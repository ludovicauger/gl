MODULE YOMRFPDS



#include "tsmbkind.h"

USE PARFPOS, ONLY : JPOSPHY


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Climatology and geometry fields used for post-processing

! MOFPTR : Field pointers (fixed dimension) for climatology fields
! MFPVSO : internal codes of climatology fields 
! NFPVSO : number of climatology fields

! NRFPOS : total number of fields in buffer (climatology + geometry)

! MFPGMO : field pointer for output map factor
! MFPGNXO: field pointer for output X-component of compass
! MFPGNYO: field pointer for output Y-component of compass

INTEGER_M :: MOFPTR(JPOSPHY)

INTEGER_M, ALLOCATABLE :: MFPVSO(:)

INTEGER_M :: NFPVSO
INTEGER_M :: NRFPOS
INTEGER_M :: MFPGMO
INTEGER_M :: MFPGNXO
INTEGER_M :: MFPGNYO

!     ------------------------------------------------------------------
END MODULE YOMRFPDS
