MODULE YOMAFPDS

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! ABSOLUTE POINTERS OF THE PRIMITIVE MODEL DYNAMIC FIELDS WHICH HAVE BEEN 
! HORIZONTALLY INTERPOLATED

! NAFPOS : total number of fields in buffer

! MFPUT2 : field pointer for zonal component of wind
! MFPVT2 : field pointer for meridional component of wind
! MFPTT2 : field pointer for temperature
! MFPGFLT2 : field pointer for unified_treatment grid-point fields
! MFPWVE2: field pointer for true vertical velocity ON UPPER HALF LEVELS
! MFPPDE2: field pointer for n.-h. pressure departure
! MFPSVT2: field pointer for passive scalar variables
! MFPLPT2: field pointer for Ln of surface pressure
! MFPFIS2: field pointer for surface geopotential
! MFPWWS2: field pointer for surface true vertical velocity

INTEGER_M :: NAFPOS
INTEGER_M :: MFPUT2
INTEGER_M :: MFPVT2
INTEGER_M :: MFPTT2
INTEGER_M :: MFPGFLT2
INTEGER_M :: MFPWVE2
INTEGER_M :: MFPPDE2
INTEGER_M :: MFPSVT2
INTEGER_M :: MFPLPT2
INTEGER_M :: MFPFIS2
INTEGER_M :: MFPWWS2

!     ------------------------------------------------------------------
END MODULE YOMAFPDS
