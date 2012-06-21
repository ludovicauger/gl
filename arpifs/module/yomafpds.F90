MODULE YOMAFPDS




#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     ABSOLUTE POINTERS OF THE BASIC FIELDS WHICH HAVE BEEN
!        HORIZONTALLY THEN VERTICALLY POST-PROCESSED

! NAFPOS : number of fields
! NFPALEV: maximum number of fields

! MFPUPT2: field pointer for upper air pressure
! MFPAPT2: field pointer for cloud fraction
! MFPUT2 : field pointer for zonal component of wind
! MFPVT2 : field pointer for meridional component of wind
! MFPTT2 : field pointer for temperature
! MFPQT2 : field pointer for specific humidity
! MFPO3T2: field pointer for ozone mixing ratio
! MFPWT2 : field pointer for liquid water
! MFPST2 : field pointer for ice
! MFPWVE2: field pointer for true vertical velocity w
! MFPPDE2: field pointer for n.-h. pressure departure
! MFPVDI2: field pointer for vertical divergence 
! MFPSVT2: field pointer for passive scalar variables
! MFPSPT2: field pointer for surface pressure
! MFPFI2 : field pointer for geopotential

INTEGER_M :: NFPALEV
INTEGER_M :: NAFPOS
INTEGER_M :: MFPUT2
INTEGER_M :: MFPVT2
INTEGER_M :: MFPTT2
INTEGER_M :: MFPQT2
INTEGER_M :: MFPO3T2
INTEGER_M :: MFPWT2
INTEGER_M :: MFPST2
INTEGER_M :: MFPSVT2
INTEGER_M :: MFPSPT2
INTEGER_M :: MFPAPT2
INTEGER_M :: MFPUPT2
INTEGER_M :: MFPPDE2
INTEGER_M :: MFPVDI2
INTEGER_M :: MFPWVE2
INTEGER_M :: MFPFI2

!     ------------------------------------------------------------------
END MODULE YOMAFPDS
