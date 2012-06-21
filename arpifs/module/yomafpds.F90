MODULE YOMAFPDS

USE PARKIND1  ,ONLY : JPIM     ,JPRB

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

INTEGER(KIND=JPIM) :: NAFPOS
INTEGER(KIND=JPIM) :: MFPUT2
INTEGER(KIND=JPIM) :: MFPVT2
INTEGER(KIND=JPIM) :: MFPTT2
INTEGER(KIND=JPIM) :: MFPGFLT2
INTEGER(KIND=JPIM) :: MFPWVE2
INTEGER(KIND=JPIM) :: MFPPDE2
INTEGER(KIND=JPIM) :: MFPSVT2
INTEGER(KIND=JPIM) :: MFPLPT2
INTEGER(KIND=JPIM) :: MFPFIS2
INTEGER(KIND=JPIM) :: MFPWWS2

!     ------------------------------------------------------------------
END MODULE YOMAFPDS
