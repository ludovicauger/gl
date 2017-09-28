MODULE YOMRFPDS

USE PARKIND1  ,ONLY : JPIM

USE PARFPOS, ONLY : JPOSPHY

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Climatology and geometry fields used for post-processing

! NFPMONTHLY : 0 => constant values ; 1 => monthly values
! MOFPTR : Field pointers (fixed dimension) for climatology fields
! MFPVSO : internal codes of climatology fields 
! NFPVSO : number of climatology fields

INTEGER(KIND=JPIM) :: NFPMONTHLY
INTEGER(KIND=JPIM) :: MOFPTR(JPOSPHY) = 0_JPIM

INTEGER(KIND=JPIM), ALLOCATABLE :: MFPVSO(:)

INTEGER(KIND=JPIM) :: NFPVSO

!     ------------------------------------------------------------------
END MODULE YOMRFPDS
