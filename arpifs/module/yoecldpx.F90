MODULE YOECLDPX

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     -----------------------------------------------------------------
!     ** YOECLDPX - XTRA CONTROL PARAMETERS FOR PROGNOSTIC CLOUD SCHEME
!     -----------------------------------------------------------------

! variance arrays
REAL(KIND=JPRB) :: ZRBETA(0:101)
REAL(KIND=JPRB) :: ZRBETAP1(0:101)
END MODULE YOECLDPX
