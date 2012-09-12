MODULE YOMRFPB

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for climatology & geometry fields in post processing geometry

! NLENRFPB : Core-zone buffer length
! NSTARFPB : Start adresses of NFPROMA-sized blocks in Core-zone buffer
! RFPBUF   : Core-zone buffer for

INTEGER(KIND=JPIM) :: NLENRFPB
INTEGER(KIND=JPIM), ALLOCATABLE :: NSTARFPB(:)
REAL(KIND=JPRB), ALLOCATABLE :: RFPBUF(:)

!     ------------------------------------------------------------------

END MODULE YOMRFPB
