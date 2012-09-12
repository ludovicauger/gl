MODULE YOMPFPB

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for horizontally post-processed auxilary surface fields

! NLENGFPB : Core-zone buffer length
! NSTAGFPB : Start adresses of NFPROMA-sized blocks in Core-zone buffer
! GFPBUF   : Core-zone buffer for

INTEGER(KIND=JPIM) :: NLENGFPB
INTEGER(KIND=JPIM), ALLOCATABLE :: NSTAGFPB(:)
REAL(KIND=JPRB), ALLOCATABLE :: GFPBUF(:)

!     ------------------------------------------------------------------
END MODULE YOMPFPB
