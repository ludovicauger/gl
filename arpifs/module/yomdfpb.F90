MODULE YOMDFPB

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for horizontally post-processed main fields

! NLENHFPB : Core-zone buffer length
! NSTAHFPB : Start adresses of NFPROMA-sized blocks in Core-zone buffer
! HFPBUF   : Core-zone buffer for

INTEGER(KIND=JPIM) :: NLENHFPB
INTEGER(KIND=JPIM), ALLOCATABLE :: NSTAHFPB(:)
REAL(KIND=JPRB), ALLOCATABLE :: HFPBUF(:)

!     ------------------------------------------------------------------
END MODULE YOMDFPB
