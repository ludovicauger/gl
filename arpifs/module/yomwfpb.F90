MODULE YOMWFPB

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer of working fields (indexes/weights) for horizontal post-processing

! NLENWFPBL             : length of buffer. (DM-LOCAL)
! WFPBUF(NLENWFPBL)     : buffer. (DM-LOCAL)
! NSTAWFPB              : start adresses for post-processed packets
!                         of points within buffer. (DM-LOCAL)

INTEGER(KIND=JPIM) :: NLENWFPBL

REAL(KIND=JPRB),ALLOCATABLE:: WFPBUF(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NSTAWFPB(:)

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMWFPB
