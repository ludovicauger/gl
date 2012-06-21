MODULE YOMAFPB

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer of basic fields resulting from APACHE in Full-POS

! NLENAFPBL             : length of buffer. (DM-LOCAL)
! AFPBUF(NLENAFPBL)     : buffer. (DM-LOCAL)
! NSTAAFPB              : start adresses for post-processed packets of 
!                         points within buffer. (DM-LOCAL)

INTEGER(KIND=JPIM) :: NLENAFPBL

REAL(KIND=JPRB),ALLOCATABLE:: AFPBUF(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NSTAAFPB(:)

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMAFPB
