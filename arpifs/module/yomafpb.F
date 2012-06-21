      MODULE YOMAFPB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer of basic fields resulting from APACHE in Full-POS

! NLENAFPBL             : length of buffer. (DM-LOCAL)
! AFPBUF(NLENAFPBL)     : buffer. (DM-LOCAL)
! NSTAAFPB              : start adresses for post-processed packets of 
!                         points within buffer. (DM-LOCAL)

      INTEGER NLENAFPBL 

      REAL,ALLOCATABLE:: AFPBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAAFPB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMAFPB
