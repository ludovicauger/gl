      MODULE YOMDFPB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for fully-post-processed dynamic fields

! NLENDFPBL             : length of buffer. (DM-LOCAL)
! GDFPBUF(NLENDFPBL)    : buffer. (DM-LOCAL)
! NSTADFPB              : start adresses for post-processed packets
!                         of points within buffer. (DM-LOCAL)

      INTEGER NLENDFPBL 

      REAL,ALLOCATABLE:: GDFPBUF(:) 
      INTEGER,ALLOCATABLE:: NSTADFPB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMDFPB
