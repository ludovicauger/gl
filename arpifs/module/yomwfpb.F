      MODULE YOMWFPB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer of working fields (indexes/weights) for horizontal post-processing

! NLENWFPBL             : length of buffer. (DM-LOCAL)
! WFPBUF(NLENWFPBL)     : buffer. (DM-LOCAL)
! NSTAWFPB              : start adresses for post-processed packets
!                         of points within buffer. (DM-LOCAL)

      INTEGER NLENWFPBL 

      REAL,ALLOCATABLE:: WFPBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAWFPB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMWFPB
