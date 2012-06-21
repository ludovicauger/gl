      MODULE YOMRFPB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer of auxilary fields (geometry,climatology) for horizontal pp

! NLENRFPBL             : length of buffer. (DM-LOCAL)
! RFPBUF(NLENRFPBL)     : buffer. (DM-LOCAL)
! NSTARFPB              : start adresses for post-processed packets
!                         of points within buffer. (DM-LOCAL)

      INTEGER NLENRFPBL 

      REAL,ALLOCATABLE:: RFPBUF(:) 
      INTEGER,ALLOCATABLE:: NSTARFPB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMRFPB
