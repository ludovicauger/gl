      MODULE YOMPFPB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer of horizontally post-processed physical fields

! NLENPFPBL             : length of buffer (DM-LOCAL)
! GPFPBUF(NLENPFPBL)    : buffer (DM-LOCAL)
! NSTAPFPB              : start adresses for post-processed packets
!                         of points within buffer. (DM-LOCAL)

      INTEGER NLENPFPBL 

      REAL,ALLOCATABLE:: GPFPBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAPFPB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMPFPB
