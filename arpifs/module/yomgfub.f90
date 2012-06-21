      MODULE YOMGFUB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for cumulative diagnostics

! NLENGFUB              : length of buffer
! GFUBUF(NLENGFUB)      : buffer
! NSTAGFUB(NDGSA:NDGEN) : start adresses for packets within buffer

      INTEGER NLENGFUB 

      REAL,ALLOCATABLE:: GFUBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAGFUB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMGFUB
