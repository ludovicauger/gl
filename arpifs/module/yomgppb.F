      MODULE YOMGPPB

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*    Buffer for physics array

! NLENGPPB              : length of buffer
! GPPBUF(NLENGPPB)      : buffer
! NSTAGPPB(NDGSA:NDGEN) : start adresses for packets within buffer

      INTEGER NLENGPPB 

      REAL,ALLOCATABLE:: GPPBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAGPPB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMGPPB
