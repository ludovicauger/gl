      MODULE YOMGP5B

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for physics array (trajectory)

! NLENGP5B              : length of buffer
! GP5BUF(NLENGP5B)      : buffer
! NSTAGP5B(NDGSA:NDGEN) : start adresses for packets within buffer

      INTEGER NLENGP5B 

      REAL,ALLOCATABLE:: GP5BUF(:) 
      INTEGER,ALLOCATABLE:: NSTAGP5B(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMGP5B
