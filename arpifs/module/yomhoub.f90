      MODULE YOMHOUB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for Hough modes

! NLENHOUB                   : length of buffer
! HOUBUF(NLENHOUB)           : buffer
! NSTAHOUB(NVMODM*(NXMAX+1)) : start adresses for packets within buffer

      INTEGER NLENHOUB 

      REAL,ALLOCATABLE:: HOUBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAHOUB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMHOUB
