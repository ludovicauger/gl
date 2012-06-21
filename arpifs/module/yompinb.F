      MODULE YOMPINB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array time t-dt

! RPINBUF(NLENPINB)    : buffer
! NSTAPINB(5+2*NVMODM) : start adresses for packets within buffer

      REAL,ALLOCATABLE:: RPINBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAPINB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMPINB
