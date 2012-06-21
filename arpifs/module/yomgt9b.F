      MODULE YOMGT9B

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array time t-dt

! NLENGT9B              : length of buffer
! GT9BUF(NLENGT9B)      : buffer
! NSTAGT9B(NDGSA:NDGEN) : start adresses for packets within buffer

      INTEGER NLENGT9B 

      REAL,ALLOCATABLE:: GT9BUF(:) 
      INTEGER,ALLOCATABLE:: NSTAGT9B(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMGT9B
