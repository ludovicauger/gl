      MODULE YOMGTCB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array corresponding to transmission coefficients. 

! NLENGTCB              : length of buffer
! GTCBUF(NLENGTCB)      : buffer
! NSTAGTCB(NDGSA:NDGEN) : start adresses for latitudes within buffer

      INTEGER NLENGTCB 

      REAL,ALLOCATABLE:: GTCBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAGTCB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMGTCB
