      MODULE YOMGT5B

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array for trajectory

! NLENGT5B              : length of buffer
! GT5BUF(NLENGT5B)      : buffer
! NSTAGT5B(NDGSA:NDGEN) : start adresses for latitudes within buffer

      INTEGER NLENGT5B 

      REAL,ALLOCATABLE:: GT5BUF(:) 
      INTEGER,ALLOCATABLE:: NSTAGT5B(:) 

! NGPSTROW              : grid-point start row
! NGPENDROW             : grid-point end row
! GPTRAJ                : grid point trajectory

      INTEGER NGPSTROW
      INTEGER NGPENDROW

      REAL,ALLOCATABLE:: GPTRAJ(:,:,:,:)

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMGT5B
