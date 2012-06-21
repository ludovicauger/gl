      MODULE YEMGNHB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for gridpoint workfile needed in non hydrostatic dynamics

! NLENGNB  : length of buffer
! GPNHBUF  : buffer
! NSTAGNB  : start adresses for packets within buffer

      INTEGER NLENGNB 

      REAL,ALLOCATABLE:: GPNHBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAGNB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YEMGNHB
