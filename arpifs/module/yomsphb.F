      MODULE YOMSPHB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for Hough modes

! NLENSPHB                   : length of buffer
! SPHBUF(NLENSPHB)           : buffer
! NSTASPHB(NVMODM*(NXMAX+1)) : start adresses for packets within buffer

      INTEGER NLENSPHB 

      REAL,ALLOCATABLE:: SPHBUF(:) 
      INTEGER,ALLOCATABLE:: NSTASPHB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMSPHB
