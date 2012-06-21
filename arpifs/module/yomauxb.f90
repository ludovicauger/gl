      MODULE YOMAUXB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for unfited post-processed fields

! NLENAUXB              : length of buffer
! GAUXBUF(NLENAUXB)     : buffer
! NSTAAUXB(NDGSA:NDGEN) : start adresses for packets within buffer

      INTEGER NLENAUXB 

      REAL,ALLOCATABLE:: GAUXBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAAUXB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMAUXB
