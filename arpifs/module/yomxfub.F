      MODULE YOMXFUB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for instantaneous diagnostics

! NLENXFUB              : length of buffer
! XFUBUF(NLENXFUB)      : buffer
! NSTAXFUB(NDGSA:NDGEN) : start adresses for packets within buffer

      INTEGER NLENXFUB 

      REAL,ALLOCATABLE:: XFUBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAXFUB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMXFUB
