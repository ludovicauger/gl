      MODULE YOMGPUAB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for upper air gridpoint workfile

! NLENGUB               : length of buffer
! GPUABUF(NLENGUB)      : buffer
! NSTAGUB(NDGSA:NDGEN)  : start adresses for packets within buffer

      INTEGER NLENGUB 

      REAL,ALLOCATABLE:: GPUABUF(:) 
      INTEGER,ALLOCATABLE:: NSTAGUB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMGPUAB
