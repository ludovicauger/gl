      MODULE YOMTPHY

      IMPLICIT NONE
      SAVE

!   -----------------------------------------------------------------

!*   Buffer for trajectory array at time t-dt

!    NLENGT95B                    : length of buffer for 3D fields
!    NLENGTS5B                    : length of buffer for surface fields
!    TRAJPHYS(0:NSTOP,NLENGT95B)  : buffer for 3D fields
!    TRAJPHSF(0:NSTOP+1,NLENGTS5B): buffer for surface fields
!    NSTAGT95B(NDGSA:NDGEN)       : start adresses for packets within buffer
!                                   for 3D fields
!    NSTAGTS5B(NDGSA:NDGEN)       : start adresses for packets within buffer
!                                   for surface fields

      INTEGER NLENGT95B 
      INTEGER NLENGTS5B 

      REAL,ALLOCATABLE:: TRAJPHYS(:,:) 
      INTEGER,ALLOCATABLE:: NSTAGT95B(:) 
      REAL,ALLOCATABLE:: TRAJPHSF(:,:) 
      INTEGER,ALLOCATABLE:: NSTAGTS5B(:) 

!     containing pointers


!   ----------------------------------------------------------------
      END MODULE YOMTPHY
