      MODULE YOMTNH

      IMPLICIT NONE
      SAVE

!   -----------------------------------------------------------------

!*   Buffer for trajectory array at time t-dt (nonhydrostatic dynamics)

!    NLENNH95B                    : length of buffer for 3D fields
!    TRAJNH(0:NSTOP,NLENNH95B)    : buffer for 3D fields
!    NSTANH95B(NDGSA:NDGEN)       : start adresses for packets within 
!                                   buffer

      INTEGER NLENNH95B 

      REAL,ALLOCATABLE:: TRAJNH(:,:) 
      INTEGER,ALLOCATABLE:: NSTANH95B(:) 

!     containing pointers


!   ----------------------------------------------------------------
      END MODULE YOMTNH
