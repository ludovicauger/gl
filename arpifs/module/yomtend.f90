      MODULE YOMTEND

      IMPLICIT NONE
      SAVE

!     ----------------------------------------------------------------

!*    Diabatic tendencies in grid point space (Distributed memory)

!    GTENDU     : Accumulated grid point tendencies for wind U
!    GTENDV     : Accumulated grid point tendencies for wind V
!    GTENDT     : Accumulated grid point tendencies for temperature T
!    GTNDPS     : Accumulated grid point tendencies for pressure PS
!    NTNDPNT    : Pointer to start of the NPROMA grid points being
!                 updated among the NGPTOT grid points on the processor.

      REAL,ALLOCATABLE:: GTENDU(:,:) 
      REAL,ALLOCATABLE:: GTENDV(:,:) 
      REAL,ALLOCATABLE:: GTENDT(:,:) 
      REAL,ALLOCATABLE:: GTNDPS(:) 

      INTEGER NTNDPNT 
      END MODULE YOMTEND
