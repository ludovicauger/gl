      MODULE YOMSKF

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*     Global arrays and variables for the Simplified Kalman Filter

!         LSKF     = .true. => Invoke simplified Kalman filter
!         LWRISKF  = .true. => write SKF vector (from sv calculation)
!         LTWSKFY  = internal flag to make wrmlppg write a 'y' vector
!         LTWSKFZ  = internal flag to make wrmlppg write a 'z' vector
!         NSKFVECS = number of vectors defining the unstable subspace
!         NWRISKF  = timestep at which to write the SKF vector
!         MSKFVEC  = internal counter to tell wrmlppg what to write
!         SKFPRJ   = orthonormal vectors spanning the unstable subspace
!         SKFMAT   = inverse background error matrix for the subspace

!     ------------------------------------------------------------------

      LOGICAL LSKF 
      LOGICAL LWRISKF 
      INTEGER NSKFVECS 
      INTEGER NWRISKF 
      INTEGER MSKFVEC 
      REAL,ALLOCATABLE:: SKFPRJ(:,:) 
      REAL,ALLOCATABLE:: SKFMAT(:) 

      LOGICAL LTWSKFY 
      LOGICAL LTWSKFZ 
      END MODULE YOMSKF
