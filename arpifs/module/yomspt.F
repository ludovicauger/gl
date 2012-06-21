      MODULE YOMSPT

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays (storage of the trajectory)

! -   STATE VARIABLES OF THE MODEL

!     REAL SPECTRAJ(NFLSUR*NSPEC2*NS3D,(NSTART-NITNMI):NSTOP,NTSPL)

      REAL,ALLOCATABLE:: SPECTRAJ(:,:,:) 


! -    OF THE POINTERS


!     ------------------------------------------------------------------
      END MODULE YOMSPT
