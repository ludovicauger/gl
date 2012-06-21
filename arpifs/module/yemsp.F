      MODULE YEMSP

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays

! -   MEAN VALUES OF THE WIND COMPONENTS

      REAL,ALLOCATABLE,TARGET :: SPA1(:,:) 

! -   TRAJECTORY

      REAL,ALLOCATABLE,TARGET :: SP5A1(:,:) 

! -   STARTING POINT OF MINIMIZATION

      REAL,ALLOCATABLE,TARGET :: SP7A1(:,:) 

! -   Splitting of the array SPA1,SP5A1,SP7A1

      REAL,POINTER:: SPUB(:) 
      REAL,POINTER:: SPVB(:) 
      REAL,POINTER:: SP5UB(:) 
      REAL,POINTER:: SP5VB(:) 
      REAL,POINTER:: SP7UB(:) 
      REAL,POINTER:: SP7VB(:) 

!     ------------------------------------------------------------------
      END MODULE YEMSP
