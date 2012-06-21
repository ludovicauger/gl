      MODULE YEMSP

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*    Spectral arrays

! -   MEAN VALUES OF THE WIND COMPONENTS

      REAL,ALLOCATABLE:: SPA1(:,:) 
      REAL,ALLOCATABLE:: SPUB(:) 
      REAL,ALLOCATABLE:: SPVB(:) 

! -   TRAJECTORY

      REAL,ALLOCATABLE:: SP5A1(:,:) 
      REAL,ALLOCATABLE:: SP5UB(:) 
      REAL,ALLOCATABLE:: SP5VB(:) 

! -   STARTING POINT OF MINIMIZATION

      REAL,ALLOCATABLE:: SP7A1(:,:) 
      REAL,ALLOCATABLE:: SP7UB(:) 
      REAL,ALLOCATABLE:: SP7VB(:) 




! -   



!     ------------------------------------------------------------------
      END MODULE YEMSP
