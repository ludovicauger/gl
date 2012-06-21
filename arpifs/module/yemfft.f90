      MODULE YEMFFT

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Constant arrays needed by meridional FFT

      REAL,ALLOCATABLE:: TRIGSE(:) 
      INTEGER,ALLOCATABLE:: NFAXE(:) 
      REAL,ALLOCATABLE:: TRIGSG(:,:) 
      INTEGER,ALLOCATABLE:: NFAXG(:,:) 



!     POINTER STATEMENTS
!AB   POINTER (MTRIGSE,TRIGSE) , (MFAXE,NFAXE)
!     ------------------------------------------------------------------
      END MODULE YEMFFT
