      MODULE YOMFCEB

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*    Buffer for forecast error variances

! NLENFCEB              : length of buffer
! FCEBUF(NLENFCEB)      : buffer
! NSTAFCEB(NDGSA:NDGEN) : start adresses for packets within buffer
! NFCEBVO               : locates vorticity errors in buffer
! NFCEBZ                : locates geopotential errors in buffer
! NFCEBQ                : locates Q errors in buffer
! NFCEBTU               : locates unbalanced T errors in buffer
! NFCEBD                : locates divergence errors in buffer
! NFCEBSPU              : locates unbalanced surface pressure errors

      INTEGER NLENFCEB 
      INTEGER NFCEBVO 
      INTEGER NFCEBZ 
      INTEGER NFCEBQ 
      INTEGER NFCEBTU 
      INTEGER NFCEBD 
      INTEGER NFCEBSPU 

      REAL,ALLOCATABLE:: FCEBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAFCEB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMFCEB
