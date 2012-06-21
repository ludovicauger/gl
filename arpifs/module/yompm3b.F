      MODULE YOMPM3B

      IMPLICIT NONE
      SAVE

!     ----------------------------------------------------------------
      REAL,ALLOCATABLE:: RESU(:,:,:) 
      REAL,ALLOCATABLE:: RH(:) 
      REAL,ALLOCATABLE:: RPOUR(:,:,:) 
      REAL,ALLOCATABLE:: RPOZ(:,:,:) 
      REAL,ALLOCATABLE:: RNU(:,:,:) 
      REAL,ALLOCATABLE:: RNORM(:) 
      REAL,ALLOCATABLE:: VARI(:,:) 
      REAL,ALLOCATABLE:: QVALH(:) 
      REAL,ALLOCATABLE:: QVBH(:) 

      INTEGER,ALLOCATABLE:: NVERT(:) 
!     ----------------------------------------------------------------
!     ----------------------------------------------------------------
      END MODULE YOMPM3B
