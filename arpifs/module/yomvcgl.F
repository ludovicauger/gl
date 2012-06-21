      MODULE YOMVCGL

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*     Global arrays for intermediate results of the forecast error
!      calculation

      REAL,ALLOCATABLE:: VCGLPC(:,:) 
      REAL,ALLOCATABLE:: RCGLPC(:) 
      REAL,ALLOCATABLE:: VCGLWK(:,:) 
      REAL,ALLOCATABLE:: VCGLEV(:,:) 
      REAL,ALLOCATABLE:: RCGLEV(:) 

      INTEGER NVCGLPC 
      INTEGER NVCGLEV 


      END MODULE YOMVCGL
