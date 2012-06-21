      MODULE YOMVCGL


!     ------------------------------------------------------------------

!*     Global arrays for intermediate results of the forecast error
!      calculation

      USE YOM_DISTRIBUTED_VECTORS , ONLY : distributed_vector

      IMPLICIT NONE
      SAVE

      TYPE (distributed_vector), ALLOCATABLE, DIMENSION(:) ::
     +   VCGLPC, VCGLWK, VCGLEV

      REAL,ALLOCATABLE:: RCGLPC(:) 
      REAL,ALLOCATABLE:: RCGLEV(:) 

      INTEGER NVCGLPC 
      INTEGER NVCGLEV 


      END MODULE YOMVCGL
