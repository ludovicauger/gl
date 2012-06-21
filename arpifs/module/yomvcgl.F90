MODULE YOMVCGL

!     ------------------------------------------------------------------

!*     Global arrays for intermediate results of the forecast error
!      calculation

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE CONTROL_VECTORS , ONLY : control_vector

IMPLICIT NONE
SAVE

TYPE(control_vector), ALLOCATABLE, DIMENSION(:), SAVE :: YVCGLPC, YVCGLEV

REAL(KIND=JPRB), ALLOCATABLE :: RCGLPC(:)
REAL(KIND=JPRB), ALLOCATABLE :: RCGLEV(:)

INTEGER(KIND=JPIM) :: NVCGLPC
INTEGER(KIND=JPIM) :: NVCGLEV

END MODULE YOMVCGL
