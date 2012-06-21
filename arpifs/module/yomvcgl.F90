MODULE YOMVCGL

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE CONTROL_VECTORS , ONLY : control_vector

IMPLICIT NONE
SAVE

!     ------------------------------------------------------------------

!*     Global arrays for intermediate results of the forecast error calculation
!      or used in the CONGRAD minimization (preconditioner).

! YVCGLPC: eigenvectors (from an earlier minimization)
!          that are used to construct the preconditioner.
! RCGLPC : eigenvalues (from an earlier minimization)
!          that are used to construct the preconditioner.
! NVCGLPC: the number of eigenpairs used to form the preconditioner.
! YVCGLEV: eigenvectors for the current minimization.
! RCGLEV : eigenvalues for the current minimization.
! NVCGLEV: the number of eigenpairs for the current minimization.

#ifdef RS6K
! xlf90 bug
TYPE(control_vector), ALLOCATABLE, DIMENSION(:), SAVE :: YVCGLPC
TYPE(control_vector), ALLOCATABLE, DIMENSION(:), SAVE :: YVCGLEV
#else
TYPE(control_vector), ALLOCATABLE, DIMENSION(:) :: YVCGLPC
TYPE(control_vector), ALLOCATABLE, DIMENSION(:) :: YVCGLEV
#endif
REAL(KIND=JPRB), ALLOCATABLE :: RCGLPC(:)
INTEGER(KIND=JPIM) :: NVCGLPC
REAL(KIND=JPRB), ALLOCATABLE :: RCGLEV(:)
INTEGER(KIND=JPIM) :: NVCGLEV

!     ------------------------------------------------------------------

END MODULE YOMVCGL
