MODULE YOMVERTFE

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

! -----------------------------------------------------------------------------

! * Matricial operators related to vertical discretisation in finite elements
!   (to compute integrals or derivatives):
! RINTE   : matricial operator for vertical integrations in the
!           finite element vertical discretisation.
! RDERI   : matricial operator for vertical first-order derivatives in the
!           finite element vertical discretisation.
!           Does not take account of top and bottom boundary conditions.
! RDERB   : version of RDERI taking account of top and bottom boundary conds.
! RDDERI  : matricial operator for vertical second-order derivatives in the
!           finite element vertical discretisation (NH model only).

REAL(KIND=JPRB),ALLOCATABLE :: RINTE(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RDERI(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RDERB(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RDDERI(:,:)

! -----------------------------------------------------------------------------

END MODULE YOMVERTFE
