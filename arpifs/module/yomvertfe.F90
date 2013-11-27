MODULE YOMVERTFE

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

! -----------------------------------------------------------------------------

! * Matricial operators related to vertical discretisation in finite elements
!   (to compute integrals or derivatives):
! RINTE    : matricial operator for vertical integrations in the
!            finite element vertical discretisation.
! RINTBF11 : alternate matricial operator "KINT" for vertical integrations,
!            operating on full levels, with given top and bottom BC.
!            input boundary conditions: (dX/deta)_0=0, (dX/deta)_{L+1}=0
!            output boundary conditions: KX_{0}=0
! RDERI    : matricial operator for vertical first-order derivatives in the
!            finite element vertical discretisation.
!            Does not take account of top and bottom boundary conditions.
! RDERB    : version of RDERI taking account of top and bottom boundary conds.
! RDDERI   : matricial operator for vertical second-order derivatives in the
!            finite element vertical discretisation (NH model only).
! RDERBH00 : matricial operator for vertical derivatives: on half levels.
!            input boundary conditions: X_0=0, X_L+1=X_L
!            output boundary conditions: none
! RDERBF00 : matricial operator for vertical derivatives: on full levels.
!            input boundary conditions: X_0=0, X_L+1=X_L
!            output boundary conditions: none
! RDERBF01 : matricial operator for vertical derivatives: on full levels.
!            input boundary conditions: X_0=0, (dX/deta)_{L+1}=0
!            output boundary conditions: DX_{L+1}=0
! RDDERBF01: matricial operator for 2nd order vertical derivatives: on full levels.
!            input boundary conditions: X_0=0, (dX/deta)_{L+1}=0
!            output boundary conditions: DDX_{L+1}=0

REAL(KIND=JPRB),ALLOCATABLE :: RINTE(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RINTBF11 (:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RDERI(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RDERB(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RDDERI(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RDERBH00 (:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RDERBF00 (:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RDERBF01 (:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RDDERBF01(:,:)

! -----------------------------------------------------------------------------

END MODULE YOMVERTFE
