MODULE YOMGFL

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE
SAVE

!     -------------------------------------------------------------------------

!*    GFL gridpoint arrays 
!     For the part of GFL that maps into spectral space see yomsp.F90 (SPGFL etc.)
!     All arrays have the layout(NPROMA,NFLEVG,"number of variables",NGPBLKS)

! GFL        - main GFL array holding t0 and t1 GFL variables
! GFLT1      - GFL array for t+dt quantities
! GFLSLP     - GFL array for use in semi-lagrangian physics
! GFL5       - trajectory GFL array
! GFL_DEPART - used in 3-D FGAT (LIDMODEL)
! GFLPT      - physics tendency GFL array
! GFLPC      - predictor/corrector auxiliary arrays (3TL)

!     -------------------------------------------------------------------------

REAL(KIND=JPRB),POINTER :: GFL        (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFLT1      (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFLSLP     (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFL5       (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFL_DEPART (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFLPT      (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFLPC      (:,:,:,:) => NULL()
REAL(KIND=JPRB),ALLOCATABLE :: GFL_MSG    (:,:,:)

!     -------------------------------------------------------------------------

TYPE :: TYPE_YOMGFL
PRIVATE
REAL(KIND=JPRB),POINTER :: GFL        (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFLT1      (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFLSLP     (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFL5       (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFL_DEPART (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFLPT      (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFLPC      (:,:,:,:) => NULL()
END TYPE TYPE_YOMGFL

!     -------------------------------------------------------------------------

CONTAINS

SUBROUTINE SET_YOMGFL(T)

  IMPLICIT NONE
  TYPE(TYPE_YOMGFL), INTENT(IN) :: T

  GFL        => T%GFL
  GFLT1      => T%GFLT1
  GFLSLP     => T%GFLSLP
  GFL5       => T%GFL5
  GFL_DEPART => T%GFL_DEPART
  GFLPT      => T%GFLPT
  GFLPC      => T%GFLPC

END SUBROUTINE SET_YOMGFL

SUBROUTINE SAVE_YOMGFL(T)

  IMPLICIT NONE
  TYPE(TYPE_YOMGFL), INTENT(OUT) :: T

  T%GFL        => GFL        
  T%GFLT1      => GFLT1
  T%GFLSLP     => GFLSLP
  T%GFL5       => GFL5
  T%GFL_DEPART => GFL_DEPART
  T%GFLPT      => GFLPT
  T%GFLPC      => GFLPC

END SUBROUTINE SAVE_YOMGFL

SUBROUTINE ASSIGN_SCAL_YOMGFL(T,Z)
 
  IMPLICIT NONE
  TYPE(TYPE_YOMGFL), INTENT(INOUT) :: T
  REAL(KIND=JPRB),   INTENT(IN)    :: Z

  T%GFL        = Z
  T%GFLT1      = Z
  T%GFLSLP     = Z
  T%GFL5       = Z
  T%GFL_DEPART = Z
  T%GFLPT      = Z
  T%GFLPC      = Z

END SUBROUTINE ASSIGN_SCAL_YOMGFL

END MODULE YOMGFL
