MODULE YOMGFL5

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE
SAVE

!     -------------------------------------------------------------------------

!*    GFL gridpoint arrays for trajectory 
!     For the part of GFL that maps into spectral space see yomsp5.F90 (SP5GFL etc.)
!     All arrays have the layout(NPROMA,NFLEVG,"number of variables",NGPBLKS)

! GFL5       - trajectory GFL array
! GFL_DEPART - used in 3-D FGAT (LIDMODEL)

!     -------------------------------------------------------------------------

REAL(KIND=JPRB),POINTER :: GFL5       (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFL_DEPART (:,:,:,:) => NULL()

!     -------------------------------------------------------------------------

TYPE :: TYPE_YOMGFL5
PRIVATE
REAL(KIND=JPRB),POINTER :: GFL5       (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GFL_DEPART (:,:,:,:) => NULL()
END TYPE TYPE_YOMGFL5

!     -------------------------------------------------------------------------

CONTAINS

SUBROUTINE SET_YOMGFL5(T)

  IMPLICIT NONE
  TYPE(TYPE_YOMGFL5), INTENT(IN) :: T

  GFL5       => T%GFL5
  GFL_DEPART => T%GFL_DEPART

END SUBROUTINE SET_YOMGFL5

SUBROUTINE SAVE_YOMGFL5(T)

  IMPLICIT NONE
  TYPE(TYPE_YOMGFL5), INTENT(OUT) :: T

  T%GFL5       => GFL5
  T%GFL_DEPART => GFL_DEPART

END SUBROUTINE SAVE_YOMGFL5

END MODULE YOMGFL5
