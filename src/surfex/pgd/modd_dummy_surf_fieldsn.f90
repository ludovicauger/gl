!     ####################
      MODULE MODD_DUMMY_SURF_FIELDS_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ####################
!
!!****  *MODD_DUMMY_SURF_FIELDS* - declaration of dummy physiographic data arrays
!!
!!    PURPOSE
!!    -------
!       The purpose of this declarative module is to specify  the 
!     dummy physiographic data arrays.
!
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    03/2004                      
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE DUMMY_SURF_FIELDS_t
!
  INTEGER                                          :: NDUMMY_NBR
!                          ! number of dummy pgd fields chosen by user
  CHARACTER(LEN=3) , DIMENSION(:), POINTER         :: CDUMMY_AREA =>  NULL()
!                          ! areas where dummy pgd fields are defined
!                          ! 'ALL' : everywhere
!                          ! 'SEA' : where sea exists
!                          ! 'LAN' : where land exists
!                          ! 'WAT' : where inland water exists
!                          ! 'NAT' : where natural or agricultural areas exist
!                          ! 'TWN' : where town areas exist
!                          ! 'STR' : where streets are present
!                          ! 'BLD' : where buildings are present
!                          !
  CHARACTER(LEN=20), DIMENSION(:), POINTER         :: CDUMMY_NAME =>  NULL()
!                          ! name of the dummy pgd fields (for information)
  REAL,              DIMENSION(:,:), POINTER       :: XDUMMY_FIELDS
!                          ! dummy pgd fields themselves
!
!-------------------------------------------------------------------------------
!
END TYPE DUMMY_SURF_FIELDS_t

TYPE(DUMMY_SURF_FIELDS_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: DUMMY_SURF_FIELDS_MODEL
LOGICAL    , DIMENSION(JPMODELMAX),         SAVE :: DUMMY_SURF_FIELDS_FIRST_CALL = .TRUE.

INTEGER, POINTER :: NDUMMY_NBR=>NULL()
CHARACTER(LEN=3) , DIMENSION(:), POINTER :: CDUMMY_AREA=>NULL()
CHARACTER(LEN=20), DIMENSION(:), POINTER :: CDUMMY_NAME=>NULL()
REAL,              DIMENSION(:,:), POINTER   :: XDUMMY_FIELDS=>NULL()

CONTAINS

SUBROUTINE DUMMY_SURF_FIELDS_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_DUMMY_SURF_FIELDS_N:DUMMY_SURF_FIELDS_GOTO_MODEL',0,ZHOOK_HANDLE)
DUMMY_SURF_FIELDS_MODEL(KFROM)%XDUMMY_FIELDS=>XDUMMY_FIELDS
!
IF (DUMMY_SURF_FIELDS_FIRST_CALL(KTO)) THEN
ALLOCATE (DUMMY_SURF_FIELDS_MODEL(KTO)%CDUMMY_AREA(1000))
ALLOCATE (DUMMY_SURF_FIELDS_MODEL(KTO)%CDUMMY_NAME(1000))
DUMMY_SURF_FIELDS_FIRST_CALL(KTO) = .FALSE.
ENDIF
! Current model is set to model KTO
NDUMMY_NBR=>DUMMY_SURF_FIELDS_MODEL(KTO)%NDUMMY_NBR
CDUMMY_AREA=>DUMMY_SURF_FIELDS_MODEL(KTO)%CDUMMY_AREA
CDUMMY_NAME=>DUMMY_SURF_FIELDS_MODEL(KTO)%CDUMMY_NAME
XDUMMY_FIELDS=>DUMMY_SURF_FIELDS_MODEL(KTO)%XDUMMY_FIELDS

IF (LHOOK) CALL DR_HOOK('MODD_DUMMY_SURF_FIELDS_N:DUMMY_SURF_FIELDS_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE DUMMY_SURF_FIELDS_GOTO_MODEL

END MODULE MODD_DUMMY_SURF_FIELDS_n
