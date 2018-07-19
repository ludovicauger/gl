!     ################################
MODULE MODI_DETECT_FIELD_ARO
!     ################################
INTERFACE
SUBROUTINE DETECT_FIELD_ARO(HPROGRAM,KI,KJ,PFIELD,OITSHERE)

CHARACTER (LEN=6),  INTENT(IN) :: HPROGRAM   ! program
!
INTEGER,             INTENT(IN) :: KI         ! 1st size of array
INTEGER,             INTENT(IN) :: KJ         ! 2nd size of array
REAL, DIMENSION(KI,KJ), INTENT(IN)::PFIELD ! array containing the data field
!
LOGICAL    , INTENT(OUT)         :: OITSHERE  ! T --> PFIELD is non zero somewhere

END SUBROUTINE DETECT_FIELD_ARO
END INTERFACE
END MODULE MODI_DETECT_FIELD_ARO

!     #############################################################
SUBROUTINE DETECT_FIELD_ARO(HPROGRAM,KI,KJ,PFIELD,OITSHERE)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ################################################
!
!!****  *DETECT_FIELD_ARO* - routine to check if a field is non-zero
!!        (MESONH files) for monoproc case and in AROME universe
!!
!!    PURPOSE
!!    -------
!
!
!!**  METHOD
!!    ------
!!
!!
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!
!!    AUTHOR
!!    ------
!!      S.Malardel       * Meteo France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original      02/2003
!-----------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!
!
!
IMPLICIT NONE
!
!*       0.1   declarations of arguments
!
CHARACTER (LEN=6),  INTENT(IN) :: HPROGRAM   ! program
!
INTEGER,             INTENT(IN) :: KI         ! 1st size of array
INTEGER,             INTENT(IN) :: KJ         ! 2nd size of array
REAL, DIMENSION(KI,KJ), INTENT(IN)::PFIELD ! array containing the data field
!
LOGICAL    , INTENT(OUT)         :: OITSHERE  ! T --> PFIELD is non zero somewhere
!
!
!
!*       0.2   declarations of local variables
!
!
!-------------------------------------------------------------------------------
!
!!!!! attention, cette routine ne peut marcher qu'en mono proc  !!!!!
!!!!  et justement, on met en attendant toujours TRUE   !

!       OITSHERE = MAXVAL(PFIELD(:,:))>0.

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DETECT_FIELD_ARO',0,ZHOOK_HANDLE)
OITSHERE = .TRUE.
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DETECT_FIELD_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE DETECT_FIELD_ARO
