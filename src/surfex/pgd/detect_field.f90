!      #####################
MODULE MODI_DETECT_FIELD
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!      #####################
!
INTERFACE
!
      SUBROUTINE DETECT_FIELD(HPROGRAM,PFIELD,OITSHERE)
!
CHARACTER (LEN=6),  INTENT(IN) :: HPROGRAM   ! program
!
REAL, DIMENSION(:,:), INTENT(IN)::PFIELD ! array containing the data field
!
LOGICAL    , INTENT(OUT)         :: OITSHERE  ! T --> PFIELD is non zero somewhere
!
END SUBROUTINE DETECT_FIELD
!
END INTERFACE
!
END MODULE MODI_DETECT_FIELD
!
!     ######spl
      SUBROUTINE DETECT_FIELD(HPROGRAM,PFIELD,OITSHERE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ################################################
!
!!****  *DETECT_FIELD* - generic routine to check is a field is non-zero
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
!!	S.Malardel       * Meteo France *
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
REAL, DIMENSION(:,:), INTENT(IN)::PFIELD ! array containing the data field
!
LOGICAL    , INTENT(OUT)         :: OITSHERE  ! T --> PFIELD is non zero somewhere
!
!
!*       0.2   declarations of local variables
!
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DETECT_FIELD',0,ZHOOK_HANDLE)
IF (HPROGRAM=='MESONH') THEN
!
  CALL DETECT_FIELD_MNH(HPROGRAM,SIZE(PFIELD,1),SIZE(PFIELD,2),PFIELD,OITSHERE)
!
ELSEIF (HPROGRAM=='OFFLIN' .OR. HPROGRAM=='ASCII ' .OR. HPROGRAM=='TEXTE ' .OR. HPROGRAM=='FA    ' .OR. HPROGRAM=='BINARY') THEN
!
  OITSHERE = .TRUE.
!
ELSEIF (HPROGRAM=='AROME ') THEN
!
  CALL DETECT_FIELD_ARO(HPROGRAM,SIZE(PFIELD,1),SIZE(PFIELD,2),PFIELD,OITSHERE)
!
ENDIF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DETECT_FIELD',1,ZHOOK_HANDLE)
END SUBROUTINE DETECT_FIELD
