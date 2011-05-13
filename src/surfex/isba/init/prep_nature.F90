!   ############################
    MODULE MODI_PREP_NATURE
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ############################
!
INTERFACE
!
SUBROUTINE PREP_NATURE(HPROGRAM,HATMFILE,HATMFILETYPE)
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
END SUBROUTINE PREP_NATURE
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_NATURE
!     #################################################################################
SUBROUTINE PREP_NATURE(HPROGRAM,HATMFILE,HATMFILETYPE)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################################
!
!!****  *PREP_NATURE* - chooses type of scheme to prepare for nature
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!------------------------------------------------------------------
!
!
USE MODD_SURF_ATM_n,     ONLY : CNATURE
!
USE MODI_PREP_ISBA
!
!USE MODI_PREP_ISBA
!
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
!
!*      0.2    declarations of local variables
!
!-------------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_NATURE',0,ZHOOK_HANDLE)
IF (CNATURE=='ISBA  ' .OR. CNATURE=='TSZ0  ' ) THEN
  CALL PREP_ISBA(HPROGRAM,HATMFILE,HATMFILETYPE)
END IF
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREP_NATURE',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_NATURE


