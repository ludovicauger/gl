!-----------------------------------------------------------------
!     #############################
      MODULE MODI_DEFAULT_WRITE_SURF_ATM
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_WRITE_SURF_ATM(ONOWRITE_COVERS, ONOWRITE_CANOPY, ONOWRITE_TEXFILE)
!
!
LOGICAL,           INTENT(OUT) :: ONOWRITE_COVERS  ! flag to desactivate writing of covers fields
LOGICAL,           INTENT(OUT) :: ONOWRITE_CANOPY  ! flag to desactivate writing of canopy fields
LOGICAL,           INTENT(OUT) :: ONOWRITE_TEXFILE ! flag to desactivate writing of tex file
!
END SUBROUTINE DEFAULT_WRITE_SURF_ATM
!
END INTERFACE
END MODULE MODI_DEFAULT_WRITE_SURF_ATM
!
!     ########################################################################
      SUBROUTINE DEFAULT_WRITE_SURF_ATM(ONOWRITE_COVERS, ONOWRITE_CANOPY, ONOWRITE_TEXFILE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################################################################
!
!!****  *DEFAULT_WRITE_SURF_ATM* - routine to desactivate output writings
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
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
!!    AUTHOR
!!    ------
!!	P. Le Moigne   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2008 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
LOGICAL,           INTENT(OUT) :: ONOWRITE_COVERS  ! flag to desactivate writing of covers fields
LOGICAL,           INTENT(OUT) :: ONOWRITE_CANOPY  ! flag to desactivate writing of canopy fields
LOGICAL,           INTENT(OUT) :: ONOWRITE_TEXFILE ! flag to desactivate writing of tex file
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEFAULT_WRITE_SURF_ATM',0,ZHOOK_HANDLE)
ONOWRITE_COVERS  = .FALSE.
ONOWRITE_CANOPY  = .FALSE.
ONOWRITE_TEXFILE = .TRUE.
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DEFAULT_WRITE_SURF_ATM',1,ZHOOK_HANDLE)
END SUBROUTINE DEFAULT_WRITE_SURF_ATM
