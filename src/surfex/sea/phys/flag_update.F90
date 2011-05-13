!-----------------------------------------------------------------
!     #############################
      MODULE MODI_FLAG_UPDATE
!     #############################
INTERFACE
      SUBROUTINE FLAG_UPDATE(ONOWRITE_COVERS,ONOWRITE_CANOPY,OPGD,OPROVAR_TO_DIAG,OSELECT)
!
!
LOGICAL, INTENT(IN) :: ONOWRITE_COVERS ! flag to (des)activate writing of covers fields
LOGICAL, INTENT(IN) :: ONOWRITE_CANOPY ! flag to (des)activate writing of canopy fields
LOGICAL, INTENT(IN) :: OPGD            ! flag to (des)activate writing of pgd field
LOGICAL, INTENT(IN) :: OPROVAR_TO_DIAG ! flag to (des)activate writing of diag of prognostic field
LOGICAL, INTENT(IN) :: OSELECT         ! flag to (des)activate control which fields are written
!
END SUBROUTINE FLAG_UPDATE
!
END INTERFACE
END MODULE MODI_FLAG_UPDATE
!
!     ############################################################
      SUBROUTINE FLAG_UPDATE(ONOWRITE_COVERS,ONOWRITE_CANOPY,OPGD,OPROVAR_TO_DIAG,OSELECT)
!     ############################################################
!
!!****  *FLAG_UPDATE* - routine to modify selection of output fields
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
!
!       B.Decharme  10/2009 flag to desactivate writing of pgd 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_WRITE_SURF_ATM, ONLY : LNOWRITE_COVERS, LNOWRITE_CANOPY
USE MODD_DIAG_SURF_ATM_n,ONLY : LPROVAR_TO_DIAG, LSELECT
USE MODD_DIAG_ISBA_n,    ONLY : LPGD
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
LOGICAL, INTENT(IN) :: ONOWRITE_COVERS ! flag to (des)activate writing of covers fields
LOGICAL, INTENT(IN) :: ONOWRITE_CANOPY ! flag to (des)activate writing of canopy fields
LOGICAL, INTENT(IN) :: OPGD            ! flag to (des)activate writing of pgd field
LOGICAL, INTENT(IN) :: OPROVAR_TO_DIAG ! flag to (des)activate writing of diag of prognostic field
LOGICAL, INTENT(IN) :: OSELECT         ! flag to (des)activate control which fields are written
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_FLAG_UPDATE:FLAG_UPDATE',0,ZHOOK_HANDLE)
LNOWRITE_COVERS = ONOWRITE_COVERS
LNOWRITE_CANOPY = ONOWRITE_CANOPY
LPGD            = OPGD
LPROVAR_TO_DIAG = OPROVAR_TO_DIAG
LSELECT         = OSELECT
IF (LHOOK) CALL DR_HOOK('MODI_FLAG_UPDATE:FLAG_UPDATE',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
!
END SUBROUTINE FLAG_UPDATE
