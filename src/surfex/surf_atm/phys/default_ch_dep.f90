!     #############################
      MODULE MODI_DEFAULT_CH_DEP
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_CH_DEP(HCH_DRY_DEP)
!
!
CHARACTER(LEN=6),  INTENT(OUT) :: HCH_DRY_DEP  ! deposition scheme
!
END SUBROUTINE DEFAULT_CH_DEP
!
END INTERFACE
END MODULE MODI_DEFAULT_CH_DEP
!
!     ########################################################################
      SUBROUTINE DEFAULT_CH_DEP(HCH_DRY_DEP)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################################################################
!
!!****  *DEFAULT_CH_DEP* - routine to set default values for the configuration for CH_DEP scheme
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
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    08/2007 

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
CHARACTER(LEN=6),  INTENT(OUT) :: HCH_DRY_DEP  ! deposition scheme
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEFAULT_CH_DEP',0,ZHOOK_HANDLE)
HCH_DRY_DEP = "WES89 "
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DEFAULT_CH_DEP',1,ZHOOK_HANDLE)
END SUBROUTINE DEFAULT_CH_DEP
