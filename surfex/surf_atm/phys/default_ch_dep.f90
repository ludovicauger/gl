!     #############################
      MODULE MODI_DEFAULT_CH_DEP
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
HCH_DRY_DEP = "WES89 "
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE DEFAULT_CH_DEP
