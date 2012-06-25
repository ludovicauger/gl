!     #############################
      MODULE MODI_READ_IDEAL_FLUX_CONF
!     #############################
INTERFACE
      SUBROUTINE READ_IDEAL_FLUX_CONF(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling GROUND
!
END SUBROUTINE READ_IDEAL_FLUX_CONF
!
END INTERFACE
END MODULE MODI_READ_IDEAL_FLUX_CONF
!
!     #######################################################
      SUBROUTINE READ_IDEAL_FLUX_CONF(HPROGRAM)
!     #######################################################
!
!!****  *READ_IDEAL_FLUX_CONF* - routine to read the configuration for ideal flux option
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
!!      Original    01/2003 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODE_POS_SURF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling GROUND
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_IDEAL_FLUX_CONF
