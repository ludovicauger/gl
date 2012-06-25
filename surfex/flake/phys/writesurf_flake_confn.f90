!     #############################
      MODULE MODI_WRITESURF_FLAKE_CONF_n
!     #############################
INTERFACE
      SUBROUTINE WRITESURF_FLAKE_CONF_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN) :: HPROGRAM ! program calling FLAKE
!
END SUBROUTINE WRITESURF_FLAKE_CONF_n
!
END INTERFACE
END MODULE MODI_WRITESURF_FLAKE_CONF_n
!
!     ######################################################
      SUBROUTINE WRITESURF_FLAKE_CONF_n(HPROGRAM)
!     ######################################################
!
!!****  *WRITESURF_FLAKE_CONF* - routine to read the configuration for FLAKE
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
USE MODN_FLAKE_n
!
USE MODI_GET_DEFAULT_NAM_n
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN) :: HPROGRAM ! program calling FLAKE

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: ILUDES
!
!-------------------------------------------------------------------------------
!NAMELIST/NAM_DIAG_FLAKEn/LWATER_PROFILE,XZW_PROFILE
!
CALL GET_DEFAULT_NAM_n(HPROGRAM,'WRITE',ILUDES)
!
IF (ILUDES==0) RETURN
!
!-------------------------------------------------------------------------------
!
CALL INIT_NAM_CH_WATFLUXn
!
WRITE(UNIT=ILUDES,NML=NAM_CH_WATFLUXn)
!
!-------------------------------------------------------------------------------
!
CALL INIT_NAM_DIAG_FLAKEn
!
WRITE(UNIT=ILUDES,NML=NAM_DIAG_FLAKEn)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITESURF_FLAKE_CONF_n
