!     #############################
      MODULE MODI_READ_DEFAULT_TEB_n
!     #############################
INTERFACE
      SUBROUTINE READ_DEFAULT_TEB_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA
!
END SUBROUTINE READ_DEFAULT_TEB_n
!
END INTERFACE
END MODULE MODI_READ_DEFAULT_TEB_n
!
!     #######################################################
      SUBROUTINE READ_DEFAULT_TEB_n(HPROGRAM)
!     #######################################################
!
!!****  *READ_TEB_CONF* - routine to read the configuration for TEB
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
USE MODI_GET_LUOUT
USE MODI_GET_DEFAULT_NAM_n
!
USE MODN_TEB_n
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!
LOGICAL           :: GFOUND         ! Return code when searching namelist
INTEGER           :: ILUOUT         ! output listing logical unit
INTEGER           :: ILUDES         ! .des file logical unit
!-------------------------------------------------------------------------------
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
CALL GET_DEFAULT_NAM_n(HPROGRAM,'READ ',ILUDES)
!
IF (ILUDES==0) RETURN
!
!* reading of namelist
!  -------------------
!
CALL INIT_NAM_TEBn
CALL INIT_NAM_DIAG_SURFn
CALL INIT_NAM_DIAG_TEBn
CALL INIT_NAM_CH_TEBn
!
CALL POSNAM(ILUDES,'NAM_TEBN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_TEBn)
CALL POSNAM(ILUDES,'NAM_DIAG_SURFN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_DIAG_SURFn)
CALL POSNAM(ILUDES,'NAM_DIAG_TEBN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_DIAG_TEBn)
CALL POSNAM(ILUDES,'NAM_CH_TEBN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_CH_TEBn)
!
CALL UPDATE_NAM_TEBn
CALL UPDATE_NAM_DIAG_SURFn
CALL UPDATE_NAM_DIAG_TEBn
CALL UPDATE_NAM_CH_TEBn
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_DEFAULT_TEB_n
