!     #############################
      MODULE MODI_READ_DEFAULT_DST_n
!     #############################
INTERFACE
      SUBROUTINE READ_DEFAULT_DST_n(HPROGRAM)
!
CHARACTER(LEN=6), INTENT(IN)  :: HPROGRAM ! program calling DST

!
END SUBROUTINE READ_DEFAULT_DST_n
!
END INTERFACE
END MODULE MODI_READ_DEFAULT_DST_n
!
!     #######################################################
      SUBROUTINE READ_DEFAULT_DST_n(HPROGRAM)
!     #######################################################
!
!!****  *READ_DST_CONF* - routine to read the configuration for DST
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
!!	A. Grini   *Meteo France*	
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
USE MODI_GET_LUOUT
USE MODI_GET_DEFAULT_NAM_n
!
USE MODN_DST
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6), INTENT(IN)  :: HPROGRAM ! program calling DST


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
!
CALL GET_DEFAULT_NAM_n(HPROGRAM,'READ ',ILUDES)
!
IF (ILUDES==0) RETURN
!
!* reading of new defaults in file
!  -------------------------------
!
CALL POSNAM(ILUDES,'NAM_SURF_DST',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_SURF_DST)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_DEFAULT_DST_n
