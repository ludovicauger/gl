!     #######################
      MODULE MODI_GET_JCOVER_n
!     #######################
INTERFACE
      SUBROUTINE GET_JCOVER_n(HPROGRAM,KCOVER)
!
CHARACTER(LEN=6),     INTENT(IN)   :: HPROGRAM
INTEGER,              INTENT(OUT)  :: KCOVER  ! number of cover types
!
END SUBROUTINE GET_JCOVER_n
!
END INTERFACE
END MODULE MODI_GET_JCOVER_n
!
!     ########################################
      SUBROUTINE GET_JCOVER_n(HPROGRAM,KCOVER)
!     ########################################
!
!!****  *GET_JCOVER_n* - routine to get some surface fields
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
!!      Original    01/2004
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODI_GET_LUOUT
!
USE MODD_DATA_COVER_PAR, ONLY : JPCOVER
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),     INTENT(IN)   :: HPROGRAM
INTEGER,              INTENT(OUT)  :: KCOVER  ! number of cover types
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: ILUOUT
!
!-------------------------------------------------------------------------------
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!-------------------------------------------------------------------------------
!
KCOVER = JPCOVER
!
!==============================================================================
!
END SUBROUTINE GET_JCOVER_n
