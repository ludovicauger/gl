!     #############################
      MODULE MODI_CLOSE_NAMELIST_ASC
!     #############################
INTERFACE
      SUBROUTINE CLOSE_NAMELIST_ASC(HPROGRAM,KLUNAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(IN)  :: KLUNAM   ! logical unit of namelist
!
END SUBROUTINE CLOSE_NAMELIST_ASC
!
END INTERFACE
END MODULE MODI_CLOSE_NAMELIST_ASC
!
!     #######################################################
      SUBROUTINE CLOSE_NAMELIST_ASC(HPROGRAM,KLUNAM)
!     #######################################################
!
!!****  *CLOSE_NAMELIST_ASC* - closes namelists read by surface in MESOHN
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
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(IN)  :: KLUNAM   ! logical unit of namelist
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!* closes the namelist
!  -------------------
!
CLOSE(KLUNAM)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE CLOSE_NAMELIST_ASC
