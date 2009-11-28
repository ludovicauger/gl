!     #############################
      MODULE MODI_CLOSE_FILE_LFI
!     #############################
INTERFACE
      SUBROUTINE CLOSE_FILE_LFI(HPROGRAM,KUNIT )
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(IN)  :: KUNIT    ! logical unit of file
!
END SUBROUTINE CLOSE_FILE_LFI
!
END INTERFACE
END MODULE MODI_CLOSE_FILE_LFI
!
!     #######################################################
      SUBROUTINE CLOSE_FILE_LFI(HPROGRAM,KUNIT )
!     #######################################################
!
!!****  *CLOSE_FILE_LFI* - closes files read by surface in MESOHN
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
INTEGER,           INTENT(IN)  :: KUNIT    ! logical unit of file
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!* closes the file
!  -------------------
!
CLOSE(KUNIT)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE CLOSE_FILE_LFI
