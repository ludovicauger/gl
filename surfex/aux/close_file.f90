!     #########################
      MODULE MODI_CLOSE_FILE
!     #########################
INTERFACE
      SUBROUTINE CLOSE_FILE(HPROGRAM,KUNIT)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(IN)  :: KUNIT    ! logical unit of file
!
END SUBROUTINE CLOSE_FILE
!
END INTERFACE
END MODULE MODI_CLOSE_FILE
!
!     #######################################################
      SUBROUTINE CLOSE_FILE(HPROGRAM,KUNIT)
!     #######################################################
!
!!****  *CLOSE_FILE* - generic routine to close a file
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
IF (HPROGRAM=='MESONH') THEN
  CALL CLOSE_FILE_MNH(HPROGRAM,KUNIT)
ELSE IF (HPROGRAM=='OFFLIN') THEN
  CALL CLOSE_FILE_OL(HPROGRAM,KUNIT)
ELSE IF (HPROGRAM=='ASCII ') THEN
  CALL CLOSE_FILE_ASC(HPROGRAM,KUNIT)
ELSE IF (HPROGRAM=='FA    ') THEN
  CALL CLOSE_FILE_FA(HPROGRAM,KUNIT)
ELSE IF (HPROGRAM=='LFI   ') THEN
  CALL CLOSE_FILE_LFI(HPROGRAM,KUNIT)
END IF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE CLOSE_FILE
