!     #########################
      MODULE MODI_CLOSE_NAMELIST
!     #########################
INTERFACE
      SUBROUTINE CLOSE_NAMELIST(HPROGRAM,KLUNAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(IN)  :: KLUNAM   ! logical unit of namelist
!
END SUBROUTINE CLOSE_NAMELIST
!
END INTERFACE
END MODULE MODI_CLOSE_NAMELIST
!
!     #######################################################
      SUBROUTINE CLOSE_NAMELIST(HPROGRAM,KLUNAM)
!     #######################################################
!
!!****  *CLOSE_NAMELIST* - generic routine to close a namelist file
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
INTEGER,           INTENT(IN)  :: KLUNAM   ! logical unit of namelist
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
IF (HPROGRAM=='MESONH') THEN
  CALL MNHCLOSE_NAMELIST(HPROGRAM,KLUNAM)
ELSE IF (HPROGRAM=='OFFLIN') THEN
  CALL CLOSE_NAMELIST_OL(HPROGRAM,KLUNAM)
ELSE IF (HPROGRAM=='ASCII ') THEN
  CALL CLOSE_NAMELIST_ASC(HPROGRAM,KLUNAM)
ELSE IF (HPROGRAM=='AROME ') THEN
  CALL AROCLOSE_NAMELIST(HPROGRAM,KLUNAM)
ELSE IF (HPROGRAM=='FA    ') THEN
  CALL CLOSE_NAMELIST_FA(HPROGRAM,KLUNAM)
ELSE IF (HPROGRAM=='LFI   ') THEN
  CALL CLOSE_NAMELIST_LFI(HPROGRAM,KLUNAM)
END IF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE CLOSE_NAMELIST
