!     #############################
      MODULE MODI_GET_LUOUT
!     #############################
INTERFACE
      SUBROUTINE GET_LUOUT(HPROGRAM,KLUOUT)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling GROUND
INTEGER,           INTENT(OUT) :: KLUOUT   ! Logical unit of output listing
!
END SUBROUTINE GET_LUOUT
!
END INTERFACE
END MODULE MODI_GET_LUOUT
!
!     #######################################################
      SUBROUTINE GET_LUOUT(HPROGRAM,KLUOUT)
!     #######################################################
!
!!****  *GET_LUOUT* - routine to get output listing logical unit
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
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling GROUND
INTEGER,           INTENT(OUT) :: KLUOUT   ! Logical unit of output listing
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
IF (HPROGRAM=='MESONH') THEN
  CALL MNHGET_LUOUT(HPROGRAM,KLUOUT)
ELSE IF (HPROGRAM=='AROME ') THEN
  CALL AROGET_LUOUT(HPROGRAM,KLUOUT)
ELSE IF (HPROGRAM=='LFI   ') THEN
  CALL LFIGET_LUOUT(HPROGRAM,KLUOUT)
ELSE
  KLUOUT = 10
END IF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE GET_LUOUT
