!     #########################
      MODULE MODI_END_IO_SURF_n
!     #########################
INTERFACE
      SUBROUTINE END_IO_SURF_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
!
END SUBROUTINE END_IO_SURF_n
!
END INTERFACE
END MODULE MODI_END_IO_SURF_n
!
!     #######################################################
      SUBROUTINE END_IO_SURF_n(HPROGRAM)
!     #######################################################
!
!!****  *END_IO_SURF_n* - routine to close all relevant files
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
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    09/2003 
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
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
IF (HPROGRAM=='MESONH') THEN
  CALL MNHEND_IO_SURF_n(HPROGRAM)
ELSEIF (HPROGRAM=='ASCII ') THEN
  CALL END_IO_SURF_ASC_n(HPROGRAM)
ELSEIF (HPROGRAM=='OFFLIN') THEN
  CALL END_IO_SURF_OL_n(HPROGRAM)
ELSEIF (HPROGRAM=='AROME ') THEN
  CALL AROEND_IO_SURF_n(HPROGRAM)
ELSEIF (HPROGRAM=='FA    ') THEN
  CALL END_IO_SURF_FA_n(HPROGRAM)
ELSEIF (HPROGRAM=='LFI   ') THEN
  CALL END_IO_SURF_LFI_n(HPROGRAM)
END IF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE END_IO_SURF_n
