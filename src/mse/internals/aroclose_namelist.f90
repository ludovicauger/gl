!     ######spl
      SUBROUTINE AROCLOSE_NAMELIST(HPROGRAM,KLUNAM)
!     #######################################################
!
!!****  *AROCLOSE_NAMELIST* - closes namelists read by surface in AROME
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
!!      Original    02/2004 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_NAM,      ONLY : CNAM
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
INTEGER           :: IRESP          ! IRESP  : return-code if a problem appears
!------------------------------------------------------------------------------
!
!* closes the namelist
!  -------------------
!
  CLOSE(KLUNAM)
  CNAM = '                            '
!
!------------------------------------------------------------------------------
!
END SUBROUTINE AROCLOSE_NAMELIST
