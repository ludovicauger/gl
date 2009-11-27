!     ######spl
      SUBROUTINE AROEND_IO_SURF_n(HPROGRAM)
!     #######################################################
!
!!****  *AROEND_IO_SURF_n* - routine to close IO files in MESONH universe 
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
!!     A.Alias 12/2008  - Call to END_IO_SURF_FA added for FA files
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_ARO, ONLY : CACTION, CFILETYPE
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
!
!-------------------------------------------------------------------------------
!
CACTION='     '

IF (CFILETYPE == 'FA' ) THEN
   CALL END_IO_SURF_FA_N(CFILETYPE)
ENDIF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE AROEND_IO_SURF_n
