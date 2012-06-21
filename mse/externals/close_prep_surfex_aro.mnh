!     #######################################################
      SUBROUTINE CLOSE_PREP_SURFEX_ARO
!     #######################################################
!
!!****  *CLOSE_PREP_SURFEX_ARO* - routine to close things
!!       after the preparation of externalised surface used in AROME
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
!!      Original    03/2005
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_ARO, ONLY : COUT, COUTFILE, MYPROC
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER             ::IRESP
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!-------------------------------------------------------------------------------
!
!
!    Fermeture fichier FM-sortie
!
IF (MYPROC == 1) THEN
CALL FMCLOS(COUTFILE,'KEEP',COUT,IRESP)
END IF
!
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE CLOSE_PREP_SURFEX_ARO
