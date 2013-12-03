!     #######################################################
      SUBROUTINE CLOSE_PREP_SURFEX_ARO
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
!!      S.Malardel   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    03/2005
!!      P.Marguinaud 11-0Ã9-2012 Handle LFMWRIT case
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_ARO, ONLY : COUT, COUTFILE, MYPROC, LFMWRIT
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CLOSE_PREP_SURFEX_ARO',0,ZHOOK_HANDLE)
IF (MYPROC == 1) THEN
  IF (LFMWRIT) CALL FMCLOS(COUTFILE,'KEEP',COUT,IRESP)
END IF
!
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('CLOSE_PREP_SURFEX_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE CLOSE_PREP_SURFEX_ARO
