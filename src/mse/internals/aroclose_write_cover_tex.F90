!     ################################
MODULE MODI_AROCLOSE_WRITE_COVER_TEX
!     ################################
INTERFACE
SUBROUTINE AROCLOSE_WRITE_COVER_TEX(KTEX)

INTEGER, INTENT(IN) :: KTEX ! logical unit of Tex file

END SUBROUTINE AROCLOSE_WRITE_COVER_TEX
END INTERFACE
END MODULE MODI_AROCLOSE_WRITE_COVER_TEX

!     #############################################################
SUBROUTINE AROCLOSE_WRITE_COVER_TEX(KTEX)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##################################
!
!!****  *AROCLOSE_WRITE_COVER_TEX* - closes cover listing file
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
!!      V. Masson   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2003
!-------------------------------------------------------------------------------
!
!
!*       0.    DECLARATIONS
!              ------------
!
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER, INTENT(IN) :: KTEX ! logical unit of Tex file
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!*       1.     Prints of cover parameters in a tex file
!               ----------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROCLOSE_WRITE_COVER_TEX',0,ZHOOK_HANDLE)
IF (KTEX/=0) CLOSE(KTEX)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AROCLOSE_WRITE_COVER_TEX',1,ZHOOK_HANDLE)
END SUBROUTINE AROCLOSE_WRITE_COVER_TEX
