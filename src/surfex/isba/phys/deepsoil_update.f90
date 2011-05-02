!##########################
MODULE MODI_DEEPSOIL_UPDATE
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!##########################
!
INTERFACE
!
    SUBROUTINE DEEPSOIL_UPDATE(KMONTH)
!
INTEGER,              INTENT(IN)    :: KMONTH   ! current month
!
END SUBROUTINE DEEPSOIL_UPDATE
!
END INTERFACE
!
END MODULE MODI_DEEPSOIL_UPDATE
!   ###############################################################
    SUBROUTINE DEEPSOIL_UPDATE(KMONTH)
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ###############################################################
!!****  *DEEPSOIL_UPDATE*
!!
!!    PURPOSE
!!    -------
!
!     performs the time evolution of DEEPSOIL
!              
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      
!!    none
!!
!!    REFERENCE
!!    ---------
!!
!!      
!!    AUTHOR
!!    ------
!!
!!	P. Le Moigne          * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    05/2008
!!
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_DEEPSOIL, ONLY : XTDEEP_CLI, XGAMMAT_CLI
USE MODD_ISBA_n  , ONLY : XTDEEP, XGAMMAT
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
INTEGER,              INTENT(IN)    :: KMONTH   ! current month
!
!*      0.2    declarations of local variables
!
INTEGER                             :: IP
!-----------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEEPSOIL_UPDATE',0,ZHOOK_HANDLE)
DO IP=1,SIZE(XTDEEP)
   !
   XTDEEP (IP) = XTDEEP_CLI (KMONTH)
   !
   XGAMMAT(IP) = 1. / XGAMMAT_CLI(KMONTH)
   !
ENDDO
!
!-----------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DEEPSOIL_UPDATE',1,ZHOOK_HANDLE)
END SUBROUTINE DEEPSOIL_UPDATE
