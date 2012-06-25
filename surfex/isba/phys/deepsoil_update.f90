!##########################
MODULE MODI_DEEPSOIL_UPDATE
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
END SUBROUTINE DEEPSOIL_UPDATE
