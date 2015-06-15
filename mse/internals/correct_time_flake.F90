!     ################################
MODULE MODI_CORRECT_TIME_FLAKE
!     ################################
INTERFACE
SUBROUTINE CORRECT_TIME_FLAKE(PTSTEP)
!
REAL, INTENT(IN) :: PTSTEP  ! Model time step
!
END SUBROUTINE CORRECT_TIME_FLAKE
END INTERFACE
END MODULE MODI_CORRECT_TIME_FLAKE

!     ################################################
SUBROUTINE CORRECT_TIME_FLAKE(PTSTEP)
!     ################################################
!
!!****  *CORRECT_TIME_FLAKE * - Correct FLAKE Time after XFU 0 time step
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     Y. Seity
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    08/2011
!!------------------------------------------------------------------

USE MODD_FLAKE_N,  ONLY : TTIME
USE MODI_ADD_FORECAST_TO_DATE_SURF

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL,    INTENT(IN)  :: PTSTEP ! Model time step

! Time evolution
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!
TTIME%TIME = TTIME%TIME - PTSTEP
CALL ADD_FORECAST_TO_DATE_SURF(TTIME%TDATE%YEAR,TTIME%TDATE%MONTH,TTIME%TDATE%DAY,TTIME%TIME)

END SUBROUTINE CORRECT_TIME_FLAKE
