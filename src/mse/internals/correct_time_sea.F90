!     ################################
MODULE MODI_CORRECT_TIME_SEA
!     ################################
INTERFACE
SUBROUTINE CORRECT_TIME_SEA(PTSTEP)
!
REAL, INTENT(IN) :: PTSTEP  ! Model time step
!
END SUBROUTINE CORRECT_TIME_SEA
END INTERFACE
END MODULE MODI_CORRECT_TIME_SEA

!     #####################################################
SUBROUTINE CORRECT_TIME_SEA(PTSTEP)
!     #####################################################
!
!!****  *CORRECT_TIME_SEA * - Correct SEA Time after XFU 0 time step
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

USE MODD_SEAFLUX_n,  ONLY : TTIME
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

END SUBROUTINE CORRECT_TIME_SEA
