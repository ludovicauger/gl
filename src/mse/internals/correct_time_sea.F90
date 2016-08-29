!     ################################
MODULE MODI_CORRECT_TIME_SEA
!     ################################
INTERFACE
SUBROUTINE CORRECT_TIME_SEA(YDSURFEX,PTSTEP)

USE MODD_SURFEX_N, ONLY : SURFEX_t
!
TYPE (SURFEX_t), INTENT (INOUT) :: YDSURFEX
REAL,            INTENT(IN)     :: PTSTEP  ! Model time step
!
END SUBROUTINE CORRECT_TIME_SEA
END INTERFACE
END MODULE MODI_CORRECT_TIME_SEA

!     #####################################################
SUBROUTINE CORRECT_TIME_SEA(YDSURFEX,PTSTEP)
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

USE MODD_SURFEX_N, ONLY : SURFEX_t
USE MODI_ADD_FORECAST_TO_DATE_SURF
!

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
TYPE (SURFEX_t), INTENT (INOUT) :: YDSURFEX
REAL,            INTENT(IN)     :: PTSTEP  ! Model time step

! Time evolution
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!
YDSURFEX%SM%S%TTIME%TIME = YDSURFEX%SM%S%TTIME%TIME - PTSTEP
CALL ADD_FORECAST_TO_DATE_SURF(YDSURFEX%SM%S%TTIME%TDATE%YEAR,YDSURFEX%SM%S%TTIME%TDATE%MONTH,&
                              &YDSURFEX%SM%S%TTIME%TDATE%DAY,YDSURFEX%SM%S%TTIME%TIME)

END SUBROUTINE CORRECT_TIME_SEA
