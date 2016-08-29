!     ################################
MODULE MODI_CORRECT_TIME_SURF
!     ################################
INTERFACE
SUBROUTINE CORRECT_TIME_SURF(YDSURFEX, PTSTEP)
!
USE MODD_SURFEX_N, ONLY : SURFEX_t
TYPE (SURFEX_t), INTENT (INOUT) :: YDSURFEX
REAL,            INTENT(IN)     :: PTSTEP  ! Model time step
!
END SUBROUTINE CORRECT_TIME_SURF
END INTERFACE
END MODULE MODI_CORRECT_TIME_SURF

!     ########################################
SUBROUTINE CORRECT_TIME_SURF(YDSURFEX, PTSTEP)
!     ########################################
!
!!****  *CORRECT_TIME_SURF * - Correct SURF Time after XFU 0 time step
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

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
TYPE (SURFEX_t), INTENT (INOUT) :: YDSURFEX
REAL,            INTENT(IN)     :: PTSTEP ! Model time step

! Time evolution
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!
YDSURFEX%U%TTIME%TIME = YDSURFEX%U%TTIME%TIME - PTSTEP
CALL ADD_FORECAST_TO_DATE_SURF(YDSURFEX%U%TTIME%TDATE%YEAR,YDSURFEX%U%TTIME%TDATE%MONTH,&
                              &YDSURFEX%U%TTIME%TDATE%DAY,YDSURFEX%U%TTIME%TIME)

END SUBROUTINE CORRECT_TIME_SURF
