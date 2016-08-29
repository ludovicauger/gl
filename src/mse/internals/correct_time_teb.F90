!     ################################
MODULE MODI_CORRECT_TIME_TEB
!     ################################
INTERFACE
SUBROUTINE CORRECT_TIME_TEB(YDSURFEX,PTSTEP)
!
USE MODD_SURFEX_N,  ONLY : SURFEX_t
TYPE (SURFEX_t), INTENT (INOUT) :: YDSURFEX
REAL,            INTENT(IN)     :: PTSTEP  ! Model time step
!
END SUBROUTINE CORRECT_TIME_TEB
END INTERFACE
END MODULE MODI_CORRECT_TIME_TEB

!     ####################################
SUBROUTINE CORRECT_TIME_TEB(YDSURFEX,PTSTEP)
!     ####################################
!
!!****  *CORRECT_TIME_TEB * - Correct TEB Time after XFU 0 time step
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

USE MODD_SURFEX_N,  ONLY : SURFEX_t
USE MODI_ADD_FORECAST_TO_DATE_SURF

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
YDSURFEX%TM%TOP%TTIME%TIME = YDSURFEX%TM%TOP%TTIME%TIME - PTSTEP
CALL ADD_FORECAST_TO_DATE_SURF(YDSURFEX%TM%TOP%TTIME%TDATE%YEAR,YDSURFEX%TM%TOP%TTIME%TDATE%MONTH,&
                              &YDSURFEX%TM%TOP%TTIME%TDATE%DAY,YDSURFEX%TM%TOP%TTIME%TIME)

END SUBROUTINE CORRECT_TIME_TEB
