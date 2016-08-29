!     ################################
MODULE MODI_CORRECT_TIME_WAT
!     ################################
INTERFACE
SUBROUTINE CORRECT_TIME_WAT(YDSURFEX,PTSTEP)
!
USE MODD_SURFEX_N, ONLY : SURFEX_t
TYPE (SURFEX_t), INTENT (INOUT) :: YDSURFEX
REAL,            INTENT(IN)     :: PTSTEP  ! Model time step
!
END SUBROUTINE CORRECT_TIME_WAT
END INTERFACE
END MODULE MODI_CORRECT_TIME_WAT

!     #####################################
SUBROUTINE CORRECT_TIME_WAT(YDSURFEX,PTSTEP)
!     #####################################
!
!!****  *CORRECT_TIME_WAT * - Correct WAT Time after XFU 0 time step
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
REAL,            INTENT(IN)     :: PTSTEP  ! Model time step

! Time evolution
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!
YDSURFEX%WM%W%TTIME%TIME = YDSURFEX%WM%W%TTIME%TIME - PTSTEP
CALL ADD_FORECAST_TO_DATE_SURF(YDSURFEX%WM%W%TTIME%TDATE%YEAR,YDSURFEX%WM%W%TTIME%TDATE%MONTH,&
                              &YDSURFEX%WM%W%TTIME%TDATE%DAY,YDSURFEX%WM%W%TTIME%TIME)

END SUBROUTINE CORRECT_TIME_WAT

