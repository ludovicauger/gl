!     ################################
MODULE MODI_CORRECT_TIME_FLAKE
!     ################################
INTERFACE
SUBROUTINE CORRECT_TIME_FLAKE(YDSURFEX,PTSTEP)
!
USE MODD_SURFEX_N,  ONLY : SURFEX_t
TYPE (SURFEX_t), INTENT (INOUT) :: YDSURFEX
REAL,            INTENT(IN)     :: PTSTEP  ! Model time step
!
END SUBROUTINE CORRECT_TIME_FLAKE
END INTERFACE
END MODULE MODI_CORRECT_TIME_FLAKE

!     ################################################
SUBROUTINE CORRECT_TIME_FLAKE(YDSURFEX,PTSTEP)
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
REAL,            INTENT(IN)     :: PTSTEP ! Model time step

! Time evolution
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!
YDSURFEX%FM%F%TTIME%TIME = YDSURFEX%FM%F%TTIME%TIME - PTSTEP
CALL ADD_FORECAST_TO_DATE_SURF(YDSURFEX%FM%F%TTIME%TDATE%YEAR,YDSURFEX%FM%F%TTIME%TDATE%MONTH,&
                              &YDSURFEX%FM%F%TTIME%TDATE%DAY,YDSURFEX%FM%F%TTIME%TIME)

END SUBROUTINE CORRECT_TIME_FLAKE
