!     ################################
MODULE MODI_CORRECT_TIME_ISBA
!     ################################
INTERFACE
SUBROUTINE CORRECT_TIME_ISBA(YDSURFEX,PTSTEP)
USE MODD_SURFEX_N, ONLY : SURFEX_t
!
TYPE (SURFEX_t), INTENT (INOUT) :: YDSURFEX
REAL,            INTENT(IN)     :: PTSTEP  ! Model time step
!
END SUBROUTINE CORRECT_TIME_ISBA
END INTERFACE
END MODULE MODI_CORRECT_TIME_ISBA

!     ###########################################
SUBROUTINE CORRECT_TIME_ISBA(YDSURFEX,PTSTEP)
!     ###########################################
!
!!****  *CORRECT_TIME_ISBA * - Correct ISBA Time after XFU 0 time step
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
YDSURFEX%IM%S%TTIME%TIME = YDSURFEX%IM%S%TTIME%TIME - PTSTEP
CALL ADD_FORECAST_TO_DATE_SURF(YDSURFEX%IM%S%TTIME%TDATE%YEAR,YDSURFEX%IM%S%TTIME%TDATE%MONTH,&
                              &YDSURFEX%IM%S%TTIME%TDATE%DAY,YDSURFEX%IM%S%TTIME%TIME)

END SUBROUTINE CORRECT_TIME_ISBA
