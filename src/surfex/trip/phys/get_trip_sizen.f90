!     ###########################
      MODULE MODI_GET_TRIP_SIZE_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###########################
INTERFACE
      SUBROUTINE GET_TRIP_SIZE_n(KX,KY)
!
!
INTEGER,           INTENT(OUT)   :: KX       ! number of X points of this surface type
INTEGER,           INTENT(OUT)   :: KY       ! number of Y points of this surface type
!
END SUBROUTINE GET_TRIP_SIZE_n
!
END INTERFACE
END MODULE MODI_GET_TRIP_SIZE_n
!
!     #####################################################
      SUBROUTINE GET_TRIP_SIZE_n(KX,KY)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################################################
!
!!****  *GET_TRIP_SIZE_n* - routine to get X/Y size
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    -------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	B. Decharme    *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    05/2008
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_TRIP_GRID_n, ONLY : XAREA
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
INTEGER,           INTENT(OUT)   :: KX       ! number of X points of this surface type
INTEGER,           INTENT(OUT)   :: KY       ! number of Y points of this surface type
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GET_TRIP_SIZE_N',0,ZHOOK_HANDLE)
KX = SIZE(XAREA,1)
KY = SIZE(XAREA,2)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('GET_TRIP_SIZE_N',1,ZHOOK_HANDLE)
END SUBROUTINE GET_TRIP_SIZE_n
