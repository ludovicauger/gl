!     #########################
      MODULE MODI_GET_LATLONMASK_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################
INTERFACE      
!     #######################################################
      SUBROUTINE GET_LATLONMASK_n(OLATLONMASK,HGRID,PGRID_PAR,KGRID_PAR)
!     #######################################################
!
CHARACTER(LEN=10), INTENT(OUT)             ::  HGRID      
REAL, DIMENSION(:), POINTER                ::  PGRID_PAR      
INTEGER, INTENT(OUT)                       ::  KGRID_PAR      
LOGICAL, DIMENSION(:,:), INTENT(OUT)       ::  OLATLONMASK
!
END SUBROUTINE GET_LATLONMASK_n
END INTERFACE
END MODULE MODI_GET_LATLONMASK_n
!
!     #######################################################
      SUBROUTINE GET_LATLONMASK_n(OLATLONMASK,HGRID,PGRID_PAR,KGRID_PAR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!**** *GET_LATLONMASK_n* get the grid dimensions
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    P. Le Moigne         Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    03/2007
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_SURF_ATM_GRID_n, ONLY : CGRID, XGRID_PAR, NGRID_PAR
!      
USE MODI_LATLONMASK
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
CHARACTER(LEN=10), INTENT(OUT)             ::  HGRID      
REAL, DIMENSION(:), POINTER                ::  PGRID_PAR      
INTEGER, INTENT(OUT)                       ::  KGRID_PAR      
LOGICAL, DIMENSION(:,:), INTENT(OUT)       ::  OLATLONMASK
!
!
!*    0.2    Declaration of other local variables
!            ------------------------------------
!
!----------------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GET_LATLONMASK_N',0,ZHOOK_HANDLE)
NGRID_PAR=SIZE(XGRID_PAR)

CALL LATLONMASK(CGRID,NGRID_PAR,XGRID_PAR,OLATLONMASK)
!
HGRID=CGRID
!
KGRID_PAR=NGRID_PAR
!
ALLOCATE(PGRID_PAR(KGRID_PAR))
!
PGRID_PAR(:)=XGRID_PAR(:)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('GET_LATLONMASK_N',1,ZHOOK_HANDLE)
END SUBROUTINE GET_LATLONMASK_n
