!   ############################
    MODULE MODI_PREP_TEB_GARDEN_CANOPY
!   ############################
!
INTERFACE
!
SUBROUTINE PREP_TEB_GARDEN_CANOPY(PT,PPATCH)
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:,:,:),  INTENT(IN)  :: PT ! initial temperature
REAL, DIMENSION(:,:),    INTENT(IN)  :: PPATCH ! patch fraction
!
END SUBROUTINE PREP_TEB_GARDEN_CANOPY
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_TEB_GARDEN_CANOPY
!     #################################################################################
SUBROUTINE PREP_TEB_GARDEN_CANOPY(PT,PPATCH)
!     #################################################################################
!
!!****  *PREP_TEB_GARDEN_CANOPY* - prepares ISBA canopy fields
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
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    07/2006
!!------------------------------------------------------------------
!
!
USE MODD_TEB_GRID_n,          ONLY : NDIM
USE MODD_TEB_GARDEN_CANOPY_n, ONLY : NLVL, XZ, XU, XT, XQ, XTKE, XLMO, XP
USE MODD_SURF_PAR,            ONLY : XUNDEF
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:,:,:),  INTENT(IN)  :: PT     ! initial temperature
REAL, DIMENSION(:,:),    INTENT(IN)  :: PPATCH ! patch fraction
!
!*      0.2    declarations of local variables
!
INTEGER :: JLAYER
INTEGER :: JPATCH
!
REAL, DIMENSION(:,:), ALLOCATABLE :: ZZF    ! altitudes at half levels
REAL, DIMENSION(:),   ALLOCATABLE :: ZT_AVG ! patch averaged surface temperature
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------------
!
!
!*      1.    number of levels (MUST be at least equal to 2)
!             ----------------
!
IF (LHOOK) CALL DR_HOOK('MODI_PREP_TEB_GARDEN_CANOPY:PREP_TEB_GARDEN_CANOPY',0,ZHOOK_HANDLE)
NLVL = 6
!
!*      2.    height of half levels (where turbulent fluxes will be)
!             ---------------------
!
!* Warning :   ZZF(:,1)   MUST BE ZERO
ALLOCATE(ZZF(NDIM,NLVL))
ZZF(:,1) = 0.
ZZF(:,2) = 1
ZZF(:,3) = 3.
ZZF(:,4) = 5.
ZZF(:,5) = 8.
ZZF(:,6) = 12.


ALLOCATE(XZ(NDIM,NLVL))
DO JLAYER=1,NLVL-1
  XZ(:,JLAYER) = 0.5 * (ZZF(:,JLAYER)+ZZF(:,JLAYER+1))
END DO
XZ(:,NLVL) = 1.5 * ZZF(:,NLVL) - 0.5 * ZZF(:,NLVL-1)
!
DEALLOCATE(ZZF)
!
!
!*      3.    wind in canopy (m/s)
!             --------------
!
ALLOCATE(XU(NDIM,NLVL))
XU(:,:) = 0.
!
!*      4.    temperature in canopy (K)
!             ---------------------
!
ALLOCATE(ZT_AVG(NDIM))
ZT_AVG = 0.
DO JPATCH=1,SIZE(PPATCH,2)
  ZT_AVG = ZT_AVG + PPATCH(:,JPATCH) * PT(:,1,JPATCH)
END DO
!
ALLOCATE(XT(NDIM,NLVL))
DO JLAYER=1,NLVL
  XT(:,JLAYER) = ZT_AVG(:)
END DO
!
DEALLOCATE(ZT_AVG)
!
!*      5.    humidity in canopy (kg/m3)
!             ------------------
!
ALLOCATE(XQ(NDIM,NLVL))
XQ(:,:) = 0.
!
!*      6.    Tke in canopy (m2/s2)
!             -------------
!
ALLOCATE(XTKE(NDIM,NLVL))
XTKE(:,:) = 1.
!
!*      7.    Monin-Obhukov length (m)
!             -------------
!
ALLOCATE(XLMO(NDIM))
XLMO(:) = XUNDEF
!
!*      8.    pressure (Pa)
!             --------
!
ALLOCATE(XP(NDIM,NLVL))
XP(:,:) = XUNDEF
IF (LHOOK) CALL DR_HOOK('MODI_PREP_TEB_GARDEN_CANOPY:PREP_TEB_GARDEN_CANOPY',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE PREP_TEB_GARDEN_CANOPY
