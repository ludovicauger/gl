!   ############################
    MODULE MODI_PREP_VER_FLAKE
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ############################
!
INTERFACE
!
SUBROUTINE PREP_VER_FLAKE
!
!*      0.1    declarations of arguments
!
!
END SUBROUTINE PREP_VER_FLAKE
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_VER_FLAKE
!     #################################################################################
SUBROUTINE PREP_VER_FLAKE
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################################
!
!!****  *PREP_VER_FLAKE* - change in FLAKE var. due to altitude change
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
!!     S. Malardel
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!------------------------------------------------------------------
!

!
USE MODD_FLAKE_n,    ONLY : XZS, XTS, XT_SNOW, XT_ICE, XT_MNW, XT_WML, &
                            XT_BOT, XT_B1, &  
                            XCT, XH_SNOW, XH_ICE, XH_ML, XH_B1
!
USE MODD_PREP,       ONLY : XZS_LS, XT_CLIM_GRAD
USE MODD_CSTS,       ONLY : XTT
USE MODD_PREP_SNOW,  ONLY : XWSNOW_CLIM_GRAD
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(:), ALLOCATABLE :: ZTS_LS ! large-scale water temperature
!
!-------------------------------------------------------------------------------------
!
!*      1.     Surface temperature of water
!

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_VER_FLAKE',0,ZHOOK_HANDLE)
ALLOCATE(ZTS_LS(SIZE(XTS)))
ZTS_LS = XTS
!
XTS = ZTS_LS  + XT_CLIM_GRAD  * (XZS - XZS_LS)
!
!-------------------------------------------------------------------------------------
!
!*      2.     Limit on freezing
!
!* if water was already frozen, it can be considered liquid only for
!  temperatures that are larger than 4 C
!
WHERE (ZTS_LS < XTT .AND. XTS < XTT + 4.) XTS = MIN(XTS,XTT)
!
!* if water was liquid, it can be considered frozen only for
!  very cold temperatures, colder than 20 C. It should obviously 
!  depend on the size of the lake. This cold limit is taken for
!  large lakes, as US great lakes, that take a long time to freeze.
!
!  4 C is used here for the water of lowest density.
!
WHERE (ZTS_LS > XTT .AND. XTS > XTT - 20.) XTS = MAX(XTS,XTT+4.)
!
!-------------------------------------------------------------------------------------
!
!*      3.     variables related to water temperature profile
WHERE(XH_SNOW >0.) 
   XT_SNOW = XT_SNOW + XT_CLIM_GRAD * (XZS - XZS_LS)
   XH_SNOW = XH_SNOW + XWSNOW_CLIM_GRAD * (XZS - XZS_LS)
END WHERE
WHERE(XH_ICE >0.) 
   XT_ICE = XT_ICE + XT_CLIM_GRAD * (XZS - XZS_LS)
!salgado: use the same gradiente as for snow? No.
!   XH_ICE = XH_ICE + XWSNOW_CLIM_GRAD * (XZS - XZS_LS)
END WHERE
WHERE(XH_ICE == 0. .AND. XTS < XTT )
   XT_ICE = XTS
   XH_ICE=0.01
END WHERE
XT_MNW(:) = MAX(XT_MNW + XT_CLIM_GRAD * (XZS - XZS_LS),XTT+4)
XT_BOT(:) = MAX(XT_BOT + XT_CLIM_GRAD * (XZS - XZS_LS),XTT+4)
XT_B1(:)  = MAX(XT_B1  + XT_CLIM_GRAD * (XZS - XZS_LS),XTT+4)
!salgado: XH_ML and XH_B1 don't change do to altitude changes. Verify
!
!
!-------------------------------------------------------------------------------------
!
!*      4.     Deallocation of large-scale orography
!
DEALLOCATE(ZTS_LS)
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREP_VER_FLAKE',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_VER_FLAKE
