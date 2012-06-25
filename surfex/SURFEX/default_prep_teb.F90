!   #########################
    MODULE MODI_DEFAULT_PREP_TEB
!   #########################
!
INTERFACE
!
SUBROUTINE DEFAULT_PREP_TEB
!
!*      0.1    declarations of arguments
!
!
END SUBROUTINE DEFAULT_PREP_TEB
!
!
END INTERFACE
!
!
END MODULE MODI_DEFAULT_PREP_TEB

!     ###########################
      SUBROUTINE DEFAULT_PREP_TEB
!     ###########################
!
!!****  *DEFAULT_PREP_TEB* - routine to set default values for the configuration for TEB fields preparation
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_PREP_TEB,   ONLY : CFILE_TEB, CTYPE, CFILE_WS, CTYPE_WS, XWS_ROOF, XWS_ROAD, &
                             CFILE_TS, CTYPE_TS, XTS_ROOF, XTS_ROAD, XTS_WALL,         &
                             XTI_BLD, XTI_ROAD,                                        &
                             XWS_ROAD_DEF, XWS_ROOF_DEF, XTI_BLD_DEF,                  &
                             XWSNOW_ROOF, XTSNOW_ROOF, XRSNOW_ROOF, XASNOW_ROOF,       &
                             XWSNOW_ROAD, XTSNOW_ROAD, XRSNOW_ROAD, XASNOW_ROAD 

USE MODN_PREP_TEB,   ONLY : LTEB_CANOPY

USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_CSTS,       ONLY : XTT
USE MODD_SNOW_PAR,   ONLY : XANSMIN, XRHOSMAX
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MODI_DEFAULT_PREP_TEB:DEFAULT_PREP_TEB',0,ZHOOK_HANDLE)
CFILE_TEB= '                          '
CTYPE    = 'GRIB  '
CFILE_WS = '                          '
CTYPE_WS = '      '
CFILE_TS = '                          '
CTYPE_TS = '      '
!
XWS_ROOF = XUNDEF
XWS_ROAD = XUNDEF
XTS_ROOF = XUNDEF
XTS_ROAD = XUNDEF
XTS_WALL = XUNDEF
XTI_ROAD = XUNDEF
XTI_BLD  = XUNDEF
!
XWS_ROOF_DEF = 0.
XWS_ROAD_DEF = 0.
XTI_BLD_DEF  = 17. + XTT
!
!
!Snow variables
XWSNOW_ROOF  = 0.
XTSNOW_ROOF  = XTT
XRSNOW_ROOF  = XRHOSMAX
XASNOW_ROOF  = XANSMIN
XWSNOW_ROAD  = 0.
XTSNOW_ROAD  = XTT
XRSNOW_ROAD  = XRHOSMAX
XASNOW_ROAD  = XANSMIN

LTEB_CANOPY = .FALSE.
IF (LHOOK) CALL DR_HOOK('MODI_DEFAULT_PREP_TEB:DEFAULT_PREP_TEB',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE DEFAULT_PREP_TEB
