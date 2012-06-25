!   #########################
    MODULE MODI_DEFAULT_PREP_TEB_GARDEN
!   #########################
!
INTERFACE
!
SUBROUTINE DEFAULT_PREP_TEB_GARDEN
!
!*      0.1    declarations of arguments
!
!
END SUBROUTINE DEFAULT_PREP_TEB_GARDEN
!
!
END INTERFACE
!
!
END MODULE MODI_DEFAULT_PREP_TEB_GARDEN

!     ###########################
      SUBROUTINE DEFAULT_PREP_TEB_GARDEN
!     ###########################
!
!!****  *DEFAULT_PREP_TEB_GARDEN* - routine to set default values for the configuration for ISBA fields preparation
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
!!      Modified    03/2007   P. Le Moigne 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_PREP_TEB_GARDEN, ONLY : CFILE_ISBA, CTYPE, CFILE_HUG, CTYPE_HUG,        &
                                  CFILE_HUG_SURF, CFILE_HUG_ROOT, CFILE_HUG_DEEP, &
                                  XHUG_SURF, XHUG_ROOT, XHUG_DEEP,                 &
                                  XHUGI_SURF,XHUGI_ROOT, XHUGI_DEEP,              &
                                  CFILE_TG, CTYPE_TG,                             &
                                  CFILE_TG_SURF, CFILE_TG_ROOT, CFILE_TG_DEEP,    &
                                  XTG_SURF, XTG_ROOT, XTG_DEEP,                   &
                                  XWR_DEF,                                        &
                                  XWSNOW, XTSNOW, XRSNOW, XASNOW 

USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_SNOW_PAR,   ONLY : XANSMIN, XRHOSMAX
USE MODD_CSTS,       ONLY : XTT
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

IF (LHOOK) CALL DR_HOOK('MODI_DEFAULT_PREP_TEB_GARDEN:DEFAULT_PREP_TEB_GARDEN',0,ZHOOK_HANDLE)
CFILE_ISBA = '                          '
CTYPE      = 'GRIB  '
CFILE_HUG  = '                          '
CTYPE_HUG  = '      '
CFILE_TG   = '                          '
CTYPE_TG   = '      '
!
CFILE_HUG_SURF = '                          '
CFILE_HUG_ROOT = '                          '
CFILE_HUG_DEEP = '                          '
CFILE_TG_SURF  = '                          '
CFILE_TG_ROOT  = '                          '
CFILE_TG_DEEP  = '                          '
!
XHUG_SURF = XUNDEF
XHUG_ROOT = XUNDEF
XHUG_DEEP = XUNDEF
XHUGI_SURF= 0.
XHUGI_ROOT= 0.
XHUGI_DEEP= 0.
XTG_SURF  = XUNDEF
XTG_ROOT  = XUNDEF
XTG_DEEP  = XUNDEF
!
XWR_DEF   = 0.
!
!Snow variables
XWSNOW  = 0.
XTSNOW  = XTT
XRSNOW  = XRHOSMAX
XASNOW  = XANSMIN
IF (LHOOK) CALL DR_HOOK('MODI_DEFAULT_PREP_TEB_GARDEN:DEFAULT_PREP_TEB_GARDEN',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
!
END SUBROUTINE DEFAULT_PREP_TEB_GARDEN
