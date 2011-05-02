!   #########################
    MODULE MODI_DEFAULT_PREP_ISBA
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   #########################
!
INTERFACE
!
SUBROUTINE DEFAULT_PREP_ISBA
!
!*      0.1    declarations of arguments
!
!
END SUBROUTINE DEFAULT_PREP_ISBA
!
!
END INTERFACE
!
!
END MODULE MODI_DEFAULT_PREP_ISBA

!     ###########################
      SUBROUTINE DEFAULT_PREP_ISBA
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###########################
!
!!****  *DEFAULT_PREP_ISBA* - routine to set default values for the configuration for ISBA fields preparation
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
USE MODD_PREP_ISBA,  ONLY : CFILE_ISBA, CTYPE, CFILE_HUG, CTYPE_HUG,        &
                            CFILE_HUG_SURF, CFILE_HUG_ROOT, CFILE_HUG_DEEP, &
                            XHUG_SURF, XHUG_ROOT, XHUG_DEEP,                & 
                            CFILE_TG, CTYPE_TG,                             &
                            CFILE_TG_SURF, CFILE_TG_ROOT, CFILE_TG_DEEP,    &
                            XTG_SURF, XTG_ROOT, XTG_DEEP,                   &
                            XWR_DEF, XHUGI_DEF


USE MODD_SURF_PAR,   ONLY : XUNDEF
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
IF (LHOOK) CALL DR_HOOK('DEFAULT_PREP_ISBA',0,ZHOOK_HANDLE)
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
XTG_SURF  = XUNDEF
XTG_ROOT  = XUNDEF
XTG_DEEP  = XUNDEF
!
XWR_DEF   = 0.
XHUGI_DEF = 0.
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DEFAULT_PREP_ISBA',1,ZHOOK_HANDLE)
END SUBROUTINE DEFAULT_PREP_ISBA
