!   ############################
    MODULE MODI_PREP_VER_SEAFLUX
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ############################
!
INTERFACE
!
SUBROUTINE PREP_VER_SEAFLUX
!
!*      0.1    declarations of arguments
!
!
END SUBROUTINE PREP_VER_SEAFLUX
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_VER_SEAFLUX
!     #################################################################################
SUBROUTINE PREP_VER_SEAFLUX
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################################
!
!!****  *PREP_VER_SEAFLUX* - change in SEAFLUX variables due to altitude change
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
USE MODD_SEAFLUX_n,   ONLY : XZS, XSST 
USE MODD_PREP,   ONLY : XZS_LS, XT_CLIM_GRAD
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!*      0.2    declarations of local variables
!
!
!-------------------------------------------------------------------------------------
!
!*      1.3    SST
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_VER_SEAFLUX',0,ZHOOK_HANDLE)
XSST = XSST  + XT_CLIM_GRAD  * (XZS - XZS_LS)
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREP_VER_SEAFLUX',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_VER_SEAFLUX
