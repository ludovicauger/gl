!     ######spl
      SUBROUTINE COMPUTE_FRAC_ICE2D(HFRAC_ICE,PFRAC_ICE,PP,PT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!    ##########################################################
!
!
!!****  *COMPUTE_FRAC_ICE* - computes ice fraction
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!    
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!      Julien PERGAUD      * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original         13/03/06
!!
!! --------------------------------------------------------------------------
!       0. DECLARATIONS
!          ------------
!
USE MODI_COMPUTE_FRAC_ICE3D
!
IMPLICIT NONE
!
!
!*      0.1  declarations of arguments
!
CHARACTER*1         , INTENT(IN) :: HFRAC_ICE                                      
REAL, DIMENSION(:,:), INTENT(IN) :: PP          ! Pressure
REAL, DIMENSION(:,:), INTENT(IN) :: PT     ! theta(or theta tendency) to
                                             ! transform into th (or tendency)
REAL, DIMENSION(:,:), INTENT(INOUT) :: PFRAC_ICE                                             

!               0.2  declaration of local variables
!
! 
REAL, DIMENSION(1,SIZE(PT,1),SIZE(PT,2)) :: ZP,ZT,ZFRAC_ICE

!------------------------------------------------------------------------
!                1. INITIALISATION

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COMPUTE_FRAC_ICE2D',0,ZHOOK_HANDLE)
ZP(1,:,:)=PP(:,:)
ZT(1,:,:)=PT(:,:)
ZFRAC_ICE(1,:,:)=PFRAC_ICE(:,:)

CALL COMPUTE_FRAC_ICE3D(HFRAC_ICE,ZFRAC_ICE,ZP,ZT)
PFRAC_ICE(:,:)=ZFRAC_ICE(1,:,:)

IF (LHOOK) CALL DR_HOOK('COMPUTE_FRAC_ICE2D',1,ZHOOK_HANDLE)
END SUBROUTINE COMPUTE_FRAC_ICE2D
