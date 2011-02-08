!     ######spl
      SUBROUTINE COMPUTE_FRAC_ICE3D(HFRAC_ICE,PFRAC_ICE,PP,PT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################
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
!       
!*      0. DECLARATIONS
!          ------------
!
USE MODD_PARAMETERS
USE MODD_CST
USE MODD_CONVPAR
!
IMPLICIT NONE
!
!
!*      0.1  declarations of arguments
!
CHARACTER*1           , INTENT(IN) :: HFRAC_ICE                                      
REAL, DIMENSION(:,:,:), INTENT(IN) :: PP          ! Pressure
REAL, DIMENSION(:,:,:), INTENT(IN) :: PT     ! theta(or theta tendency) to
                                             ! transform into th (or tendency)
REAL, DIMENSION(:,:,:), INTENT(INOUT) :: PFRAC_ICE                                             
!-------------------------------------------------------------------------
!
!       0.2  declaration of local variables
!
! Loop control
REAL                                              :: ZEPS
REAL, DIMENSION(SIZE(PT,1),SIZE(PT,2),SIZE(PT,3)) :: ZEW,ZEI
!----------------------------------------------------------------------------
!
!*      1 Initialisation 
!         --------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COMPUTE_FRAC_ICE3D',0,ZHOOK_HANDLE)
ZEPS   = XRD/XRV
XTFRZ1 = 268.16
XTFRZ2 = 248.16

!       2 Compute FRAC_ICE
!         ----------------

IF (HFRAC_ICE=='T') THEN
  ZEW(:,:,:) = EXP( XALPW - XBETAW / PT(:,:,:) - XGAMW * LOG( PT(:,:,:) ) )
  ZEI(:,:,:) = EXP( XALPI - XBETAI / PT(:,:,:) - XGAMI * LOG( PT(:,:,:) ) )
  ZEW(:,:,:) = ZEPS * ZEW(:,:,:) / ( PP(:,:,:) - ZEW(:,:,:) )
  ZEI(:,:,:) = ZEPS * ZEI(:,:,:) / ( PP(:,:,:) - ZEI(:,:,:) )
  PFRAC_ICE(:,:,:) = ( XTFRZ1 - PT(:,:,:) ) / ( XTFRZ1 - XTFRZ2 ) ! freezing interval
  PFRAC_ICE(:,:,:) = MAX( 0., MIN(1., PFRAC_ICE(:,:,:) ) )
ENDIF      
     
IF (LHOOK) CALL DR_HOOK('COMPUTE_FRAC_ICE3D',1,ZHOOK_HANDLE)
END SUBROUTINE COMPUTE_FRAC_ICE3D
