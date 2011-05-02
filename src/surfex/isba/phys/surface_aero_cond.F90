    MODULE MODI_SURFACE_AERO_COND
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
!
!
INTERFACE SURFACE_AERO_COND
!
!
    SUBROUTINE SURFACE_AERO_COND_1D(PRI, PZREF, PUREF, PVMOD, PZ0,&
                                    PZ0H, PAC, PRA, PCH           )
!
!
!*      0.1    declarations of arguments 
!
!
REAL, DIMENSION(:), INTENT(IN)    :: PRI      ! Richardson number
REAL, DIMENSION(:), INTENT(IN)    :: PVMOD    ! module of the horizontal wind
REAL, DIMENSION(:), INTENT(IN)    :: PZREF    ! reference height of the first
                                              ! atmospheric level
REAL, DIMENSION(:), INTENT(IN)    :: PUREF    ! reference height of the wind
                                              ! NOTE this is different from ZZREF
                                              ! ONLY in stand-alone/forced mode,
                                              ! NOT when coupled to a model (MesoNH)
REAL, DIMENSION(:), INTENT(IN)    :: PZ0      ! roughness length for momentum
REAL, DIMENSION(:), INTENT(IN)    :: PZ0H     ! roughness length for heat
!
REAL, DIMENSION(:), INTENT(OUT)   :: PAC      ! aerodynamical conductance
REAL, DIMENSION(:), INTENT(OUT)   :: PRA      ! aerodynamical resistance
REAL, DIMENSION(:), INTENT(OUT)   :: PCH      ! drag coefficient for heat
!
END SUBROUTINE SURFACE_AERO_COND_1D
!
! 
END INTERFACE
!
!
!
END MODULE MODI_SURFACE_AERO_COND
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!   ######################################################################
    SUBROUTINE SURFACE_AERO_COND_1D(PRI, PZREF, PUREF, PVMOD, PZ0,&
                                    PZ0H, PAC, PRA, PCH           )
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ######################################################################
!
!!****  *SURFACE_AERO_COND*  
!!
!!    PURPOSE
!!    -------
!
!     Computes the drag coefficients for heat and momentum near the ground
!         
!     
!!**  METHOD
!!    ------
!
!
!
!    1 and 2 : computation of relative humidity near the ground
!
!    3 : richardson number
!
!    4 : the aerodynamical resistance for heat transfers is deduced
!
!    5 : the drag coefficient for momentum ZCD is computed
!
!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    MODD_CST
!!
!!      
!!    REFERENCE
!!    ---------
!!
!!      
!!    AUTHOR
!!    ------
!!
!!	V. Masson           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    20/01/98 
!!                  02/04/01 (P Jabouille) limitation of Z0 with 0.5 PUREF
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,ONLY : XKARMAN
USE MODI_WIND_THRESHOLD
!
USE MODE_THERMOS
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
REAL, DIMENSION(:), INTENT(IN)    :: PRI      ! Richardson number
REAL, DIMENSION(:), INTENT(IN)    :: PVMOD    ! module of the horizontal wind
REAL, DIMENSION(:), INTENT(IN)    :: PZREF    ! reference height of the first
                                              ! atmospheric level
REAL, DIMENSION(:), INTENT(IN)    :: PUREF    ! reference height of the wind
                                              ! NOTE this is different from ZZREF
                                              ! ONLY in stand-alone/forced mode,
                                              ! NOT when coupled to a model (MesoNH)
REAL, DIMENSION(:), INTENT(IN)    :: PZ0      ! roughness length for momentum
REAL, DIMENSION(:), INTENT(IN)    :: PZ0H     ! roughness length for heat
!
REAL, DIMENSION(:), INTENT(OUT)   :: PAC      ! aerodynamical conductance
REAL, DIMENSION(:), INTENT(OUT)   :: PRA      ! aerodynamical resistance
REAL, DIMENSION(:), INTENT(OUT)   :: PCH      ! drag coefficient for heat
!
!*      0.2    declarations of local variables
!
!
REAL, DIMENSION(SIZE(PRI)) :: ZZ0, ZZ0H, ZMU,          &
                              ZFH, ZCHSTAR, ZPH, ZCDN, &
                              ZSTA, ZDI, ZVMOD
!-------------------------------------------------------------------------------
!
!*       4.     Surface aerodynamic resistance for heat transfers
!               -------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SURFACE_AERO_COND_1D',0,ZHOOK_HANDLE)
ZZ0(:) = MIN(PZ0(:),PUREF(:)*0.5)
ZZ0H(:) = MIN(ZZ0(:),PZ0H(:))
ZZ0H(:) = MIN(ZZ0H(:),PZREF(:)*0.5)
!
ZMU(:) = MAX( LOG( ZZ0(:)/ZZ0H(:) ), 0.0 )
ZFH(:) = LOG( PUREF(:)/ZZ0(:) )/ LOG( PZREF(:)/ ZZ0H(:) )
!
ZCHSTAR(:) = CHSTAR(ZMU(:))
ZPH(:)     = PH(ZMU(:))
!
! 
ZCDN (:) = (XKARMAN/LOG(PUREF(:)/ZZ0(:)))**2.
ZVMOD(:) = WIND_THRESHOLD(PVMOD(:),PUREF(:))
ZSTA (:) = PRI(:)*ZVMOD(:)*ZVMOD(:)
!
!
WHERE ( PRI < 0.0 )
  ZDI(:)= 1. / ( ZVMOD(:)                                           &
                  +ZCHSTAR(:)*ZCDN(:)*15.                           &
                               *(PZREF(:)/ZZ0H(:))**ZPH(:)        &
                               *ZFH(:) * SQRT(-ZSTA(:))             &
                 )
  PAC(:) = ZCDN(:)*(ZVMOD(:)-15.* ZSTA(:)*ZDI(:))*ZFH(:)

ELSEWHERE
  ZDI(:) = SQRT(ZVMOD(:) * ZVMOD(:) + 5. * ZSTA(:) )
  PAC(:) = ZCDN(:)*ZVMOD(:)/(1.+15.*ZSTA(:)*ZDI(:)  &
           / ZVMOD(:) /ZVMOD(:) /ZVMOD(:) )*ZFH(:)
END WHERE
!
PRA(:) = 1. / PAC(:)
!
PCH(:) = 1. / (PRA(:) * ZVMOD(:))
!
!-------------------------------------------------------------------------------
!
!
!
IF (LHOOK) CALL DR_HOOK('SURFACE_AERO_COND_1D',1,ZHOOK_HANDLE)
CONTAINS
!
!                                              functions used in the calculation
!                                              the terms Ch
  FUNCTION CHSTAR(X)
  REAL, DIMENSION(:), INTENT(IN)     :: X
  REAL, DIMENSION(SIZE(X))           :: CHSTAR
  !
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  IF (LHOOK) CALL DR_HOOK('SURFACE_AERO_COND_1D:CHSTAR',0,ZHOOK_HANDLE)
  CHSTAR = 3.2165 + 4.3431*X + 0.5360*X*X - 0.0781*X*X*X
  !
  IF (LHOOK) CALL DR_HOOK('SURFACE_AERO_COND_1D:CHSTAR',1,ZHOOK_HANDLE)
  END FUNCTION CHSTAR
  !
  !
  FUNCTION PH(X)
  REAL, DIMENSION(:), INTENT(IN)     :: X
  REAL, DIMENSION(SIZE(X))           :: PH
  !
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  IF (LHOOK) CALL DR_HOOK('SURFACE_AERO_COND_1D:PH',0,ZHOOK_HANDLE)
  PH = 0.5802 - 0.1571*X + 0.0327*X*X - 0.0026*X*X*X
  !
  IF (LHOOK) CALL DR_HOOK('SURFACE_AERO_COND_1D:PH',1,ZHOOK_HANDLE)
  END FUNCTION PH                          
!
!-------------------------------------------------------------------------------
!
!
END SUBROUTINE SURFACE_AERO_COND_1D
