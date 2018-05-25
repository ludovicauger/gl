!     #########
      SUBROUTINE FLAKE_ALBEDO( KI, PDIR_SW   , PSCA_SW , KSW,      &
                               PDIR_ALB  , PSCA_ALB,           &
                               PGLOBAL_SW, PALB                )
!     ##########################################################################
!
!!****  *FLAKE_ALBEDO*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates  albedo and emissivity 
!         
!!    EXTERNAL
!!    --------
!!
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!      
!!    AUTHOR
!!    ------
!!
!!	P. Le Moigne           * Meteo-France *
!!    MODIFICATIONS
!!    -------------
!!
!!      10/2016 by E. Kourzeneva (FMI) : Introduce explicit arrays (othervise problems with arrays of zero length)
!!                                       Introduce lower limit of SW radiation, to avoid a random rezult
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
!
USE MODD_SURF_PAR,     ONLY : XUNDEF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
INTEGER,              INTENT(IN)   :: KI                 ! number of points
INTEGER,              INTENT(IN)   :: KSW                ! number of short-wave spectral bands
!
REAL, DIMENSION(KI,KSW), INTENT(IN)   :: PDIR_SW            ! direct incoming solar radiation
REAL, DIMENSION(KI,KSW), INTENT(IN)   :: PSCA_SW            ! diffuse incoming solar radiation
REAL, DIMENSION(KI,KSW), INTENT(IN)   :: PDIR_ALB           ! direct  albedo
REAL, DIMENSION(KI,KSW), INTENT(IN)   :: PSCA_ALB           ! diffuse albedo

REAL, DIMENSION(KI)  , INTENT(OUT)  :: PGLOBAL_SW         ! global incoming SW rad.
REAL, DIMENSION(KI)  , INTENT(OUT)  :: PALB               ! albedo

!
!-------------------------------------------------------------------------------
!
!*      0.     Local variables
!              ---------------
!
INTEGER                          :: JSWB, JI
REAL      :: ZSW_UP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
!*      1.     surface albedo for each wavelength
!              ----------------------------------
!
IF (LHOOK) CALL DR_HOOK('FLAKE_ALBEDO',0,ZHOOK_HANDLE)
!
!* total shortwave incoming radiation

  DO JI=1,KI

    PGLOBAL_SW(JI) = 0.

  DO JSWB=1,KSW
      PGLOBAL_SW(JI) = PGLOBAL_SW(JI) + (PDIR_SW(JI,JSWB) + PSCA_SW(JI,JSWB))
  END DO
!
!* total shortwave upcoming radiation
!
    ZSW_UP = 0.
  DO JSWB=1,KSW
      ZSW_UP =  ZSW_UP                               &
              + PDIR_ALB(JI,JSWB) * PDIR_SW(JI,JSWB) &
              + PSCA_ALB(JI,JSWB) * PSCA_SW(JI,JSWB)
  END DO

    PALB(JI) = XUNDEF
!ek: here use 0.1 W/m**2 instead of zero, to avoid a random result
    IF(PGLOBAL_SW(JI).GT.0.1) THEN
      PALB(JI) = ZSW_UP / PGLOBAL_SW(JI)
    ELSE
      PALB(JI) = PDIR_ALB(JI,1)
    END IF

  END DO
!
IF (LHOOK) CALL DR_HOOK('FLAKE_ALBEDO',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE FLAKE_ALBEDO
