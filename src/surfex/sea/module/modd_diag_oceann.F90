!     ######################
      MODULE MODD_DIAG_OCEAN_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################
!
!!****  *MODD_DIAG_OCEAN - declaration of diagnostics for ocean
!!
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	C. Lebeaupin Brossier   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       02/2008
!
!*       0.   DECLARATIONS
!             ------------
!
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE DIAG_OCEAN_t
!------------------------------------------------------------------------------
!
  LOGICAL :: LDIAG_OCEAN                    ! flag for ocean variables
!
!* averaged variables
!
  REAL, POINTER, DIMENSION(:)   :: XTOCMOY  ! mean temperature in CMO (°C)
  REAL, POINTER, DIMENSION(:)   :: XSOCMOY  ! mean salinity in CMO (psu)
  REAL, POINTER, DIMENSION(:)   :: XUOCMOY  ! mean zonal current in CMO (m/s)
  REAL, POINTER, DIMENSION(:)   :: XVOCMOY  ! mean meridian current in CMO (m/s)
  REAL, POINTER, DIMENSION(:)   :: XDOCMOY  ! mean density in CMO (kg/m3)
!------------------------------------------------------------------------------
!

END TYPE DIAG_OCEAN_t

TYPE(DIAG_OCEAN_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: DIAG_OCEAN_MODEL

LOGICAL, POINTER :: LDIAG_OCEAN=>NULL()
REAL, POINTER, DIMENSION(:)   :: XTOCMOY=>NULL()
REAL, POINTER, DIMENSION(:)   :: XSOCMOY=>NULL()
REAL, POINTER, DIMENSION(:)   :: XUOCMOY=>NULL()
REAL, POINTER, DIMENSION(:)   :: XVOCMOY=>NULL()
REAL, POINTER, DIMENSION(:)   :: XDOCMOY=>NULL()


CONTAINS

SUBROUTINE DIAG_OCEAN_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_DIAG_OCEAN_N:DIAG_OCEAN_GOTO_MODEL',0,ZHOOK_HANDLE)
DIAG_OCEAN_MODEL(KFROM)%XTOCMOY=>XTOCMOY
DIAG_OCEAN_MODEL(KFROM)%XSOCMOY=>XSOCMOY
DIAG_OCEAN_MODEL(KFROM)%XUOCMOY=>XUOCMOY
DIAG_OCEAN_MODEL(KFROM)%XVOCMOY=>XVOCMOY
DIAG_OCEAN_MODEL(KFROM)%XDOCMOY=>XDOCMOY

!
! Current model is set to model KTO
LDIAG_OCEAN=>DIAG_OCEAN_MODEL(KTO)%LDIAG_OCEAN
XTOCMOY=>DIAG_OCEAN_MODEL(KTO)%XTOCMOY
XSOCMOY=>DIAG_OCEAN_MODEL(KTO)%XSOCMOY
XUOCMOY=>DIAG_OCEAN_MODEL(KTO)%XUOCMOY
XVOCMOY=>DIAG_OCEAN_MODEL(KTO)%XVOCMOY
XDOCMOY=>DIAG_OCEAN_MODEL(KTO)%XDOCMOY

IF (LHOOK) CALL DR_HOOK('MODD_DIAG_OCEAN_N:DIAG_OCEAN_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_OCEAN_GOTO_MODEL

END MODULE MODD_DIAG_OCEAN_n
