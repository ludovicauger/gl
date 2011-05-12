!     ######################
MODULE MODD_DIAG_FLAKE_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################
!
!!****  *MODD_DIAG_FLAKE - declaration of diagnostics for FLake model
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
!!	V. Masson   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       01/2004
!!      Modified    01/2006 : sea flux parameterization.
!
!*       0.   DECLARATIONS
!             ------------
!
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE DIAG_FLAKE_t
!------------------------------------------------------------------------------
!
  REAL    :: XDIAG_TSTEP  ! time step for diagnostics writing
!
  INTEGER :: N2M          ! flag for 2 meters (and 10 meters) quantities
  LOGICAL :: L2M_MIN_ZS   ! flag for 2 meters quantities evaluated on
!                         ! the minimum orographyy of the grid      
  LOGICAL :: LSURF_BUDGET ! flag for surface energy budget
  LOGICAL :: LRAD_BUDGET  ! flag for radiative energy budget      
  LOGICAL :: LCOEF        ! flag for transfer coefficients
  LOGICAL :: LSURF_VARS   ! flag for surface variables
!
!* averaged variables
!
  REAL, POINTER, DIMENSION(:)   :: XRI      ! Bulk-Richardson number           (-)
  REAL, POINTER, DIMENSION(:)   :: XCD      ! drag coefficient for wind        (W/s2)
  REAL, POINTER, DIMENSION(:)   :: XCH      ! drag coefficient for heat        (W/s)
  REAL, POINTER, DIMENSION(:)   :: XCE      ! drag coefficient for vapor       (W/s/K)
  REAL, POINTER, DIMENSION(:)   :: XZ0      ! roughness length for momentum    (m)
  REAL, POINTER, DIMENSION(:)   :: XZ0H     ! roughness length for heat        (m)      
  REAL, POINTER, DIMENSION(:)   :: XRN      ! net radiation at surface         (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XH       ! sensible heat flux               (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XLE      ! latent heat flux                 (W/m2) 
  REAL, POINTER, DIMENSION(:)   :: XGFLUX   ! net soil-vegetation flux         (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XT2M     ! air temperature at 2 meters      (K)
  REAL, POINTER, DIMENSION(:)   :: XQ2M     ! air humidity at 2 meters         (kg/kg)
  REAL, POINTER, DIMENSION(:)   :: XHU2M    ! air relative humidity at 2 meters(-)
  REAL, POINTER, DIMENSION(:)   :: XQS      ! air humidity at surface          (kg/kg)
  REAL, POINTER, DIMENSION(:)   :: XZON10M  ! zonal wind at 10 meters          (m/s)
  REAL, POINTER, DIMENSION(:)   :: XMER10M  ! meridian wind at 10 meters       (m/s)
  REAL, POINTER, DIMENSION(:)   :: XLWD     ! downward long wave radiation     (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XLWU     ! upward long wave radiation       (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XSWD     ! downward short wave radiation    (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XSWU     ! upward short wave radiation      (W/m2)
  REAL, POINTER, DIMENSION(:,:) :: XSWBD    ! downward short wave radiation by spectral band   (W/m2)
  REAL, POINTER, DIMENSION(:,:) :: XSWBU    ! upward short wave radiation by spectral band (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XFMU     ! horizontal momentum flux zonal   (m2/s2)
  REAL, POINTER, DIMENSION(:)   :: XFMV     ! horizontal momentum flux meridian (m2/s2)
!------------------------------------------------------------------------------
!

END TYPE DIAG_FLAKE_t

TYPE(DIAG_FLAKE_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: DIAG_FLAKE_MODEL

REAL, POINTER :: XDIAG_TSTEP=>NULL()
INTEGER, POINTER :: N2M=>NULL()
LOGICAL, POINTER :: L2M_MIN_ZS=>NULL()
LOGICAL, POINTER :: LSURF_BUDGET=>NULL()
LOGICAL, POINTER :: LRAD_BUDGET=>NULL()
LOGICAL, POINTER :: LCOEF=>NULL()
LOGICAL, POINTER :: LSURF_VARS=>NULL()
REAL, POINTER, DIMENSION(:)   :: XRI=>NULL()
REAL, POINTER, DIMENSION(:)   :: XCD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XCH=>NULL()
REAL, POINTER, DIMENSION(:)   :: XCE=>NULL()
REAL, POINTER, DIMENSION(:)   :: XZ0=>NULL()
REAL, POINTER, DIMENSION(:)   :: XZ0H=>NULL()
REAL, POINTER, DIMENSION(:)   :: XRN=>NULL()
REAL, POINTER, DIMENSION(:)   :: XH=>NULL()
REAL, POINTER, DIMENSION(:)   :: XLE=>NULL()
REAL, POINTER, DIMENSION(:)   :: XGFLUX=>NULL()
REAL, POINTER, DIMENSION(:)   :: XT2M=>NULL()
REAL, POINTER, DIMENSION(:)   :: XQ2M=>NULL()
REAL, POINTER, DIMENSION(:)   :: XHU2M=>NULL()
REAL, POINTER, DIMENSION(:)   :: XQS=>NULL()
REAL, POINTER, DIMENSION(:)   :: XZON10M=>NULL()
REAL, POINTER, DIMENSION(:)   :: XMER10M=>NULL()
REAL, POINTER, DIMENSION(:)   :: XLWD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XLWU=>NULL()
REAL, POINTER, DIMENSION(:)   :: XSWD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XSWU=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XSWBD=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XSWBU=>NULL()
REAL, POINTER, DIMENSION(:)   :: XFMU=>NULL()
REAL, POINTER, DIMENSION(:)   :: XFMV=>NULL()

CONTAINS

SUBROUTINE DIAG_FLAKE_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_DIAG_FLAKE_N:DIAG_FLAKE_GOTO_MODEL',0,ZHOOK_HANDLE)
DIAG_FLAKE_MODEL(KFROM)%XRI=>XRI
DIAG_FLAKE_MODEL(KFROM)%XCD=>XCD
DIAG_FLAKE_MODEL(KFROM)%XCH=>XCH
DIAG_FLAKE_MODEL(KFROM)%XCE=>XCE
DIAG_FLAKE_MODEL(KFROM)%XZ0=>XZ0
DIAG_FLAKE_MODEL(KFROM)%XZ0H=>XZ0H
DIAG_FLAKE_MODEL(KFROM)%XRN=>XRN
DIAG_FLAKE_MODEL(KFROM)%XH=>XH
DIAG_FLAKE_MODEL(KFROM)%XLE=>XLE
DIAG_FLAKE_MODEL(KFROM)%XGFLUX=>XGFLUX
DIAG_FLAKE_MODEL(KFROM)%XT2M=>XT2M
DIAG_FLAKE_MODEL(KFROM)%XQ2M=>XQ2M
DIAG_FLAKE_MODEL(KFROM)%XHU2M=>XHU2M
DIAG_FLAKE_MODEL(KFROM)%XQS=>XQS
DIAG_FLAKE_MODEL(KFROM)%XZON10M=>XZON10M
DIAG_FLAKE_MODEL(KFROM)%XMER10M=>XMER10M
DIAG_FLAKE_MODEL(KFROM)%XLWD=>XLWD
DIAG_FLAKE_MODEL(KFROM)%XLWU=>XLWU
DIAG_FLAKE_MODEL(KFROM)%XSWD=>XSWD
DIAG_FLAKE_MODEL(KFROM)%XSWU=>XSWU
DIAG_FLAKE_MODEL(KFROM)%XSWBD=>XSWBD
DIAG_FLAKE_MODEL(KFROM)%XSWBU=>XSWBU
DIAG_FLAKE_MODEL(KFROM)%XFMU=>XFMU
DIAG_FLAKE_MODEL(KFROM)%XFMV=>XFMV
!
! Current model is set to model KTO
XDIAG_TSTEP=>DIAG_FLAKE_MODEL(KTO)%XDIAG_TSTEP
N2M=>DIAG_FLAKE_MODEL(KTO)%N2M
L2M_MIN_ZS=>DIAG_FLAKE_MODEL(KTO)%L2M_MIN_ZS
LSURF_BUDGET=>DIAG_FLAKE_MODEL(KTO)%LSURF_BUDGET
LRAD_BUDGET=>DIAG_FLAKE_MODEL(KTO)%LRAD_BUDGET
LCOEF=>DIAG_FLAKE_MODEL(KTO)%LCOEF
LSURF_VARS=>DIAG_FLAKE_MODEL(KTO)%LSURF_VARS
XRI=>DIAG_FLAKE_MODEL(KTO)%XRI
XCD=>DIAG_FLAKE_MODEL(KTO)%XCD
XCH=>DIAG_FLAKE_MODEL(KTO)%XCH
XCE=>DIAG_FLAKE_MODEL(KTO)%XCE
XZ0=>DIAG_FLAKE_MODEL(KTO)%XZ0
XZ0H=>DIAG_FLAKE_MODEL(KTO)%XZ0H
XRN=>DIAG_FLAKE_MODEL(KTO)%XRN
XH=>DIAG_FLAKE_MODEL(KTO)%XH
XLE=>DIAG_FLAKE_MODEL(KTO)%XLE
XGFLUX=>DIAG_FLAKE_MODEL(KTO)%XGFLUX
XT2M=>DIAG_FLAKE_MODEL(KTO)%XT2M
XQ2M=>DIAG_FLAKE_MODEL(KTO)%XQ2M
XHU2M=>DIAG_FLAKE_MODEL(KTO)%XHU2M
XQS=>DIAG_FLAKE_MODEL(KTO)%XQS
XZON10M=>DIAG_FLAKE_MODEL(KTO)%XZON10M
XMER10M=>DIAG_FLAKE_MODEL(KTO)%XMER10M
XLWD=>DIAG_FLAKE_MODEL(KTO)%XLWD
XLWU=>DIAG_FLAKE_MODEL(KTO)%XLWU
XSWD=>DIAG_FLAKE_MODEL(KTO)%XSWD
XSWU=>DIAG_FLAKE_MODEL(KTO)%XSWU
XSWBD=>DIAG_FLAKE_MODEL(KTO)%XSWBD
XSWBU=>DIAG_FLAKE_MODEL(KTO)%XSWBU
XFMU=>DIAG_FLAKE_MODEL(KTO)%XFMU
XFMV=>DIAG_FLAKE_MODEL(KTO)%XFMV

IF (LHOOK) CALL DR_HOOK('MODD_DIAG_FLAKE_N:DIAG_FLAKE_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_FLAKE_GOTO_MODEL

END MODULE MODD_DIAG_FLAKE_n
