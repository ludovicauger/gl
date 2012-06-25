!     ######################
      MODULE MODD_DIAG_IDEAL_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################
!
!!****  *MODD_DIAG_IDEAL - declaration of diagnostics for IDEAL scheme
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
!!	P. Le Moigne   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       04/2009
!
!*       0.   DECLARATIONS
!             ------------
!
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE DIAG_IDEAL_t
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
  REAL, POINTER, DIMENSION(:)   :: XHU2M    ! relative humidity at 2 meters    (-)
  REAL, POINTER, DIMENSION(:)   :: XQS      ! humidity at surface              (kg/kg)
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

END TYPE DIAG_IDEAL_t

TYPE(DIAG_IDEAL_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: DIAG_IDEAL_MODEL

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

SUBROUTINE DIAG_IDEAL_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_DIAG_IDEAL_N:DIAG_IDEAL_GOTO_MODEL',0,ZHOOK_HANDLE)
DIAG_IDEAL_MODEL(KFROM)%XRI=>XRI
DIAG_IDEAL_MODEL(KFROM)%XCD=>XCD
DIAG_IDEAL_MODEL(KFROM)%XCH=>XCH
DIAG_IDEAL_MODEL(KFROM)%XCE=>XCE
DIAG_IDEAL_MODEL(KFROM)%XZ0=>XZ0
DIAG_IDEAL_MODEL(KFROM)%XZ0H=>XZ0H
DIAG_IDEAL_MODEL(KFROM)%XRN=>XRN
DIAG_IDEAL_MODEL(KFROM)%XH=>XH
DIAG_IDEAL_MODEL(KFROM)%XLE=>XLE
DIAG_IDEAL_MODEL(KFROM)%XGFLUX=>XGFLUX
DIAG_IDEAL_MODEL(KFROM)%XT2M=>XT2M
DIAG_IDEAL_MODEL(KFROM)%XQ2M=>XQ2M
DIAG_IDEAL_MODEL(KFROM)%XHU2M=>XHU2M
DIAG_IDEAL_MODEL(KFROM)%XQS=>XQS
DIAG_IDEAL_MODEL(KFROM)%XZON10M=>XZON10M
DIAG_IDEAL_MODEL(KFROM)%XMER10M=>XMER10M
DIAG_IDEAL_MODEL(KFROM)%XLWD=>XLWD
DIAG_IDEAL_MODEL(KFROM)%XLWU=>XLWU
DIAG_IDEAL_MODEL(KFROM)%XSWD=>XSWD
DIAG_IDEAL_MODEL(KFROM)%XSWU=>XSWU
DIAG_IDEAL_MODEL(KFROM)%XSWBD=>XSWBD
DIAG_IDEAL_MODEL(KFROM)%XSWBU=>XSWBU
DIAG_IDEAL_MODEL(KFROM)%XFMU=>XFMU
DIAG_IDEAL_MODEL(KFROM)%XFMV=>XFMV
!
! Current model is set to model KTO
XDIAG_TSTEP=>DIAG_IDEAL_MODEL(KTO)%XDIAG_TSTEP
N2M=>DIAG_IDEAL_MODEL(KTO)%N2M
L2M_MIN_ZS=>DIAG_IDEAL_MODEL(KTO)%L2M_MIN_ZS
LSURF_BUDGET=>DIAG_IDEAL_MODEL(KTO)%LSURF_BUDGET
LRAD_BUDGET=>DIAG_IDEAL_MODEL(KTO)%LRAD_BUDGET
LCOEF=>DIAG_IDEAL_MODEL(KTO)%LCOEF
LSURF_VARS=>DIAG_IDEAL_MODEL(KTO)%LSURF_VARS
XRI=>DIAG_IDEAL_MODEL(KTO)%XRI
XCD=>DIAG_IDEAL_MODEL(KTO)%XCD
XCH=>DIAG_IDEAL_MODEL(KTO)%XCH
XCE=>DIAG_IDEAL_MODEL(KTO)%XCE
XZ0=>DIAG_IDEAL_MODEL(KTO)%XZ0
XZ0H=>DIAG_IDEAL_MODEL(KTO)%XZ0H
XRN=>DIAG_IDEAL_MODEL(KTO)%XRN
XH=>DIAG_IDEAL_MODEL(KTO)%XH
XLE=>DIAG_IDEAL_MODEL(KTO)%XLE
XGFLUX=>DIAG_IDEAL_MODEL(KTO)%XGFLUX
XT2M=>DIAG_IDEAL_MODEL(KTO)%XT2M
XQ2M=>DIAG_IDEAL_MODEL(KTO)%XQ2M
XHU2M=>DIAG_IDEAL_MODEL(KTO)%XHU2M
XQS=>DIAG_IDEAL_MODEL(KTO)%XQS
XZON10M=>DIAG_IDEAL_MODEL(KTO)%XZON10M
XMER10M=>DIAG_IDEAL_MODEL(KTO)%XMER10M
XLWD=>DIAG_IDEAL_MODEL(KTO)%XLWD
XLWU=>DIAG_IDEAL_MODEL(KTO)%XLWU
XSWD=>DIAG_IDEAL_MODEL(KTO)%XSWD
XSWU=>DIAG_IDEAL_MODEL(KTO)%XSWU
XSWBD=>DIAG_IDEAL_MODEL(KTO)%XSWBD
XSWBU=>DIAG_IDEAL_MODEL(KTO)%XSWBU
XFMU=>DIAG_IDEAL_MODEL(KTO)%XFMU
XFMV=>DIAG_IDEAL_MODEL(KTO)%XFMV

IF (LHOOK) CALL DR_HOOK('MODD_DIAG_IDEAL_N:DIAG_IDEAL_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_IDEAL_GOTO_MODEL

END MODULE MODD_DIAG_IDEAL_n
