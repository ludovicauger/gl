!######################
MODULE MODD_DIAG_ISBA_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!######################
!
!!****  *MODD_DIAG_ISBA - declaration of diagnostics for ISBA scheme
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

TYPE DIAG_ISBA_t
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
  LOGICAL :: LPGD         ! flag for writing of PGD files
  LOGICAL :: LPGD_FIX     ! flag for writing of PGD files for time
!                           invariant field
!
!* variables for each patch
!
  REAL, POINTER, DIMENSION(:,:) :: XRI     ! Bulk-Richardson number           (-)
  REAL, POINTER, DIMENSION(:,:) :: XCD     ! drag coefficient for wind        (W/s2)
  REAL, POINTER, DIMENSION(:,:) :: XCH     ! drag coefficient for heat        (W/s)
  REAL, POINTER, DIMENSION(:,:) :: XCE     ! drag coefficient for vapor       (W/s/K)
  REAL, POINTER, DIMENSION(:,:) :: XRN     ! net radiation at surface         (W/m2)
  REAL, POINTER, DIMENSION(:,:) :: XH      ! sensible heat flux               (W/m2)
  REAL, POINTER, DIMENSION(:,:) :: XLE     ! latent heat flux                 (W/m2) 
  REAL, POINTER, DIMENSION(:,:) :: XGFLUX  ! net soil-vegetation flux         (W/m2)
  REAL, POINTER, DIMENSION(:,:) :: XT2M    ! temperature at 2 meters          (K)
  REAL, POINTER, DIMENSION(:,:) :: XQ2M    ! humidity    at 2 meters          (kg/kg)
  REAL, POINTER, DIMENSION(:,:) :: XHU2M   ! relative humidity at 2 meters    (-)
  REAL, POINTER, DIMENSION(:,:) :: XQS     ! humidity at surface              (kg/kg)
  REAL, POINTER, DIMENSION(:,:) :: XZON10M ! zonal wind at 10 meters          (m/s)
  REAL, POINTER, DIMENSION(:,:) :: XMER10M ! meridian wind at 10 meters       (m/s)
  REAL, POINTER, DIMENSION(:,:) :: XLWD    ! downward long wave radiation     (W/m2)
  REAL, POINTER, DIMENSION(:,:) :: XLWU    ! upward long wave radiation       (W/m2)
  REAL, POINTER, DIMENSION(:,:) :: XSWD    ! downward short wave radiation    (W/m2)
  REAL, POINTER, DIMENSION(:,:) :: XSWU    ! upward short wave radiation      (W/m2)
  REAL, POINTER, DIMENSION(:,:,:) :: XSWBD ! downward short wave radiation by spectral band   (W/m2)
  REAL, POINTER, DIMENSION(:,:,:) :: XSWBU ! upward short wave radiation by spectral band (W/m2)
  REAL, POINTER, DIMENSION(:,:) :: XFMU    ! horizontal momentum flux zonal   (m2/s2)
  REAL, POINTER, DIMENSION(:,:) :: XFMV    ! horizontal momentum flux meridian (m2/s2)             
  !      
  REAL, POINTER, DIMENSION(:,:) :: XZ0_WITH_SNOW  ! roughness length for momentum
                                                  ! for vegetation and snow    (m)
  REAL, POINTER, DIMENSION(:,:) :: XZ0H_WITH_SNOW ! roughness length for heat
                                                  ! for vegetation and snow    (m)
  REAL, POINTER, DIMENSION(:,:) :: XZ0EFF         ! effective roughness length for heat
                                                  ! for vegetation and snow    (m)
!
!* averaged variables
!
  REAL, POINTER, DIMENSION(:)   :: XAVG_RI       ! Bulk-Richardson number           (-)
  REAL, POINTER, DIMENSION(:)   :: XAVG_CD       ! drag coefficient for wind        (W/s2)
  REAL, POINTER, DIMENSION(:)   :: XAVG_CH       ! drag coefficient for heat        (W/s)
  REAL, POINTER, DIMENSION(:)   :: XAVG_CE       ! drag coefficient for vapor       (W/s/K)
  REAL, POINTER, DIMENSION(:)   :: XAVG_RN       ! net radiation at surface         (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XAVG_H        ! sensible heat flux               (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XAVG_LE       ! latent heat flux                 (W/m2) 
  REAL, POINTER, DIMENSION(:)   :: XAVG_GFLUX    ! net soil-vegetation flux         (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XAVG_T2M      ! temperature at 2 meters          (K)
  REAL, POINTER, DIMENSION(:)   :: XAVG_Q2M      ! humidity    at 2 meters          (kg/kg)
  REAL, POINTER, DIMENSION(:)   :: XAVG_HU2M     ! relative humidity at 2 meters    (-)
  REAL, POINTER, DIMENSION(:)   :: XAVG_QS       ! humidity at surface              (kg/kg)
  REAL, POINTER, DIMENSION(:)   :: XAVG_ZON10M   ! zonal wind at 10 meters          (m/s)
  REAL, POINTER, DIMENSION(:)   :: XAVG_MER10M   ! meridian wind at 10 meters       (m/s)
  REAL, POINTER, DIMENSION(:)   :: XAVG_LWD      ! downward long wave radiation     (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XAVG_LWU      ! upward long wave radiation       (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XAVG_SWD      ! downward short wave radiation    (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XAVG_SWU      ! upward short wave radiation      (W/m2)
  REAL, POINTER, DIMENSION(:,:) :: XAVG_SWBD     ! downward short wave radiation by spectral band   (W/m2)
  REAL, POINTER, DIMENSION(:,:) :: XAVG_SWBU     ! upward short wave radiation by spectral band (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XAVG_FMU      ! horizontal momentum flux zonal   (m2/s2)
  REAL, POINTER, DIMENSION(:)   :: XAVG_FMV      ! horizontal momentum flux meridian (m2/s2)             
  !                                                
  REAL, POINTER, DIMENSION(:)   :: XAVG_Z0       ! roughness length for momentum
                                                 ! for vegetation and snow    (m)
  REAL, POINTER, DIMENSION(:)   :: XAVG_Z0H      ! roughness length for heat
                                                 ! for vegetation and snow    (m)
  REAL, POINTER, DIMENSION(:)   :: XAVG_Z0EFF    ! effective roughness length for heat
                                                 ! for vegetation and snow    (m)
!------------------------------------------------------------------------------
!

END TYPE DIAG_ISBA_t

TYPE(DIAG_ISBA_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: DIAG_ISBA_MODEL

REAL, POINTER :: XDIAG_TSTEP=>NULL()
INTEGER, POINTER :: N2M=>NULL()
LOGICAL, POINTER :: L2M_MIN_ZS=>NULL()
LOGICAL, POINTER :: LSURF_BUDGET=>NULL()
LOGICAL, POINTER :: LRAD_BUDGET=>NULL()
LOGICAL, POINTER :: LCOEF=>NULL()
LOGICAL, POINTER :: LSURF_VARS=>NULL()
LOGICAL, POINTER :: LPGD=>NULL()
LOGICAL, POINTER :: LPGD_FIX=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XRI=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XCD=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XCH=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XCE=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XRN=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XH=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XLE=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XGFLUX=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XT2M=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XQ2M=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XHU2M=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XQS=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XZON10M=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XMER10M=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XLWD=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XLWU=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XSWD=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XSWU=>NULL()
REAL, POINTER, DIMENSION(:,:,:) :: XSWBD=>NULL()
REAL, POINTER, DIMENSION(:,:,:) :: XSWBU=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XFMU=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XFMV=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XZ0_WITH_SNOW=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XZ0H_WITH_SNOW=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XZ0EFF=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_RI=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_CD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_CH=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_CE=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_RN=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_H=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_LE=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_GFLUX=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_T2M=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_Q2M=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_HU2M=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_QS=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_ZON10M=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_MER10M=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_LWD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_LWU=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_SWD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_SWU=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XAVG_SWBD=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XAVG_SWBU=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_FMU=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_FMV=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_Z0=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_Z0H=>NULL()
REAL, POINTER, DIMENSION(:)   :: XAVG_Z0EFF=>NULL()

CONTAINS

SUBROUTINE DIAG_ISBA_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_DIAG_ISBA_N:DIAG_ISBA_GOTO_MODEL',0,ZHOOK_HANDLE)
DIAG_ISBA_MODEL(KFROM)%XRI=>XRI
DIAG_ISBA_MODEL(KFROM)%XCD=>XCD
DIAG_ISBA_MODEL(KFROM)%XCH=>XCH
DIAG_ISBA_MODEL(KFROM)%XCE=>XCE
DIAG_ISBA_MODEL(KFROM)%XRN=>XRN
DIAG_ISBA_MODEL(KFROM)%XH=>XH
DIAG_ISBA_MODEL(KFROM)%XLE=>XLE
DIAG_ISBA_MODEL(KFROM)%XGFLUX=>XGFLUX
DIAG_ISBA_MODEL(KFROM)%XT2M=>XT2M
DIAG_ISBA_MODEL(KFROM)%XQ2M=>XQ2M
DIAG_ISBA_MODEL(KFROM)%XHU2M=>XHU2M
DIAG_ISBA_MODEL(KFROM)%XQS=>XQS
DIAG_ISBA_MODEL(KFROM)%XZON10M=>XZON10M
DIAG_ISBA_MODEL(KFROM)%XMER10M=>XMER10M
DIAG_ISBA_MODEL(KFROM)%XLWD=>XLWD
DIAG_ISBA_MODEL(KFROM)%XLWU=>XLWU
DIAG_ISBA_MODEL(KFROM)%XSWD=>XSWD
DIAG_ISBA_MODEL(KFROM)%XSWU=>XSWU
DIAG_ISBA_MODEL(KFROM)%XSWBD=>XSWBD
DIAG_ISBA_MODEL(KFROM)%XSWBU=>XSWBU
DIAG_ISBA_MODEL(KFROM)%XFMU=>XFMU
DIAG_ISBA_MODEL(KFROM)%XFMV=>XFMV
DIAG_ISBA_MODEL(KFROM)%XZ0_WITH_SNOW=>XZ0_WITH_SNOW
DIAG_ISBA_MODEL(KFROM)%XZ0H_WITH_SNOW=>XZ0H_WITH_SNOW
DIAG_ISBA_MODEL(KFROM)%XZ0EFF=>XZ0EFF
DIAG_ISBA_MODEL(KFROM)%XAVG_RI=>XAVG_RI
DIAG_ISBA_MODEL(KFROM)%XAVG_CD=>XAVG_CD
DIAG_ISBA_MODEL(KFROM)%XAVG_CH=>XAVG_CH
DIAG_ISBA_MODEL(KFROM)%XAVG_CE=>XAVG_CE
DIAG_ISBA_MODEL(KFROM)%XAVG_RN=>XAVG_RN
DIAG_ISBA_MODEL(KFROM)%XAVG_H=>XAVG_H
DIAG_ISBA_MODEL(KFROM)%XAVG_LE=>XAVG_LE
DIAG_ISBA_MODEL(KFROM)%XAVG_GFLUX=>XAVG_GFLUX
DIAG_ISBA_MODEL(KFROM)%XAVG_T2M=>XAVG_T2M
DIAG_ISBA_MODEL(KFROM)%XAVG_Q2M=>XAVG_Q2M
DIAG_ISBA_MODEL(KFROM)%XAVG_HU2M=>XAVG_HU2M
DIAG_ISBA_MODEL(KFROM)%XAVG_QS=>XAVG_QS
DIAG_ISBA_MODEL(KFROM)%XAVG_ZON10M=>XAVG_ZON10M
DIAG_ISBA_MODEL(KFROM)%XAVG_MER10M=>XAVG_MER10M
DIAG_ISBA_MODEL(KFROM)%XAVG_LWD=>XAVG_LWD
DIAG_ISBA_MODEL(KFROM)%XAVG_LWU=>XAVG_LWU
DIAG_ISBA_MODEL(KFROM)%XAVG_SWD=>XAVG_SWD
DIAG_ISBA_MODEL(KFROM)%XAVG_SWU=>XAVG_SWU
DIAG_ISBA_MODEL(KFROM)%XAVG_SWBD=>XAVG_SWBD
DIAG_ISBA_MODEL(KFROM)%XAVG_SWBU=>XAVG_SWBU
DIAG_ISBA_MODEL(KFROM)%XAVG_FMU=>XAVG_FMU
DIAG_ISBA_MODEL(KFROM)%XAVG_FMV=>XAVG_FMV
DIAG_ISBA_MODEL(KFROM)%XAVG_Z0=>XAVG_Z0
DIAG_ISBA_MODEL(KFROM)%XAVG_Z0H=>XAVG_Z0H
DIAG_ISBA_MODEL(KFROM)%XAVG_Z0EFF=>XAVG_Z0EFF
!
! Current model is set to model KTO
XDIAG_TSTEP=>DIAG_ISBA_MODEL(KTO)%XDIAG_TSTEP
N2M=>DIAG_ISBA_MODEL(KTO)%N2M
L2M_MIN_ZS=>DIAG_ISBA_MODEL(KTO)%L2M_MIN_ZS
LSURF_BUDGET=>DIAG_ISBA_MODEL(KTO)%LSURF_BUDGET
LRAD_BUDGET=>DIAG_ISBA_MODEL(KTO)%LRAD_BUDGET
LCOEF=>DIAG_ISBA_MODEL(KTO)%LCOEF
LSURF_VARS=>DIAG_ISBA_MODEL(KTO)%LSURF_VARS
LPGD=>DIAG_ISBA_MODEL(KTO)%LPGD
LPGD_FIX=>DIAG_ISBA_MODEL(KTO)%LPGD_FIX
XRI=>DIAG_ISBA_MODEL(KTO)%XRI
XCD=>DIAG_ISBA_MODEL(KTO)%XCD
XCH=>DIAG_ISBA_MODEL(KTO)%XCH
XCE=>DIAG_ISBA_MODEL(KTO)%XCE
XRN=>DIAG_ISBA_MODEL(KTO)%XRN
XH=>DIAG_ISBA_MODEL(KTO)%XH
XLE=>DIAG_ISBA_MODEL(KTO)%XLE
XGFLUX=>DIAG_ISBA_MODEL(KTO)%XGFLUX
XT2M=>DIAG_ISBA_MODEL(KTO)%XT2M
XQ2M=>DIAG_ISBA_MODEL(KTO)%XQ2M
XHU2M=>DIAG_ISBA_MODEL(KTO)%XHU2M
XQS=>DIAG_ISBA_MODEL(KTO)%XQS
XZON10M=>DIAG_ISBA_MODEL(KTO)%XZON10M
XMER10M=>DIAG_ISBA_MODEL(KTO)%XMER10M
XLWD=>DIAG_ISBA_MODEL(KTO)%XLWD
XLWU=>DIAG_ISBA_MODEL(KTO)%XLWU
XSWD=>DIAG_ISBA_MODEL(KTO)%XSWD
XSWU=>DIAG_ISBA_MODEL(KTO)%XSWU
XSWBD=>DIAG_ISBA_MODEL(KTO)%XSWBD
XSWBU=>DIAG_ISBA_MODEL(KTO)%XSWBU
XFMU=>DIAG_ISBA_MODEL(KTO)%XFMU
XFMV=>DIAG_ISBA_MODEL(KTO)%XFMV
XZ0_WITH_SNOW=>DIAG_ISBA_MODEL(KTO)%XZ0_WITH_SNOW
XZ0H_WITH_SNOW=>DIAG_ISBA_MODEL(KTO)%XZ0H_WITH_SNOW
XZ0EFF=>DIAG_ISBA_MODEL(KTO)%XZ0EFF
XAVG_RI=>DIAG_ISBA_MODEL(KTO)%XAVG_RI
XAVG_CD=>DIAG_ISBA_MODEL(KTO)%XAVG_CD
XAVG_CH=>DIAG_ISBA_MODEL(KTO)%XAVG_CH
XAVG_CE=>DIAG_ISBA_MODEL(KTO)%XAVG_CE
XAVG_RN=>DIAG_ISBA_MODEL(KTO)%XAVG_RN
XAVG_H=>DIAG_ISBA_MODEL(KTO)%XAVG_H
XAVG_LE=>DIAG_ISBA_MODEL(KTO)%XAVG_LE
XAVG_GFLUX=>DIAG_ISBA_MODEL(KTO)%XAVG_GFLUX
XAVG_T2M=>DIAG_ISBA_MODEL(KTO)%XAVG_T2M
XAVG_Q2M=>DIAG_ISBA_MODEL(KTO)%XAVG_Q2M
XAVG_HU2M=>DIAG_ISBA_MODEL(KTO)%XAVG_HU2M
XAVG_QS=>DIAG_ISBA_MODEL(KTO)%XAVG_QS
XAVG_ZON10M=>DIAG_ISBA_MODEL(KTO)%XAVG_ZON10M
XAVG_MER10M=>DIAG_ISBA_MODEL(KTO)%XAVG_MER10M
XAVG_LWD=>DIAG_ISBA_MODEL(KTO)%XAVG_LWD
XAVG_LWU=>DIAG_ISBA_MODEL(KTO)%XAVG_LWU
XAVG_SWD=>DIAG_ISBA_MODEL(KTO)%XAVG_SWD
XAVG_SWU=>DIAG_ISBA_MODEL(KTO)%XAVG_SWU
XAVG_SWBD=>DIAG_ISBA_MODEL(KTO)%XAVG_SWBD
XAVG_SWBU=>DIAG_ISBA_MODEL(KTO)%XAVG_SWBU
XAVG_FMU=>DIAG_ISBA_MODEL(KTO)%XAVG_FMU
XAVG_FMV=>DIAG_ISBA_MODEL(KTO)%XAVG_FMV
XAVG_Z0=>DIAG_ISBA_MODEL(KTO)%XAVG_Z0
XAVG_Z0H=>DIAG_ISBA_MODEL(KTO)%XAVG_Z0H
XAVG_Z0EFF=>DIAG_ISBA_MODEL(KTO)%XAVG_Z0EFF

IF (LHOOK) CALL DR_HOOK('MODD_DIAG_ISBA_N:DIAG_ISBA_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_ISBA_GOTO_MODEL

END MODULE MODD_DIAG_ISBA_n
