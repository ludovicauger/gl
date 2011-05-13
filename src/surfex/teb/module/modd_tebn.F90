!     ################
      MODULE MODD_TEB_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ################
!
!!****  *MODD_TEB_n - declaration of surface parameters for urban surface
!!
!!    PURPOSE
!!    -------
!     Declaration of surface parameters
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
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_TYPE_SNOW
USE MODD_TYPE_DATE_SURF
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE TEB_t
! TEB scheme option
!
LOGICAL                        :: LCANOPY ! T: SBL scheme within the canopy
!                                         ! F: no atmospheric layers below forcing level      
!
CHARACTER(LEN=6)               :: CZ0H    ! TEB option for z0h roof & road
!                                         ! 'MASC95' : Mascart et al 1995
!                                         ! 'BRUT82' : Brustaert     1982
!                                         ! 'KAND07' : Kanda         2007
!
! type of initialization of vegetation: from cover types (ecoclimap) or parameters prescribed
!
  LOGICAL                        :: LECOCLIMAP ! T: parameters computed from ecoclimap
!                                              ! F: they are read in the file
!
! General surface: 
!
  REAL, POINTER, DIMENSION(:)   :: XZS           ! orography                        (m)
  REAL, POINTER, DIMENSION(:,:) :: XCOVER        ! fraction of each ecosystem       (-)
  LOGICAL, POINTER, DIMENSION(:):: LCOVER        ! GCOVER(i)=T --> ith cover field is not 0.
!
! Number of layers
!
  INTEGER                           :: NROOF_LAYER   ! number of layers in roofs
  INTEGER                           :: NROAD_LAYER   ! number of layers in roads
  INTEGER                           :: NWALL_LAYER   ! number of layers in walls
!
! Geometric Parameters:
!
  REAL, POINTER, DIMENSION(:)   :: XBLD          ! fraction of buildings            (-)
  REAL, POINTER, DIMENSION(:)   :: XCAN_HW_RATIO ! canyon    h/W                    (-)
  REAL, POINTER, DIMENSION(:)   :: XBLD_HEIGHT   ! buildings height 'h'             (m)
  REAL, POINTER, DIMENSION(:)   :: XWALL_O_HOR   ! wall surf. / hor. surf.          (-)
  REAL, POINTER, DIMENSION(:)   :: XZ0_TOWN      ! roughness length for momentum    (m)
  REAL, POINTER, DIMENSION(:)   :: XSVF_ROAD     ! road sky view factor             (-)
  REAL, POINTER, DIMENSION(:)   :: XSVF_WALL     ! wall sky view factor             (-)
!
! Roof parameters
!
  REAL, POINTER, DIMENSION(:)   :: XALB_ROOF     ! roof albedo                      (-)
  REAL, POINTER, DIMENSION(:)   :: XEMIS_ROOF    ! roof emissivity                  (-)
  REAL, POINTER, DIMENSION(:,:) :: XHC_ROOF      ! roof layers heat capacity        (J/K/m3)
  REAL, POINTER, DIMENSION(:,:) :: XTC_ROOF      ! roof layers thermal conductivity (W/K/m)
  REAL, POINTER, DIMENSION(:,:) :: XD_ROOF       ! depth of roof layers             (m)
!
!
! Road parameters
!
  REAL, POINTER, DIMENSION(:)   :: XALB_ROAD     ! road albedo                      (-)
  REAL, POINTER, DIMENSION(:)   :: XEMIS_ROAD    ! road emissivity                  (-)
  REAL, POINTER, DIMENSION(:,:) :: XHC_ROAD      ! road layers heat capacity        (J/K/m3)
  REAL, POINTER, DIMENSION(:,:) :: XTC_ROAD      ! road layers thermal conductivity (W/K/m)
  REAL, POINTER, DIMENSION(:,:) :: XD_ROAD       ! depth of road layers             (m)
!
! Wall parameters
!
  REAL, POINTER, DIMENSION(:)   :: XALB_WALL     ! wall albedo                      (-)
  REAL, POINTER, DIMENSION(:)   :: XEMIS_WALL    ! wall emissivity                  (-)
  REAL, POINTER, DIMENSION(:,:) :: XHC_WALL      ! wall layers heat capacity        (J/K/m3)
  REAL, POINTER, DIMENSION(:,:) :: XTC_WALL      ! wall layers thermal conductivity (W/K/m)
  REAL, POINTER, DIMENSION(:,:) :: XD_WALL       ! depth of wall layers             (m)
!
! anthropogenic fluxes
!
  REAL, POINTER, DIMENSION(:)   :: XH_TRAFFIC    ! anthropogenic sensible
!                                                  ! heat fluxes due to traffic       (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XLE_TRAFFIC   ! anthropogenic latent
!                                                  ! heat fluxes due to traffic       (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XH_INDUSTRY   ! anthropogenic sensible                   
!                                                  ! heat fluxes due to factories     (W/m2)
  REAL, POINTER, DIMENSION(:)   :: XLE_INDUSTRY  ! anthropogenic latent
!                                                  ! heat fluxes due to factories     (W/m2)
!
! temperatures for boundary conditions
!
  REAL, POINTER, DIMENSION(:)   :: XTI_BLD       ! building interior temperature    (K)
  REAL, POINTER, DIMENSION(:)   :: XTI_ROAD      ! road interior temperature        (K)
!
! Prognostic variables:
!
  REAL, POINTER, DIMENSION(:)   :: XWS_ROOF      ! roof water reservoir             (kg/m2)
  REAL, POINTER, DIMENSION(:)   :: XWS_ROAD      ! road water reservoir             (kg/m2)
  REAL, POINTER, DIMENSION(:,:) :: XT_ROOF       ! roof layer temperatures          (K)
  REAL, POINTER, DIMENSION(:,:) :: XT_ROAD       ! road layer temperatures          (K)
  REAL, POINTER, DIMENSION(:,:) :: XT_WALL       ! wall layer temperatures          (K)
!
! Semi-prognostic variables:
!
  REAL, POINTER, DIMENSION(:)   :: XT_CANYON     ! canyon air temperature           (K)
  REAL, POINTER, DIMENSION(:)   :: XQ_CANYON     ! canyon air specific humidity     (kg/kg)
!
!
! Prognostic snow:
!
  TYPE(SURF_SNOW)                 :: TSNOW_ROOF      ! snow state on roofs: 
!                                                  ! scheme type/option               (-)
!                                                  ! number of layers                 (-)
!                                                  ! snow (& liq. water) content      (kg/m2)
!                                                  ! heat content                     (J/m2)
!                                                  ! temperature                      (K)
!                                                  ! density                          (kg m-3)
  TYPE(SURF_SNOW)                 :: TSNOW_ROAD      ! snow state on roads: 
!                                                  ! scheme type/option               (-)
!                                                  ! number of layers                 (-)
!                                                  ! snow (& liq. water) content      (kg/m2)
!                                                  ! heat content                     (J/m2)
!                                                  ! temperature                      (K)
!                                                  ! density                          (kg m-3)
!
!
!
!
! Date:
!
  TYPE (DATE_TIME)                  :: TTIME         ! current date and time
!
! Time-step:
!
  REAL                              :: XTSTEP        ! time step for TEB
!
  REAL                              :: XOUT_TSTEP    ! TEB output writing time step
!
END TYPE TEB_t

TYPE(TEB_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: TEB_MODEL

LOGICAL, POINTER :: LCANOPY=>NULL()
CHARACTER(LEN=6), POINTER :: CZ0H=>NULL()
LOGICAL, POINTER :: LECOCLIMAP=>NULL()
REAL, POINTER, DIMENSION(:)   :: XZS=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XCOVER=>NULL()
LOGICAL, POINTER, DIMENSION(:):: LCOVER=>NULL()
INTEGER, POINTER :: NROOF_LAYER=>NULL()
INTEGER, POINTER :: NROAD_LAYER=>NULL()
INTEGER, POINTER :: NWALL_LAYER=>NULL()
REAL, POINTER, DIMENSION(:)   :: XBLD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XCAN_HW_RATIO=>NULL()
REAL, POINTER, DIMENSION(:)   :: XBLD_HEIGHT=>NULL()
REAL, POINTER, DIMENSION(:)   :: XWALL_O_HOR=>NULL()
REAL, POINTER, DIMENSION(:)   :: XZ0_TOWN=>NULL()
REAL, POINTER, DIMENSION(:)   :: XSVF_ROAD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XSVF_WALL=>NULL()
REAL, POINTER, DIMENSION(:)   :: XALB_ROOF=>NULL()
REAL, POINTER, DIMENSION(:)   :: XEMIS_ROOF=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XHC_ROOF=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XTC_ROOF=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XD_ROOF=>NULL()
REAL, POINTER, DIMENSION(:)   :: XALB_ROAD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XEMIS_ROAD=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XHC_ROAD=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XTC_ROAD=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XD_ROAD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XALB_WALL=>NULL()
REAL, POINTER, DIMENSION(:)   :: XEMIS_WALL=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XHC_WALL=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XTC_WALL=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XD_WALL=>NULL()
REAL, POINTER, DIMENSION(:)   :: XH_TRAFFIC=>NULL()
REAL, POINTER, DIMENSION(:)   :: XLE_TRAFFIC=>NULL()
REAL, POINTER, DIMENSION(:)   :: XH_INDUSTRY=>NULL()
REAL, POINTER, DIMENSION(:)   :: XLE_INDUSTRY=>NULL()
REAL, POINTER, DIMENSION(:)   :: XTI_BLD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XTI_ROAD=>NULL()
REAL, POINTER, DIMENSION(:)   :: XWS_ROOF=>NULL()
REAL, POINTER, DIMENSION(:)   :: XWS_ROAD=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XT_ROOF=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XT_ROAD=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XT_WALL=>NULL()
REAL, POINTER, DIMENSION(:)   :: XT_CANYON=>NULL()
REAL, POINTER, DIMENSION(:)   :: XQ_CANYON=>NULL()
TYPE(SURF_SNOW), POINTER :: TSNOW_ROOF=>NULL()
TYPE(SURF_SNOW), POINTER :: TSNOW_ROAD=>NULL()
TYPE (DATE_TIME), POINTER :: TTIME=>NULL()
REAL, POINTER :: XTSTEP=>NULL()
REAL, POINTER :: XOUT_TSTEP=>NULL()

CONTAINS

SUBROUTINE TEB_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_TEB_N:TEB_GOTO_MODEL',0,ZHOOK_HANDLE)
TEB_MODEL(KFROM)%XZS=>XZS
TEB_MODEL(KFROM)%XCOVER=>XCOVER
TEB_MODEL(KFROM)%LCOVER=>LCOVER
TEB_MODEL(KFROM)%XBLD=>XBLD
TEB_MODEL(KFROM)%XCAN_HW_RATIO=>XCAN_HW_RATIO
TEB_MODEL(KFROM)%XBLD_HEIGHT=>XBLD_HEIGHT
TEB_MODEL(KFROM)%XWALL_O_HOR=>XWALL_O_HOR
TEB_MODEL(KFROM)%XZ0_TOWN=>XZ0_TOWN
TEB_MODEL(KFROM)%XSVF_ROAD=>XSVF_ROAD
TEB_MODEL(KFROM)%XSVF_WALL=>XSVF_WALL
TEB_MODEL(KFROM)%XALB_ROOF=>XALB_ROOF
TEB_MODEL(KFROM)%XEMIS_ROOF=>XEMIS_ROOF
TEB_MODEL(KFROM)%XHC_ROOF=>XHC_ROOF
TEB_MODEL(KFROM)%XTC_ROOF=>XTC_ROOF
TEB_MODEL(KFROM)%XD_ROOF=>XD_ROOF
TEB_MODEL(KFROM)%XALB_ROAD=>XALB_ROAD
TEB_MODEL(KFROM)%XEMIS_ROAD=>XEMIS_ROAD
TEB_MODEL(KFROM)%XHC_ROAD=>XHC_ROAD
TEB_MODEL(KFROM)%XTC_ROAD=>XTC_ROAD
TEB_MODEL(KFROM)%XD_ROAD=>XD_ROAD
TEB_MODEL(KFROM)%XALB_WALL=>XALB_WALL
TEB_MODEL(KFROM)%XEMIS_WALL=>XEMIS_WALL
TEB_MODEL(KFROM)%XHC_WALL=>XHC_WALL
TEB_MODEL(KFROM)%XTC_WALL=>XTC_WALL
TEB_MODEL(KFROM)%XD_WALL=>XD_WALL
TEB_MODEL(KFROM)%XH_TRAFFIC=>XH_TRAFFIC
TEB_MODEL(KFROM)%XLE_TRAFFIC=>XLE_TRAFFIC
TEB_MODEL(KFROM)%XH_INDUSTRY=>XH_INDUSTRY
TEB_MODEL(KFROM)%XLE_INDUSTRY=>XLE_INDUSTRY
TEB_MODEL(KFROM)%XTI_BLD=>XTI_BLD
TEB_MODEL(KFROM)%XTI_ROAD=>XTI_ROAD
TEB_MODEL(KFROM)%XWS_ROOF=>XWS_ROOF
TEB_MODEL(KFROM)%XWS_ROAD=>XWS_ROAD
TEB_MODEL(KFROM)%XT_ROOF=>XT_ROOF
TEB_MODEL(KFROM)%XT_ROAD=>XT_ROAD
TEB_MODEL(KFROM)%XT_WALL=>XT_WALL
TEB_MODEL(KFROM)%XT_CANYON=>XT_CANYON
TEB_MODEL(KFROM)%XQ_CANYON=>XQ_CANYON
!
! Current model is set to model KTO
LCANOPY=>TEB_MODEL(KTO)%LCANOPY
CZ0H=>TEB_MODEL(KTO)%CZ0H
LECOCLIMAP=>TEB_MODEL(KTO)%LECOCLIMAP
XZS=>TEB_MODEL(KTO)%XZS
XCOVER=>TEB_MODEL(KTO)%XCOVER
LCOVER=>TEB_MODEL(KTO)%LCOVER
NROOF_LAYER=>TEB_MODEL(KTO)%NROOF_LAYER
NROAD_LAYER=>TEB_MODEL(KTO)%NROAD_LAYER
NWALL_LAYER=>TEB_MODEL(KTO)%NWALL_LAYER
XBLD=>TEB_MODEL(KTO)%XBLD
XCAN_HW_RATIO=>TEB_MODEL(KTO)%XCAN_HW_RATIO
XBLD_HEIGHT=>TEB_MODEL(KTO)%XBLD_HEIGHT
XWALL_O_HOR=>TEB_MODEL(KTO)%XWALL_O_HOR
XZ0_TOWN=>TEB_MODEL(KTO)%XZ0_TOWN
XSVF_ROAD=>TEB_MODEL(KTO)%XSVF_ROAD
XSVF_WALL=>TEB_MODEL(KTO)%XSVF_WALL
XALB_ROOF=>TEB_MODEL(KTO)%XALB_ROOF
XEMIS_ROOF=>TEB_MODEL(KTO)%XEMIS_ROOF
XHC_ROOF=>TEB_MODEL(KTO)%XHC_ROOF
XTC_ROOF=>TEB_MODEL(KTO)%XTC_ROOF
XD_ROOF=>TEB_MODEL(KTO)%XD_ROOF
XALB_ROAD=>TEB_MODEL(KTO)%XALB_ROAD
XEMIS_ROAD=>TEB_MODEL(KTO)%XEMIS_ROAD
XHC_ROAD=>TEB_MODEL(KTO)%XHC_ROAD
XTC_ROAD=>TEB_MODEL(KTO)%XTC_ROAD
XD_ROAD=>TEB_MODEL(KTO)%XD_ROAD
XALB_WALL=>TEB_MODEL(KTO)%XALB_WALL
XEMIS_WALL=>TEB_MODEL(KTO)%XEMIS_WALL
XHC_WALL=>TEB_MODEL(KTO)%XHC_WALL
XTC_WALL=>TEB_MODEL(KTO)%XTC_WALL
XD_WALL=>TEB_MODEL(KTO)%XD_WALL
XH_TRAFFIC=>TEB_MODEL(KTO)%XH_TRAFFIC
XLE_TRAFFIC=>TEB_MODEL(KTO)%XLE_TRAFFIC
XH_INDUSTRY=>TEB_MODEL(KTO)%XH_INDUSTRY
XLE_INDUSTRY=>TEB_MODEL(KTO)%XLE_INDUSTRY
XTI_BLD=>TEB_MODEL(KTO)%XTI_BLD
XTI_ROAD=>TEB_MODEL(KTO)%XTI_ROAD
XWS_ROOF=>TEB_MODEL(KTO)%XWS_ROOF
XWS_ROAD=>TEB_MODEL(KTO)%XWS_ROAD
XT_ROOF=>TEB_MODEL(KTO)%XT_ROOF
XT_ROAD=>TEB_MODEL(KTO)%XT_ROAD
XT_WALL=>TEB_MODEL(KTO)%XT_WALL
XT_CANYON=>TEB_MODEL(KTO)%XT_CANYON
XQ_CANYON=>TEB_MODEL(KTO)%XQ_CANYON
TSNOW_ROOF=>TEB_MODEL(KTO)%TSNOW_ROOF
TSNOW_ROAD=>TEB_MODEL(KTO)%TSNOW_ROAD
TTIME=>TEB_MODEL(KTO)%TTIME
XTSTEP=>TEB_MODEL(KTO)%XTSTEP
XOUT_TSTEP=>TEB_MODEL(KTO)%XOUT_TSTEP

IF (LHOOK) CALL DR_HOOK('MODD_TEB_N:TEB_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE TEB_GOTO_MODEL

END MODULE MODD_TEB_n
