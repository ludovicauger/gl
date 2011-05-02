!     ####################
MODULE MODD_FLAKE_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ####################
!
!!****  *MODD_FLAKE_n - declaration of surface parameters for the FLake model 
!!                      for inland water surfaces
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
!!	V. Masson  *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       01/2004
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_TYPE_DATE_SURF
!
USE MODD_SURFMAX, ONLY: JPMODELMAX

IMPLICIT NONE
TYPE FLAKE_t 
!
! General surface: 
!
  REAL, POINTER, DIMENSION(:) :: XZS       ! orography                     (m)
  REAL, POINTER, DIMENSION(:) :: XZ0       ! orography                     (m)
  REAL, POINTER, DIMENSION(:,:) :: XCOVER  ! fraction of each ecosystem    (-)
  LOGICAL, POINTER, DIMENSION(:):: LCOVER  ! GCOVER(i)=T --> ith cover field is not 0.
  LOGICAL                       :: LSBL    ! T: SBL scheme within the Surface Boundary Layer
!                                          ! F: no atmospheric layers below forcing level  
!
! Inland water:
  REAL, POINTER, DIMENSION(:) :: XEMIS  ! water surface emissivity (NOT USED BY FLAKE)
! FLake parameters
  REAL, POINTER, DIMENSION(:) :: XWATER_DEPTH  ! Lake depth (m)
  REAL, POINTER, DIMENSION(:) :: XWATER_FETCH  ! Lake fetch (m)
  REAL, POINTER, DIMENSION(:) :: XT_BS         ! Temperature at the outer edge of the thermally 
                                               !       active layer of the bottom sediments [K]
  REAL, POINTER, DIMENSION(:) :: XDEPTH_BS     ! Depth of the thermally active layer of the
                                               !       bottom sediments [m]
  REAL, POINTER, DIMENSION(:) :: XCOR          ! The Coriolis parameter [s^{-1}]
  REAL, POINTER, DIMENSION(:) :: XALB_WATER    ! Water surface albedo
  REAL, POINTER, DIMENSION(:) :: XALB_ICE      ! Ice surface albedo
  REAL, POINTER, DIMENSION(:) :: XALB_SNOW     ! Snow surface albedo
  REAL, POINTER, DIMENSION(:) :: XEXTCOEF_WATER ! Extinction coefficient for the water [m^{-1}]
  REAL, POINTER, DIMENSION(:) :: XEXTCOEF_ICE   ! Extinction coefficient for the ice [m^{-1}]
  REAL, POINTER, DIMENSION(:) :: XEXTCOEF_SNOW  ! Extinction coefficient for the snow [m^{-1}] 
! Flake variables
  REAL, POINTER, DIMENSION(:) :: XT_SNOW       ! Temperature at the air-snow interface [K]    
  REAL, POINTER, DIMENSION(:) :: XT_ICE        ! Temperature at the snow-ice or air-ice 
                                               !        interface [K]
  REAL, POINTER, DIMENSION(:) :: XT_MNW        ! Mean temperature of the water column [K]
  REAL, POINTER, DIMENSION(:) :: XT_WML        ! Mixed-layer temperature [K]
  REAL, POINTER, DIMENSION(:) :: XT_BOT        ! Temperature at the water-bottom sediment 
                                               !        interface [K]
  REAL, POINTER, DIMENSION(:) :: XT_B1         ! Temperature at the bottom of the upper 
                                               !        layer of the sediments [K]
  REAL, POINTER, DIMENSION(:) :: XCT           ! Shape factor (thermocline)
  REAL, POINTER, DIMENSION(:) :: XH_SNOW       ! Snow thickness [m]
  REAL, POINTER, DIMENSION(:) :: XH_ICE        ! Ice thickness [m]
  REAL, POINTER, DIMENSION(:) :: XH_ML         ! Thickness of the mixed-layer [m]
  REAL, POINTER, DIMENSION(:) :: XH_B1         ! Thickness of the upper layer of bottom sediments [m]                                    
!
  REAL, POINTER, DIMENSION(:) :: XTS  ! surface temperature  (K)
                                      ! (water or ice or snow)

! Date:
!
  TYPE (DATE_TIME)                  :: TTIME         ! current date and time
!
! Time-step:
!
  REAL                              :: XTSTEP        ! time step
!
  REAL                              :: XOUT_TSTEP    ! output writing time step
!
! FLake switches
!
  LOGICAL            :: LSEDIMENTS  !flag to use or not the bottom sediments
  LOGICAL            :: LWATFLX     !flag, if .TRUE. use water_flux to compute surface fluxes
  CHARACTER(LEN=6)   :: CFLAKE_SNOW ! /NON/FLAKE/ISBA-ES/ Snow scheme to use
                                    ! Now, only NON is allowed
!
END TYPE FLAKE_t

TYPE(FLAKE_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: FLAKE_MODEL

REAL, POINTER, DIMENSION(:) :: XZS=>NULL()
REAL, POINTER, DIMENSION(:) :: XZ0=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XCOVER=>NULL()
LOGICAL, POINTER, DIMENSION(:):: LCOVER=>NULL()
LOGICAL, POINTER :: LSBL=>NULL()
REAL, POINTER, DIMENSION(:) :: XEMIS=>NULL()
REAL, POINTER, DIMENSION(:) :: XWATER_DEPTH=>NULL()
REAL, POINTER, DIMENSION(:) :: XWATER_FETCH=>NULL()
REAL, POINTER, DIMENSION(:) :: XT_BS=>NULL()
REAL, POINTER, DIMENSION(:) :: XDEPTH_BS=>NULL()
REAL, POINTER, DIMENSION(:) :: XCOR=>NULL()
REAL, POINTER, DIMENSION(:) :: XALB_WATER=>NULL()
REAL, POINTER, DIMENSION(:) :: XALB_ICE=>NULL()
REAL, POINTER, DIMENSION(:) :: XALB_SNOW=>NULL()
REAL, POINTER, DIMENSION(:) :: XEXTCOEF_WATER=>NULL()
REAL, POINTER, DIMENSION(:) :: XEXTCOEF_ICE=>NULL()
REAL, POINTER, DIMENSION(:) :: XEXTCOEF_SNOW=>NULL()
REAL, POINTER, DIMENSION(:) :: XT_SNOW=>NULL()
REAL, POINTER, DIMENSION(:) :: XT_ICE=>NULL()
REAL, POINTER, DIMENSION(:) :: XT_MNW=>NULL()
REAL, POINTER, DIMENSION(:) :: XT_WML=>NULL()
REAL, POINTER, DIMENSION(:) :: XT_BOT=>NULL()
REAL, POINTER, DIMENSION(:) :: XT_B1=>NULL()
REAL, POINTER, DIMENSION(:) :: XCT=>NULL()
REAL, POINTER, DIMENSION(:) :: XH_SNOW=>NULL()
REAL, POINTER, DIMENSION(:) :: XH_ICE=>NULL()
REAL, POINTER, DIMENSION(:) :: XH_ML=>NULL()
REAL, POINTER, DIMENSION(:) :: XH_B1=>NULL()
REAL, POINTER, DIMENSION(:) :: XTS=>NULL()
TYPE (DATE_TIME), POINTER :: TTIME=>NULL()
REAL, POINTER :: XTSTEP=>NULL()
REAL, POINTER :: XOUT_TSTEP=>NULL()
!
LOGICAL, POINTER            :: LSEDIMENTS=>NULL()  
LOGICAL, POINTER            :: LWATFLX=>NULL()  
CHARACTER(LEN=6),POINTER    :: CFLAKE_SNOW=>NULL()

CONTAINS

SUBROUTINE FLAKE_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_FLAKE_N:FLAKE_GOTO_MODEL',0,ZHOOK_HANDLE)
FLAKE_MODEL(KFROM)%XZS=>XZS
FLAKE_MODEL(KFROM)%XZ0=>XZ0
FLAKE_MODEL(KFROM)%XCOVER=>XCOVER
FLAKE_MODEL(KFROM)%LCOVER=>LCOVER
FLAKE_MODEL(KFROM)%XEMIS=>  XEMIS
FLAKE_MODEL(KFROM)%XWATER_DEPTH=>  XWATER_DEPTH
FLAKE_MODEL(KFROM)%XWATER_FETCH=>  XWATER_FETCH
FLAKE_MODEL(KFROM)%XT_BS=>         XT_BS
FLAKE_MODEL(KFROM)%XDEPTH_BS=>     XDEPTH_BS
FLAKE_MODEL(KFROM)%XCOR=>          XCOR
FLAKE_MODEL(KFROM)%XALB_WATER=>    XALB_WATER
FLAKE_MODEL(KFROM)%XALB_ICE=>      XALB_ICE
FLAKE_MODEL(KFROM)%XALB_SNOW=>     XALB_SNOW
FLAKE_MODEL(KFROM)%XEXTCOEF_WATER=>XEXTCOEF_WATER
FLAKE_MODEL(KFROM)%XEXTCOEF_ICE=>  XEXTCOEF_ICE
FLAKE_MODEL(KFROM)%XEXTCOEF_SNOW=> XEXTCOEF_SNOW
FLAKE_MODEL(KFROM)%XT_SNOW=>       XT_SNOW
FLAKE_MODEL(KFROM)%XT_ICE=>        XT_ICE
FLAKE_MODEL(KFROM)%XT_MNW=>        XT_MNW
FLAKE_MODEL(KFROM)%XT_WML=>        XT_WML
FLAKE_MODEL(KFROM)%XT_BOT=>        XT_BOT
FLAKE_MODEL(KFROM)%XT_B1=>         XT_B1
FLAKE_MODEL(KFROM)%XCT=>           XCT
FLAKE_MODEL(KFROM)%XH_SNOW=>       XH_SNOW
FLAKE_MODEL(KFROM)%XH_ICE=>        XH_ICE
FLAKE_MODEL(KFROM)%XH_ML=>         XH_ML
FLAKE_MODEL(KFROM)%XH_B1=>         XH_B1            
FLAKE_MODEL(KFROM)%XTS=>XTS
!
! Current model is set to model KTO
XZS=>FLAKE_MODEL(KTO)%XZS
XZ0=>FLAKE_MODEL(KTO)%XZ0
XCOVER=>FLAKE_MODEL(KTO)%XCOVER
LCOVER=>FLAKE_MODEL(KTO)%LCOVER
LSBL=>FLAKE_MODEL(KTO)%LSBL
XEMIS  =>FLAKE_MODEL(KTO)%XEMIS
XWATER_DEPTH  =>FLAKE_MODEL(KTO)%XWATER_DEPTH
XWATER_FETCH  =>FLAKE_MODEL(KTO)%XWATER_FETCH
XT_BS         =>FLAKE_MODEL(KTO)%XT_BS
XDEPTH_BS     =>FLAKE_MODEL(KTO)%XDEPTH_BS
XCOR          =>FLAKE_MODEL(KTO)%XCOR
XALB_WATER    =>FLAKE_MODEL(KTO)%XALB_WATER
XALB_ICE      =>FLAKE_MODEL(KTO)%XALB_ICE
XALB_SNOW     =>FLAKE_MODEL(KTO)%XALB_SNOW
XEXTCOEF_WATER =>FLAKE_MODEL(KTO)%XEXTCOEF_WATER
XEXTCOEF_ICE  =>FLAKE_MODEL(KTO)%XEXTCOEF_ICE
XEXTCOEF_SNOW =>FLAKE_MODEL(KTO)%XEXTCOEF_SNOW
XT_SNOW       =>FLAKE_MODEL(KTO)%XT_SNOW
XT_ICE        =>FLAKE_MODEL(KTO)%XT_ICE
XT_MNW        =>FLAKE_MODEL(KTO)%XT_MNW
XT_WML        =>FLAKE_MODEL(KTO)%XT_WML
XT_BOT        =>FLAKE_MODEL(KTO)%XT_BOT
XT_B1         =>FLAKE_MODEL(KTO)%XT_B1
XCT           =>FLAKE_MODEL(KTO)%XCT
XH_SNOW       =>FLAKE_MODEL(KTO)%XH_SNOW
XH_ICE        =>FLAKE_MODEL(KTO)%XH_ICE
XH_ML         =>FLAKE_MODEL(KTO)%XH_ML
XH_B1         =>FLAKE_MODEL(KTO)%XH_B1        
XTS=>FLAKE_MODEL(KTO)%XTS
TTIME=>FLAKE_MODEL(KTO)%TTIME
XTSTEP=>FLAKE_MODEL(KTO)%XTSTEP
XOUT_TSTEP=>FLAKE_MODEL(KTO)%XOUT_TSTEP
!
LSEDIMENTS=>FLAKE_MODEL(KTO)%LSEDIMENTS  
LWATFLX=>FLAKE_MODEL(KTO)%LWATFLX  
CFLAKE_SNOW=>FLAKE_MODEL(KTO)%CFLAKE_SNOW  

IF (LHOOK) CALL DR_HOOK('MODD_FLAKE_N:FLAKE_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE FLAKE_GOTO_MODEL

END MODULE MODD_FLAKE_n
