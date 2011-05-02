!     #################
      MODULE MODD_SEAFLUX_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################
!
!!****  *MODD_SEAFLUX_n - declaration of surface parameters for an inland water surface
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
USE MODD_TYPE_DATE_SURF
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE SEAFLUX_t
!
! General surface: 
!
  REAL, POINTER, DIMENSION(:)   :: XZS     ! orography
  REAL, POINTER, DIMENSION(:,:) :: XCOVER  ! fraction of each ecosystem       (-)
  LOGICAL, POINTER, DIMENSION(:):: LCOVER  ! GCOVER(i)=T --> ith cover field is not 0.
  LOGICAL                       :: LSBL    ! T: SBL scheme between sea and atm. forcing level
!                                          ! F: no atmospheric layers below forcing level      
   REAL, POINTER, DIMENSION(:)  :: XSEABATHY  ! bathymetry
!
!
! Type of formulation for the fluxes
!
  CHARACTER(LEN=6)                  :: CSEA_FLUX   ! type of flux computation
  CHARACTER(LEN=4)                  :: CSEA_ALB    ! type of albedo
  LOGICAL                           :: LPWG        ! flag for gust
  LOGICAL                           :: LPRECIP     ! flag for precip correction
  LOGICAL                           :: LPWEBB      ! flag for heat flux correction
  INTEGER                           :: NGRVWAVES   ! set to 0,1 or 2 according to the 
                                                   ! gravity waves model used in coare30_flux
!
! Sea/Ocean:
!
  REAL, POINTER, DIMENSION(:) :: XSST    ! sea surface temperature
  REAL, POINTER, DIMENSION(:) :: XSST_INI! initial sea surface temperature
  REAL, POINTER, DIMENSION(:) :: XZ0     ! roughness length
  REAL, POINTER, DIMENSION(:) :: XZ0H    ! roughness length for heat
  REAL, POINTER, DIMENSION(:) :: XEMIS   ! emissivity
  REAL, POINTER, DIMENSION(:) :: XDIR_ALB! direct albedo
  REAL, POINTER, DIMENSION(:) :: XSCA_ALB! diffuse albedo
!
! Date:
!
  TYPE (DATE_TIME)                      :: TTIME   ! current date and time
!
! Time-step:
!
  REAL                                  :: XTSTEP  ! time step
!
  REAL                                  :: XOUT_TSTEP  ! output writing time step
!
!
!
END TYPE SEAFLUX_t

TYPE(SEAFLUX_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: SEAFLUX_MODEL

REAL, POINTER, DIMENSION(:)   :: XZS=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XCOVER=>NULL()
LOGICAL, POINTER, DIMENSION(:):: LCOVER=>NULL()
LOGICAL, POINTER :: LSBL=>NULL()
REAL, POINTER, DIMENSION(:)   :: XSEABATHY=>NULL()
CHARACTER(LEN=6), POINTER :: CSEA_FLUX=>NULL()
CHARACTER(LEN=4), POINTER :: CSEA_ALB=>NULL()
LOGICAL, POINTER :: LPWG=>NULL()
LOGICAL, POINTER :: LPRECIP=>NULL()
LOGICAL, POINTER :: LPWEBB=>NULL()
INTEGER, POINTER :: NGRVWAVES=>NULL()
REAL, POINTER, DIMENSION(:) :: XSST=>NULL()
REAL, POINTER, DIMENSION(:) :: XSST_INI=>NULL()
REAL, POINTER, DIMENSION(:) :: XZ0=>NULL()
REAL, POINTER, DIMENSION(:) :: XZ0H=>NULL()
REAL, POINTER, DIMENSION(:) :: XEMIS=>NULL()
REAL, POINTER, DIMENSION(:) :: XDIR_ALB=>NULL()
REAL, POINTER, DIMENSION(:) :: XSCA_ALB=>NULL()
TYPE (DATE_TIME), POINTER :: TTIME=>NULL()
REAL, POINTER :: XTSTEP=>NULL()
REAL, POINTER :: XOUT_TSTEP=>NULL()

CONTAINS

SUBROUTINE SEAFLUX_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_SEAFLUX_N:SEAFLUX_GOTO_MODEL',0,ZHOOK_HANDLE)
SEAFLUX_MODEL(KFROM)%XZS=>XZS
SEAFLUX_MODEL(KFROM)%XCOVER=>XCOVER
SEAFLUX_MODEL(KFROM)%LCOVER=>LCOVER
SEAFLUX_MODEL(KFROM)%XSEABATHY=>XSEABATHY
SEAFLUX_MODEL(KFROM)%XSST=>XSST
SEAFLUX_MODEL(KFROM)%XSST_INI=>XSST_INI
SEAFLUX_MODEL(KFROM)%XZ0=>XZ0
SEAFLUX_MODEL(KFROM)%XZ0H=>XZ0H
SEAFLUX_MODEL(KFROM)%XEMIS=>XEMIS
SEAFLUX_MODEL(KFROM)%XDIR_ALB=>XDIR_ALB
SEAFLUX_MODEL(KFROM)%XSCA_ALB=>XSCA_ALB
!
! Current model is set to model KTO
XZS=>SEAFLUX_MODEL(KTO)%XZS
XCOVER=>SEAFLUX_MODEL(KTO)%XCOVER
LCOVER=>SEAFLUX_MODEL(KTO)%LCOVER
LSBL=>SEAFLUX_MODEL(KTO)%LSBL
XSEABATHY=>SEAFLUX_MODEL(KTO)%XSEABATHY
CSEA_FLUX=>SEAFLUX_MODEL(KTO)%CSEA_FLUX
CSEA_ALB=>SEAFLUX_MODEL(KTO)%CSEA_ALB
LPWG=>SEAFLUX_MODEL(KTO)%LPWG
LPRECIP=>SEAFLUX_MODEL(KTO)%LPRECIP
LPWEBB=>SEAFLUX_MODEL(KTO)%LPWEBB
NGRVWAVES=>SEAFLUX_MODEL(KTO)%NGRVWAVES
XSST=>SEAFLUX_MODEL(KTO)%XSST
XSST_INI=>SEAFLUX_MODEL(KTO)%XSST_INI
XZ0=>SEAFLUX_MODEL(KTO)%XZ0
XZ0H=>SEAFLUX_MODEL(KTO)%XZ0H
XEMIS=>SEAFLUX_MODEL(KTO)%XEMIS
XDIR_ALB=>SEAFLUX_MODEL(KTO)%XDIR_ALB
XSCA_ALB=>SEAFLUX_MODEL(KTO)%XSCA_ALB
TTIME=>SEAFLUX_MODEL(KTO)%TTIME
XTSTEP=>SEAFLUX_MODEL(KTO)%XTSTEP
XOUT_TSTEP=>SEAFLUX_MODEL(KTO)%XOUT_TSTEP

IF (LHOOK) CALL DR_HOOK('MODD_SEAFLUX_N:SEAFLUX_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE SEAFLUX_GOTO_MODEL

END MODULE MODD_SEAFLUX_n
