!     ####################
      MODULE MODD_WATFLUX_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ####################
!
!!****  *MODD_WATFLUX_n - declaration of surface parameters for an inland water surface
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

TYPE WATFLUX_t
!
! General surface: 
!
  REAL, POINTER, DIMENSION(:) :: XZS       ! orography                     (m)
  REAL, POINTER, DIMENSION(:,:) :: XCOVER  ! fraction of each ecosystem    (-)
  LOGICAL, POINTER, DIMENSION(:):: LCOVER  ! GCOVER(i)=T --> ith cover field is not 0.
  LOGICAL                       :: LSBL    ! T: SBL scheme within the Surface Boundary Layer
!                                          ! F: no atmospheric layers below forcing level
!
! Inland water:
!
  REAL, POINTER, DIMENSION(:) :: XTS       ! water surface temperature               (K)
  REAL, POINTER, DIMENSION(:) :: XZ0       ! water surface roughness length          (-)
  REAL, POINTER, DIMENSION(:) :: XEMIS     ! water surface emissivity                (-)
  REAL, POINTER, DIMENSION(:) :: XALB      ! water surface albedo                    (-)
!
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
!
END TYPE WATFLUX_t

TYPE(WATFLUX_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: WATFLUX_MODEL

REAL, POINTER, DIMENSION(:) :: XZS=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XCOVER=>NULL()
LOGICAL, POINTER, DIMENSION(:):: LCOVER=>NULL()
LOGICAL, POINTER :: LSBL=>NULL()
REAL, POINTER, DIMENSION(:) :: XTS=>NULL()
REAL, POINTER, DIMENSION(:) :: XZ0=>NULL()
REAL, POINTER, DIMENSION(:) :: XEMIS=>NULL()
REAL, POINTER, DIMENSION(:) :: XALB=>NULL()
TYPE (DATE_TIME), POINTER :: TTIME=>NULL()
REAL, POINTER :: XTSTEP=>NULL()
REAL, POINTER :: XOUT_TSTEP=>NULL()

CONTAINS

SUBROUTINE WATFLUX_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_WATFLUX_N:WATFLUX_GOTO_MODEL',0,ZHOOK_HANDLE)
WATFLUX_MODEL(KFROM)%XZS=>XZS
WATFLUX_MODEL(KFROM)%XCOVER=>XCOVER
WATFLUX_MODEL(KFROM)%LCOVER=>LCOVER
WATFLUX_MODEL(KFROM)%XTS=>XTS
WATFLUX_MODEL(KFROM)%XZ0=>XZ0
WATFLUX_MODEL(KFROM)%XEMIS=>XEMIS
WATFLUX_MODEL(KFROM)%XALB=>XALB
!
! Current model is set to model KTO
XZS=>WATFLUX_MODEL(KTO)%XZS
XCOVER=>WATFLUX_MODEL(KTO)%XCOVER
LCOVER=>WATFLUX_MODEL(KTO)%LCOVER
LSBL=>WATFLUX_MODEL(KTO)%LSBL
XTS=>WATFLUX_MODEL(KTO)%XTS
XZ0=>WATFLUX_MODEL(KTO)%XZ0
XEMIS=>WATFLUX_MODEL(KTO)%XEMIS
XALB=>WATFLUX_MODEL(KTO)%XALB
TTIME=>WATFLUX_MODEL(KTO)%TTIME
XTSTEP=>WATFLUX_MODEL(KTO)%XTSTEP
XOUT_TSTEP=>WATFLUX_MODEL(KTO)%XOUT_TSTEP

IF (LHOOK) CALL DR_HOOK('MODD_WATFLUX_N:WATFLUX_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE WATFLUX_GOTO_MODEL

END MODULE MODD_WATFLUX_n
