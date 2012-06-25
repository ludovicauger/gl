!     ####################
      MODULE MODD_SURF_ATM_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################
!
!!****  *MODD_SURF_ATM - declaration of surface parameters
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
!!	V. Masson and A. Boone   *Meteo France*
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

TYPE SURF_ATM_t
!
!-----------------------------------------------------------------------------------------------------
!
! Type of each surface scheme
!
  CHARACTER(LEN=6) :: CTOWN      ! name of the urban surface scheme
  CHARACTER(LEN=6) :: CNATURE    ! name of the soil&vegetation surface scheme
  CHARACTER(LEN=6) :: CWATER     ! name of the scheme for inland water
  CHARACTER(LEN=6) :: CSEA       ! name for the ocean scheme
!
!-----------------------------------------------------------------------------------------------------
!
! Surface/Tile Fractions:
!
  REAL, POINTER, DIMENSION(:)   :: XTOWN     ! urban surface fraction of the grid box   (-)
  REAL, POINTER, DIMENSION(:)   :: XNATURE   ! natural surface fraction of the grid box (-)
  REAL, POINTER, DIMENSION(:)   :: XWATER    ! inland water fraction of the grid box    (-)
  REAL, POINTER, DIMENSION(:)   :: XSEA      ! sea/ocean fraction of the grid box       (-)
!
!-------------------------------------------------------------------------------
!
! type of initialization of vegetation: from cover types (ecoclimap) or parameters prescribed
!
  LOGICAL                        :: LECOCLIMAP ! T: parameters computed from ecoclimap
!                                              ! F: they are read in the file
!
!-------------------------------------------------------------------------------
!
! change water (not lake) to nature and/or town to rock : arrange cover properly
!
  LOGICAL                        :: LWATER_TO_NATURE ! T: Change Wetland treated as inland water into nature 
  LOGICAL                        :: LTOWN_TO_ROCK    ! T: Change Town into Rock
!
!-----------------------------------------------------------------------------------------------------
!
! Masks and number of grid elements for each tile surface
!
! Sea/Ocean:
!
  INTEGER                               :: NSIZE_SEA    ! number of grid points by proc containing a
!                                                     ! sea surface                              (-)
  INTEGER                               :: NDIM_SEA     ! total number of grid points containing a
!                                                     ! sea surface                             (-)
  INTEGER, POINTER, DIMENSION(:)    :: NR_SEA       ! sea/ocean surface mask                  (-)
!
! Inland Water:
!
  INTEGER                               :: NSIZE_WATER  ! number of grid points containing an 
!                                                     ! inland water surface                    (-)
  INTEGER                               :: NDIM_WATER   ! total number of grid points by proc containing an
!                                                     ! inland surface
  INTEGER, POINTER, DIMENSION(:)    :: NR_WATER
!
! Town:
!
  INTEGER                               :: NSIZE_TOWN   ! number of grid points by proc containing an 
!                                                     ! urban surface                           (-)
  INTEGER                               :: NDIM_TOWN    ! total number of grid points containing an
!                                                     ! urban surface
  INTEGER, POINTER, DIMENSION(:)    :: NR_TOWN      ! urban surface mask                      (-)
!
! Natural surface:
!
  INTEGER                               :: NSIZE_NATURE ! number of grid points by proc containing a 
!                                                     ! natural surface                         (-)
  INTEGER                               :: NDIM_NATURE  ! total number of grid points containing a
!                                                     ! natural surface                         (-)
  INTEGER, POINTER, DIMENSION(:)    :: NR_NATURE    ! natural surface mask                    (-)
!
! All surfaces:
!
  INTEGER                               :: NSIZE_FULL   ! total number of grid points by proc     (-)
  INTEGER                               :: NDIM_FULL    ! total number of grid points             (-)
!
!-----------------------------------------------------------------------------------------------------
!
! Surface fields (only 1 horizontal dimension)
!
  REAL, POINTER, DIMENSION(:,:) :: XCOVER    ! fraction of each ecosystem for each grid box (-)
  LOGICAL, POINTER, DIMENSION(:):: LCOVER    ! GCOVER(i)=T --> ith cover field is not 0.
  REAL, POINTER, DIMENSION(:)   :: XZS       ! orography                                    (m)
!
!-------------------------------------------------------------------------------
!
  TYPE (DATE_TIME)                      :: TTIME            ! current date and time
!
  REAL                                  :: XOUT_TSTEP       ! output writing time step
!
!-----------------------------------------------------------------------------------------------------
!
!


END TYPE SURF_ATM_t

TYPE(SURF_ATM_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: SURF_ATM_MODEL

CHARACTER(LEN=6), POINTER :: CTOWN=>NULL()
CHARACTER(LEN=6), POINTER :: CNATURE=>NULL()
CHARACTER(LEN=6), POINTER :: CWATER=>NULL()
CHARACTER(LEN=6), POINTER :: CSEA=>NULL()
REAL, POINTER, DIMENSION(:)   :: XTOWN=>NULL()
REAL, POINTER, DIMENSION(:)   :: XNATURE=>NULL()
REAL, POINTER, DIMENSION(:)   :: XWATER=>NULL()
REAL, POINTER, DIMENSION(:)   :: XSEA=>NULL()
LOGICAL, POINTER :: LECOCLIMAP=>NULL()
LOGICAL, POINTER :: LWATER_TO_NATURE=>NULL()
LOGICAL, POINTER :: LTOWN_TO_ROCK=>NULL()
INTEGER, POINTER :: NSIZE_SEA=>NULL()
INTEGER, POINTER :: NDIM_SEA=>NULL()
INTEGER, POINTER, DIMENSION(:)    :: NR_SEA=>NULL()
INTEGER, POINTER :: NSIZE_WATER=>NULL()
INTEGER, POINTER :: NDIM_WATER=>NULL()
INTEGER, POINTER, DIMENSION(:)    :: NR_WATER=>NULL()
INTEGER, POINTER :: NSIZE_TOWN=>NULL()
INTEGER, POINTER :: NDIM_TOWN=>NULL()
INTEGER, POINTER, DIMENSION(:)    :: NR_TOWN=>NULL()
INTEGER, POINTER :: NSIZE_NATURE=>NULL()
INTEGER, POINTER :: NDIM_NATURE=>NULL()
INTEGER, POINTER, DIMENSION(:)    :: NR_NATURE=>NULL()
INTEGER, POINTER :: NSIZE_FULL=>NULL()
INTEGER, POINTER :: NDIM_FULL=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XCOVER=>NULL()
LOGICAL, POINTER, DIMENSION(:):: LCOVER=>NULL()
REAL, POINTER, DIMENSION(:)   :: XZS=>NULL()
TYPE (DATE_TIME), POINTER :: TTIME=>NULL()
REAL, POINTER :: XOUT_TSTEP=>NULL()

CONTAINS

SUBROUTINE SURF_ATM_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_SURF_ATM_N:SURF_ATM_GOTO_MODEL',0,ZHOOK_HANDLE)
SURF_ATM_MODEL(KFROM)%XTOWN=>XTOWN
SURF_ATM_MODEL(KFROM)%XNATURE=>XNATURE
SURF_ATM_MODEL(KFROM)%XWATER=>XWATER
SURF_ATM_MODEL(KFROM)%XSEA=>XSEA
SURF_ATM_MODEL(KFROM)%NR_SEA=>NR_SEA
SURF_ATM_MODEL(KFROM)%NR_WATER=>NR_WATER
SURF_ATM_MODEL(KFROM)%NR_TOWN=>NR_TOWN
SURF_ATM_MODEL(KFROM)%NR_NATURE=>NR_NATURE
SURF_ATM_MODEL(KFROM)%XCOVER=>XCOVER
SURF_ATM_MODEL(KFROM)%LCOVER=>LCOVER
SURF_ATM_MODEL(KFROM)%XZS=>XZS
!
! Current model is set to model KTO
CTOWN=>SURF_ATM_MODEL(KTO)%CTOWN
CNATURE=>SURF_ATM_MODEL(KTO)%CNATURE
CWATER=>SURF_ATM_MODEL(KTO)%CWATER
CSEA=>SURF_ATM_MODEL(KTO)%CSEA
XTOWN=>SURF_ATM_MODEL(KTO)%XTOWN
XNATURE=>SURF_ATM_MODEL(KTO)%XNATURE
XWATER=>SURF_ATM_MODEL(KTO)%XWATER
XSEA=>SURF_ATM_MODEL(KTO)%XSEA
LECOCLIMAP=>SURF_ATM_MODEL(KTO)%LECOCLIMAP
LWATER_TO_NATURE=>SURF_ATM_MODEL(KTO)%LWATER_TO_NATURE
LTOWN_TO_ROCK=>SURF_ATM_MODEL(KTO)%LTOWN_TO_ROCK
NSIZE_SEA=>SURF_ATM_MODEL(KTO)%NSIZE_SEA
NDIM_SEA=>SURF_ATM_MODEL(KTO)%NDIM_SEA
NR_SEA=>SURF_ATM_MODEL(KTO)%NR_SEA
NSIZE_WATER=>SURF_ATM_MODEL(KTO)%NSIZE_WATER
NDIM_WATER=>SURF_ATM_MODEL(KTO)%NDIM_WATER
NR_WATER=>SURF_ATM_MODEL(KTO)%NR_WATER
NSIZE_TOWN=>SURF_ATM_MODEL(KTO)%NSIZE_TOWN
NDIM_TOWN=>SURF_ATM_MODEL(KTO)%NDIM_TOWN
NR_TOWN=>SURF_ATM_MODEL(KTO)%NR_TOWN
NSIZE_NATURE=>SURF_ATM_MODEL(KTO)%NSIZE_NATURE
NDIM_NATURE=>SURF_ATM_MODEL(KTO)%NDIM_NATURE
NR_NATURE=>SURF_ATM_MODEL(KTO)%NR_NATURE
NSIZE_FULL=>SURF_ATM_MODEL(KTO)%NSIZE_FULL
NDIM_FULL=>SURF_ATM_MODEL(KTO)%NDIM_FULL
XCOVER=>SURF_ATM_MODEL(KTO)%XCOVER
LCOVER=>SURF_ATM_MODEL(KTO)%LCOVER
XZS=>SURF_ATM_MODEL(KTO)%XZS
TTIME=>SURF_ATM_MODEL(KTO)%TTIME
XOUT_TSTEP=>SURF_ATM_MODEL(KTO)%XOUT_TSTEP

IF (LHOOK) CALL DR_HOOK('MODD_SURF_ATM_N:SURF_ATM_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE SURF_ATM_GOTO_MODEL

END MODULE MODD_SURF_ATM_n
