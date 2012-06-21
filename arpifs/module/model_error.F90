MODULE MODEL_ERROR

!     Purpose.
!     --------
!       Data and controls for model error in 4D-Var.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original    18-Mar-2004
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
SAVE

INTEGER(KIND=JPIM) :: NTYPE_MODERR  ! Type of model error
                                    ! 0 - No model error
                                    ! 1 - Bias-like error
                                    ! 2 - Forcing (specified time dependance)
                                    ! 3 - Periodic forcing

LOGICAL :: LFGMODERR                ! Use BG as model error first guess
LOGICAL :: LBGMODERR                ! Compute Jq from background
LOGICAL :: LINIERRBG                ! Use BG for model error at initial time
REAL(KIND=JPRB) :: TAUERR           ! Transtion time between components
                                    ! or period.
REAL(KIND=JPRB) :: ALPHAQ           ! Coef. model error term in cost function
REAL(KIND=JPRB) :: TSTEP_ERR        ! Forcing time-step
LOGICAL :: LQEQB                    ! Q matrix is a ALPHAQ times B matrix
LOGICAL :: LJQZERO                  ! Model error without a Jq term (dangerous)

INTEGER(KIND=JPIM) :: NCOMP_MODERR  ! Number of components in model error

INTEGER(KIND=JPIM) :: NSERR         ! Spectral truncation for model error
INTEGER(KIND=JPIM) :: NVE3D         ! Number of model error 3D          fields
INTEGER(KIND=JPIM) :: NVE3SP        ! Number of model error 3D spectral fields
INTEGER(KIND=JPIM) :: NVE3GP        ! Number of model error 3D grid pt  fields
INTEGER(KIND=JPIM) :: NVE2D         ! Number of model error 2D          fields
INTEGER(KIND=JPIM) :: NVE2SP        ! Number of model error 2D spectral fields
INTEGER(KIND=JPIM) :: NVE2GP        ! Number of model error 2D grid pt  fields

REAL(KIND=JPRB) :: FJQCOST          ! Model error term of cost function
INTEGER(KIND=JPIM) :: NPRTMODERR    ! Printing level for diagnostics

TYPE(SPECTRAL_FIELD) , ALLOCATABLE :: SPMODERR(:)   ! Spectral  model error
TYPE(GRIDPOINT_FIELD), ALLOCATABLE :: GPMODERR(:)   ! Gridpoint model error

! First guess is needed in inner loop because
! Jq computation requires total model error.
TYPE(SPECTRAL_FIELD) , ALLOCATABLE :: SPFGMODERR(:) ! Spectral   ME first guess
TYPE(GRIDPOINT_FIELD), ALLOCATABLE :: GPFGMODERR(:) ! Grid point ME first guess

! Background
TYPE(SPECTRAL_FIELD) , ALLOCATABLE :: SPBGMODERR(:) ! Spectral   ME background
TYPE(GRIDPOINT_FIELD), ALLOCATABLE :: GPBGMODERR(:) ! Grid point ME background

TYPE(SPECTRAL_FIELD)  :: SPINIERR                   ! SP Model Error at t=0
TYPE(GRIDPOINT_FIELD) :: GPINIERR                   ! GP Model Error at t=0

INTEGER(KIND=JPIM), ALLOCATABLE :: NGRBMERRCV(:)    ! Grib code model error
INTEGER(KIND=JPIM), ALLOCATABLE :: NGRBMERRSP(:)    ! Grib spectral model error
INTEGER(KIND=JPIM), ALLOCATABLE :: NGRBMERRGP(:)    ! Grib gridpoint model error

REAL(KIND=JPRB), ALLOCATABLE :: FACTERR(:,:)        ! ME forcing factor
REAL(KIND=JPRB), ALLOCATABLE :: FACTINI(:)          ! BG forcing factor

END MODULE MODEL_ERROR
