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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
SAVE

LOGICAL :: LMODFORC   ! Model error is forcing error
LOGICAL :: LMODBIAS   ! Model error is systematic error
LOGICAL :: LQEQB      ! Q matrix is a ALPHAQ times B matrix

INTEGER(KIND=JPIM) :: NSERR   ! Spectral truncation for model error control variable
                              ! Arrays are always allocated with same size as NSMAX,
                              ! with some coefficients set to zero if NSERR<NSMAX.
                              ! They should be set to zero in routines sqrtq*.
                              ! Output is done using NSERR.
INTEGER(KIND=JPIM) :: NSERRIN ! Spectral truncation of model error input file

INTEGER(KIND=JPIM) :: NVE3D   ! Number of 3D          fields in model error variable
INTEGER(KIND=JPIM) :: NVE3SP  ! Number of 3D spectral fields in model error variable
INTEGER(KIND=JPIM) :: NVE3GP  ! Number of 3D grid pt  fields in model error variable
INTEGER(KIND=JPIM) :: NVE2D   ! Number of 2D          fields in model error variable
INTEGER(KIND=JPIM) :: NVE2SP  ! Number of 2D spectral fields in model error variable
INTEGER(KIND=JPIM) :: NVE2GP  ! Number of 2D grid pt  fields in model error variable

REAL(KIND=JPRB) :: FJQCOST    ! Model error term of cost function
REAL(KIND=JPRB) :: ALPHAQ     ! Coefficient for model error term of cost function

TYPE(SPECTRAL_FIELD)  :: SPMODERR    ! Spectral   model error control variable
TYPE(GRIDPOINT_FIELD) :: GPMODERR    ! Grid point model error control variable

TYPE(SPECTRAL_FIELD)  :: SPMODERRFG  ! Spectral   model error first guess
TYPE(GRIDPOINT_FIELD) :: GPMODERRFG  ! Grid point model error first guess

INTEGER(KIND=JPIM), ALLOCATABLE :: NGRBMERRCV(:) ! Grib code model error ctl vector
INTEGER(KIND=JPIM), ALLOCATABLE :: NGRBMERRSP(:) ! Grib code spectral model error
INTEGER(KIND=JPIM), ALLOCATABLE :: NGRBMERRGP(:) ! Grib code grid point model error

END MODULE MODEL_ERROR
