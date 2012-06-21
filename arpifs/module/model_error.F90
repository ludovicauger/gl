MODULE MODEL_ERROR

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE SPECTRAL_FIELDS

IMPLICIT NONE
SAVE

INTEGER(KIND=JPIM) :: NSERR    ! Spectral truncation for model error variable
REAL(KIND=JPRB) :: ALPHAQ      ! Coefficient for model error term of cost function
REAL(KIND=JPRB) :: FJQCOST     ! Model error term of cost function
LOGICAL :: LERREVOL   ! Model error evolves with time
LOGICAL :: LCTLEVOL   ! Rate of model error evolution is part of ctl var.
REAL(KIND=JPRB) :: TAUERR      ! Model error evolves with factor exp(-tauerr*t).
LOGICAL :: LQEQB      ! Model error covariance matrix Q equals B.

TYPE(SPECTRAL_FIELD) :: SPMODERR        ! Spectral model error control var.
REAL(KIND=JPRB), ALLOCATABLE  :: GPMODERR(:,:,:) ! Grid pt  model error control var.

TYPE(SPECTRAL_FIELD) :: SPMODER5        ! Spectral model error trajectory.
REAL(KIND=JPRB), ALLOCATABLE  :: GPMODER5(:,:,:) ! Grid pt  model error trajectory.

REAL(KIND=JPRB), ALLOCATABLE  :: ERRMMN3D(:,:)   ! Model error mean value 3D
REAL(KIND=JPRB), ALLOCATABLE  :: ERRMMN2D(:)     ! Model error mean value 2D

END MODULE MODEL_ERROR
