MODULE ESTIM_PARAM

USE PARKIND1, ONLY: JPRB

IMPLICIT NONE
SAVE

REAL(KIND=JPRB) :: FJPCOST   ! Contribution to the cost function

REAL(KIND=JPRB), ALLOCATABLE, TARGET :: ESTPARAM(:) ! Parameter estimation control vector
REAL(KIND=JPRB), ALLOCATABLE         :: ESTPARA5(:) ! Parameter estimation trajectory
REAL(KIND=JPRB), ALLOCATABLE         :: ESTPARA0(:) ! Parameter estimation first guess
REAL(KIND=JPRB), ALLOCATABLE         :: EPARAMSD(:) ! First guess error std dev
REAL(KIND=JPRB), ALLOCATABLE         :: EPARAMSS(:) ! Parameter estimation scale factors

END MODULE ESTIM_PARAM
