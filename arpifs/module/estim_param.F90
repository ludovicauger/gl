MODULE ESTIM_PARAM

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE
SAVE

REAL(KIND=JPRB), ALLOCATABLE :: ESTPARAM(:)  ! Parameter estimation control vector
REAL(KIND=JPRB), ALLOCATABLE :: ESTPARA5(:)  ! Parameter estimation trajectory
REAL(KIND=JPRB), ALLOCATABLE :: EPARAMMN(:)  ! Parameter estimation mean error

INTEGER(KIND=JPIM) :: MERREVOL  ! Rank of model error evolution coef in parameters

END MODULE ESTIM_PARAM
