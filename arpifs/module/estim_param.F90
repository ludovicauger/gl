MODULE ESTIM_PARAM

#include "tsmbkind.h"

IMPLICIT NONE
SAVE

REAL_B, ALLOCATABLE :: ESTPARAM(:)  ! Parameter estimation control vector
REAL_B, ALLOCATABLE :: ESTPARA5(:)  ! Parameter estimation trajectory
REAL_B, ALLOCATABLE :: EPARAMMN(:)  ! Parameter estimation mean error

INTEGER_M :: MERREVOL  ! Rank of model error evolution coef in parameters

END MODULE ESTIM_PARAM
