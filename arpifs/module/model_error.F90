MODULE MODEL_ERROR

#include "tsmbkind.h"

USE SPECTRAL_FIELDS

IMPLICIT NONE
SAVE

INTEGER_M :: NSERR    ! Spectral truncation for model error variable
REAL_B :: ALPHAQ      ! Coefficient for model error term of cost function
REAL_B :: FJQCOST     ! Model error term of cost function
LOGICAL :: LERREVOL   ! Model error evolves with time
LOGICAL :: LCTLEVOL   ! Rate of model error evolution is part of ctl var.
REAL_B :: TAUERR      ! Model error evolves with factor exp(-tauerr*t).
LOGICAL :: LQEQB      ! Model error covariance matrix Q equals B.

TYPE(SPECTRAL_FIELD) :: SPMODERR        ! Spectral model error control var.
REAL_B, ALLOCATABLE  :: GPMODERR(:,:,:) ! Grid pt  model error control var.

TYPE(SPECTRAL_FIELD) :: SPMODER5        ! Spectral model error trajectory.
REAL_B, ALLOCATABLE  :: GPMODER5(:,:,:) ! Grid pt  model error trajectory.

REAL_B, ALLOCATABLE  :: ERRMMN3D(:,:)   ! Model error mean value 3D
REAL_B, ALLOCATABLE  :: ERRMMN2D(:)     ! Model error mean value 2D

END MODULE MODEL_ERROR
