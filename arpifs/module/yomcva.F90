MODULE YOMCVA

#include "tsmbkind.h"

USE CONTROL_VECTORS

IMPLICIT NONE
SAVE

!     ------------------------------------------------------------------
!      YOMCVA

! IN THE FOLLOWING ARRAYS, IF THE VALUE IS 1, THE FIELD IS IN THE
! CONTROL VARIABLE, IF THERE IT IS 0 IT IS NOT.

! NVA3D (NS3D)       : 3-D FIELDS
! NVA2D (NS2D)       : 2-D FIELDS
! NVATRU             : TRUNCATION OF THE CONTROL VARIABLE
! NVAFRE             : NUMBER OF DEGREES OF FREEDOM FOR 1 2-D FIELD
! NVATOV             : DIMENSION OF TOVS CONTOL VARIABLE (part of NVADIM)
! NVATOVV            : NUMBER OF TOVS CONTOL VARIABLES 

INTEGER_M :: NVATRU
INTEGER_M :: NVAFRE
INTEGER_M :: NVATOV
INTEGER_M :: NVATOVV

INTEGER_M,ALLOCATABLE:: NVA3D(:)
INTEGER_M,ALLOCATABLE:: NVA2D(:)

TYPE(control_vector), SAVE :: VAZX  ! SAVE is already the default for the
TYPE(control_vector), SAVE :: VAZG  ! module but the IBM compiler complains.
TYPE(control_vector), SAVE :: SCALP_DV
TYPE(control_vector), SAVE :: RSCALP_DV
TYPE(control_vector), SAVE :: SCALPSQRT_DV
TYPE(control_vector), SAVE :: RSCALPSQRT_DV

!     ------------------------------------------------------------------
END MODULE YOMCVA
