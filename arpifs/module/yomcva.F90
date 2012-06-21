MODULE YOMCVA

#include "tsmbkind.h"

USE CONTROL_VECTORS

IMPLICIT NONE
SAVE

!     ------------------------------------------------------------------
!      YOMCVA

! NVA3SP             : Number of 3D fields in the control vector which
!                      are spectral fields in the model (ie in SPA3).
! NVA3GP             : Number of 3D fields in the control vector which
!                      are grid point fields in the model (ie in GPUABUF).
! NVA3D              : Total number of 3D fields in the control vector
!                      (ie NVA3D=NVA3SP+NVA3GP).
! NVA2D              : Total number of 2D fields in the control vector.
! NVATOV             : DIMENSION OF TOVS CONTOL VARIABLE (part of NVADIM)
! NVATOVV            : NUMBER OF TOVS CONTOL VARIABLES 
! NVAPARAM           : Number of scalar parameters in control variable

INTEGER_M :: NVA3SP
INTEGER_M :: NVA3GP
INTEGER_M :: NVA3D
INTEGER_M :: NVA2D
INTEGER_M :: NVATOV
INTEGER_M :: NVATOVV
INTEGER_M :: NVAPARAM

TYPE(control_vector), SAVE :: VAZX  ! SAVE is already the default for the
TYPE(control_vector), SAVE :: VAZG  ! module but the IBM compiler complains.
TYPE(control_vector), SAVE :: SCALP_DV
TYPE(control_vector), SAVE :: RSCALP_DV
TYPE(control_vector), SAVE :: SCALPSQRT_DV
TYPE(control_vector), SAVE :: RSCALPSQRT_DV

!     ------------------------------------------------------------------
END MODULE YOMCVA
