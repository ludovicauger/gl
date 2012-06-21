MODULE YOMCVA

#include "tsmbkind.h"

USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!      YOMCVA


! IN THE FOLLOWING ARRAYS, IF THE VALUE IS 1, THE FIELD IS IN THE
! CONTROL VARIABLE, IF THERE IT IS 0 IT IS NOT.

! NVA3D (NS3D)       : 3-D FIELDS
! NVA2D (NS2D)       : 2-D FIELDS
! NVATRU             : TRUNCATION OF THE CONTROL VARIABLE
! NVAFIE             : SUM(NVA3D)*NFLEVG+NVA2D
! NVAFRE             : NUMBER OF DEGREES OF FREEDOM FOR 1 2-D FIELD
! NVADIM             : DIMENSION OF THE CONTROL VARIABLE

! NVATOV             : DIMENSION OF TOVS CONTOL VARIABLE (part of NVADIM)
! NVATOVV            : NUMBER OF TOVS CONTOL VARIABLES 


! -----------------------------------
!*    Arrays and parameters needed for the Kalman filter
! -----------------------------------
!     NOBPAC: max size of one observation pack

!     VKAH  : Observation operator matrix H for one pack
!     VKAR  : Obs error covariance matrix R within one pack
!     VKAZ  : Pack of observation values
!     VKWEI : Gain matrix=Innovation matrix=Weight matrix for analysis
! _________________________________________________________________

INTEGER_M :: NVATRU
INTEGER_M :: NVAFIE
INTEGER_M :: NVAFRE
INTEGER_M :: NVADIM
INTEGER_M :: NOBPAC
INTEGER_M :: NVATOV
INTEGER_M :: NVATOVV

INTEGER_M,ALLOCATABLE:: NVA3D(:)
INTEGER_M,ALLOCATABLE:: NVA2D(:)

TYPE (DISTRIBUTED_VECTOR) :: VAZX
TYPE (DISTRIBUTED_VECTOR) :: VAZG
REAL_B,ALLOCATABLE :: VBZX(:)
REAL_B,ALLOCATABLE :: VBZG(:)

REAL_B,ALLOCATABLE:: RCOVK(:,:)

REAL_B,ALLOCATABLE:: VKAH(:,:)
REAL_B,ALLOCATABLE:: VKAR(:,:)
REAL_B,ALLOCATABLE:: VKAZ(:)
REAL_B,ALLOCATABLE:: VKWEI(:,:)

TYPE (DISTRIBUTED_VECTOR) :: SCALP_DV
TYPE (DISTRIBUTED_VECTOR) :: SCALPSQRT_DV
REAL_B,ALLOCATABLE :: SCALP(:)
REAL_B,ALLOCATABLE :: SCALPSQRT(:)

TYPE (DISTRIBUTED_VECTOR) :: WORK_CVS

!     ------------------------------------------------------------------
END MODULE YOMCVA
