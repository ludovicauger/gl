MODULE YOMSKF

!     ------------------------------------------------------------------

!*     Global arrays and variables for the Simplified Kalman Filter

!         LSKF     = .true. => Invoke simplified Kalman filter
!         LWRISKF  = .true. => write SKF vector (from sv calculation)
!         LTWSKFY  = internal flag to make wrmlppg write a 'y' vector
!         LTWSKFZ  = internal flag to make wrmlppg write a 'z' vector
!         NSKFVECS = number of vectors defining the unstable subspace
!         NWRISKF  = timestep at which to write the SKF vector
!         MSKFVEC  = internal counter to tell wrmlppg what to write
!         SKFROT   = vectors defining the rotation matrix
!         SKFMAT   = inverse background error matrix for the subspace
!         SKFSUBMAT= Copy of first NSKFVECS elements of SKFMAT
!         CINSKFY  = Name of INPUT 'y' vector
!         CINSKFZ  = Name of INPUT 'z' vector

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE CONTROL_VECTORS, ONLY: control_vector

IMPLICIT NONE

SAVE

LOGICAL LSKF
LOGICAL LWRISKF
INTEGER_M :: NSKFVECS
INTEGER_M :: NWRISKF
INTEGER_M :: MSKFVEC
TYPE(control_vector), ALLOCATABLE, SAVE :: SKFROT(:)
TYPE(control_vector), ALLOCATABLE, SAVE :: SKFMAT(:)
REAL_B, ALLOCATABLE:: SKFSUBMAT(:,:)
CHARACTER*16 CINSKFY
CHARACTER*16 CINSKFZ

LOGICAL LTWSKFY
LOGICAL LTWSKFZ
END MODULE YOMSKF
