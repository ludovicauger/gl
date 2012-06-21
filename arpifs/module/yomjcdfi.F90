MODULE YOMJCDFI

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

! RACCSPA*:  Accumulation arrays of spectral variables used
!            in the Digital Filter

REAL_B, ALLOCATABLE, TARGET  :: RACCSPA3(:,:,:)
REAL_B, ALLOCATABLE, TARGET  :: RACCSPA2(:,:)
REAL_B, ALLOCATABLE, TARGET  :: RACCSPA1(:,:)

! RSTOSPA*: Spectral arrays used to store the midpoint state

REAL_B, ALLOCATABLE, TARGET  :: RSTOSPA3(:,:,:)
REAL_B, ALLOCATABLE, TARGET  :: RSTOSPA2(:,:)
REAL_B, ALLOCATABLE, TARGET  :: RSTOSPA1(:,:)

! QNORM*: Definition of the norms used for Jc

REAL_B, ALLOCATABLE, TARGET  :: QNORM1(:,:)
REAL_B, ALLOCATABLE, TARGET  :: QNORM2(:,:)
REAL_B, ALLOCATABLE, TARGET  :: QNORM3(:,:,:)

!  LDIVONLY: Only the divergence is penalized

LOGICAL :: LDIVONLY

! RSUMJCDFI*:   Arrays containing the contribution of a given processor
!               to the Jc-DFI cost function (summed in EVCOST)

REAL_B, ALLOCATABLE, TARGET  :: RSUMJCDFI(:)

END MODULE YOMJCDFI
