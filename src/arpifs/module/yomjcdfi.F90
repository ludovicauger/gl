MODULE YOMJCDFI

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

! RACCSPA*:  Accumulation arrays of spectral variables used
!            in the Digital Filter

REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: RACCSPA3(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: RACCSPA2(:,:)
REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: RACCSPA1(:,:)

! RSTOSPA*: Spectral arrays used to store the midpoint state

REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: RSTOSPA3(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: RSTOSPA2(:,:)
REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: RSTOSPA1(:,:)

! QNORM*: Definition of the norms used for Jc

REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: QNORM1(:,:)
REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: QNORM2(:,:)
REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: QNORM3(:,:,:)

!  LDIVONLY: Only the divergence is penalized

LOGICAL :: LDIVONLY

! RSUMJCDFI*:   Arrays containing the contribution of a given processor
!               to the Jc-DFI cost function (summed in EVCOST)
! RSUMJCDFI1D contribution of the 1D mean wind part of JC

REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: RSUMJCDFI(:)
REAL(KIND=JPRB):: RSUMJCDFI1D

END MODULE YOMJCDFI
