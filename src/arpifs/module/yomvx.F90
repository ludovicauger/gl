MODULE YOMVX

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     SPECTRAL "ENHANCED DIFFUSION" ARRAYS

!     NVXTSK              : dimension for VMOXM.
!     VMAX(NFLEVG)        : MAXIMUM ((a/rs) * REAL WIND * MAP FACTOR)
!                           FOR EACH LEVEL.
!     VMOXM(NFLEVG,NVXTSK): MAXIMUM ((a/rs) * REAL WIND * MAP FACTOR)
!                           FOR EACH LEVEL AND EACH TASK.
!     VCFL(NFLEVG)        : MAXIMUM CFL NUMBER IN THE VERTICAL.
!     VMAXBELOW(NFLEVG)   : vmax for LFREIN

INTEGER(KIND=JPIM) :: NVXTSK

REAL(KIND=JPRB),ALLOCATABLE:: VMAX(:)
REAL(KIND=JPRB),ALLOCATABLE:: VCFL(:)
REAL(KIND=JPRB),ALLOCATABLE:: VMOXM(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: VMAXBELOW(:)

!     ------------------------------------------------------------------
END MODULE YOMVX
