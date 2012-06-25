MODULE YOMSPDDH

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays used in Horizontal Diffusion (HD):
!     and Semi-Implicit (SI) DDH tendencies.

! -   ARRAYS

REAL(KIND=JPRB),ALLOCATABLE:: SPTNDHD_VOR(:,:) ! for vorticity
REAL(KIND=JPRB),ALLOCATABLE:: SPTNDHD_DIV(:,:) ! for divergence
REAL(KIND=JPRB),ALLOCATABLE:: SPTNDHD_T(:,:)   ! for temperature
REAL(KIND=JPRB),ALLOCATABLE:: SPTNDHD_GFL(:,:,:) ! for specific humidity

REAL(KIND=JPRB),ALLOCATABLE:: SPTNDSI_VOR(:,:) ! for vorticity
REAL(KIND=JPRB),ALLOCATABLE:: SPTNDSI_DIV(:,:) ! for divergence
REAL(KIND=JPRB),ALLOCATABLE:: SPTNDSI_T(:,:)   ! for temperature

! -

!     ------------------------------------------------------------------
END MODULE YOMSPDDH
