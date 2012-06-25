MODULE YOMGPDDH

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    GP Buffer used in Horizontal Diffusion (HD):
!     and Semi-Implicit (SI) DDH tendencies.

! -   ARRAYS

REAL(KIND=JPRB),ALLOCATABLE:: GMV_TNDHD_DDH(:,:,:,:) !
REAL(KIND=JPRB),ALLOCATABLE:: GFL_TNDHD_DDH(:,:,:,:) !
REAL(KIND=JPRB),ALLOCATABLE:: GMV_TNDSI_DDH(:,:,:,:)   !

! -

!     ------------------------------------------------------------------
END MODULE YOMGPDDH
