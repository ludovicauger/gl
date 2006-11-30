MODULE YOMSPPCO

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!     *** used for spectral space data storage when LPC_OLD=T ***
!*    Spectral arrays

! -   STATE VARIABLES OF THE MODEL

REAL(KIND=JPRB),ALLOCATABLE:: SPA3PCO(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SPA2PCO(:,:)

!     ------------------------------------------------------------------
END MODULE YOMSPPCO
