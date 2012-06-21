MODULE YOMSPTT

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays : tendencies in case of stretching

! -   ARRAYS

REAL(KIND=JPRB),ALLOCATABLE:: SPTVOR(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SPTDIV(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SPTT(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SPTSP(:)

! -   

!     ------------------------------------------------------------------
END MODULE YOMSPTT
