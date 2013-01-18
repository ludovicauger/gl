MODULE YOMSTADLR

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Additional standard atmosphere quantities required for LRWSDLR=T

REAL(KIND=JPRB),ALLOCATABLE:: STPREHYDH(:) ! hydrostatic pressure at half-lev
REAL(KIND=JPRB),ALLOCATABLE:: STPREHYDF(:) ! hydrostatic pressure at full-lev
REAL(KIND=JPRB),ALLOCATABLE:: STPRESIMH(:) ! "presim" at full-lev
REAL(KIND=JPRB),ALLOCATABLE:: STPRESIMF(:) ! "presim" at half-lev
! RCORPDF and RCORPDH (currently in YOMDYN) could also go there

!     ------------------------------------------------------------------
END MODULE YOMSTADLR
