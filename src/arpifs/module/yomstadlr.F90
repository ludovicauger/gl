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
REAL(KIND=JPRB),ALLOCATABLE:: RCORPDF(:)   ! standard log(presim/prehyd) at full lev. 
REAL(KIND=JPRB),ALLOCATABLE:: RCORPDH(:)   ! standard log(presim/prehyd) at half lev. 

!     ------------------------------------------------------------------
END MODULE YOMSTADLR
