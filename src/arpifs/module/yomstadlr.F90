MODULE YOMSTADLR

USE PARKIND1 , ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Additional standard atmosphere quantities required for LRWSDLR=T

TYPE TSTADLR
REAL(KIND=JPRB),ALLOCATABLE:: STPREHYDH(:) ! hydrostatic pressure at half-lev
REAL(KIND=JPRB),ALLOCATABLE:: STPREHYDF(:) ! hydrostatic pressure at full-lev
REAL(KIND=JPRB),ALLOCATABLE:: STPRESIMH(:) ! "presim" at full-lev
REAL(KIND=JPRB),ALLOCATABLE:: STPRESIMF(:) ! "presim" at half-lev
REAL(KIND=JPRB),ALLOCATABLE:: RCORPDF(:)   ! standard log(presim/prehyd) at full lev. 
REAL(KIND=JPRB),ALLOCATABLE:: RCORPDH(:)   ! standard log(presim/prehyd) at half lev. 
END TYPE TSTADLR

!!TYPE(TSTADLR), POINTER :: YRSTADLR => NULL()

!     ------------------------------------------------------------------
END MODULE YOMSTADLR
