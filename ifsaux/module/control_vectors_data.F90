MODULE CONTROL_VECTORS_DATA

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE
SAVE

INTEGER(KIND=JPIM) :: nsmax, nmsmax, nserr, nobtov, nobtovg, nvatovv, nflevl, nflevg, &
           & mytovoff, nctl3, nctl2, nctl1, nparam
INTEGER(KIND=JPIM), ALLOCATABLE :: ngrb3(:), ngrb2(:), mylevs(:)
LOGICAL :: ltovscv, lmoderr, lelam

END MODULE CONTROL_VECTORS_DATA
