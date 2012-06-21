MODULE CONTROL_VECTORS_DATA

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE
SAVE

INTEGER(KIND=JPIM) :: nsmax, nmsmax, nserr, nobtov, nobtovg, nvatovv, nflevl, nflevg, &
           & mytovoff, nctl3, nctl2, nctl1, nparam, nscales, nproma, nprgpns, nprgpew, &
           & myseta, mysetb, mytsoff, nobntv, nobntvg

INTEGER(KIND=JPIM), ALLOCATABLE :: ngrb(:), mylevs(:), nblocksl(:), nblocksg(:), &
                                 & ngptotl(:,:,:), ngptotg(:)

LOGICAL :: linitcv, ltovscv, lmoderr, lelam, lwaveletjb, ltscv

END MODULE CONTROL_VECTORS_DATA
