MODULE CONTROL_VECTORS_PARA_MOD
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!   Purpose.
!   --------
!     This module contains the distributed routines associated
!     to the CONTROL_VECTOR type.
!
!   Author.
!   -------
!     Y. Tremolet
!
!   Modifications.
!   -------------- 
!     Original   25-Jul-2004 Split from CONTROL_VECTORS
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPRB
USE MPL_MODULE, ONLY: MPL_ALLREDUCE
USE CONTROL_VECTORS_BASE_MIX, ONLY: CONTROL_VECTOR, &
                              & ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC, CHECK

IMPLICIT NONE
PRIVATE
PUBLIC DOT_PRODUCT, MAXVAL, MINVAL, SUM, CTLVEC_SQNORM, CTLVEC_NORM

! ------------------------------------------------------------------

INTERFACE DOT_PRODUCT
MODULE PROCEDURE dot_product_cv_cv, dot_product_weight
END INTERFACE

INTERFACE MAXVAL
MODULE PROCEDURE maxval_cv
END INTERFACE

INTERFACE MINVAL
MODULE PROCEDURE minval_cv
END INTERFACE

INTERFACE SUM
MODULE PROCEDURE sum_cv
END INTERFACE

INTERFACE CTLVEC_SQNORM
MODULE PROCEDURE cv_sqnorm1, cv_sqnorm4
END INTERFACE

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION dot_product_cv_cv(ydcv1,ydcv2)
TYPE (control_vector), INTENT(IN) :: ydcv1,ydcv2
REAL(KIND=JPRB) :: zz1,zz2,zz3,zz4,zz5,zz6

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_CV_CV',0,ZHOOK_HANDLE)
CALL check(ydcv1,ydcv2)
CALL dot_product_ctlvec(ydcv1,ydcv2,zz1,zz2,zz3,zz4,zz5,zz6,.false.)

dot_product_cv_cv=zz1+zz2+zz3+zz4+zz5+zz6

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_CV_CV',1,ZHOOK_HANDLE)
END FUNCTION dot_product_cv_cv

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION dot_product_weight(ydcv1,ydcv2,ydw)
TYPE (control_vector), INTENT(IN) :: ydcv1,ydcv2,ydw
REAL(KIND=JPRB) :: zz1,zz2,zz3,zz4,zz5,zz6
TYPE (control_vector) :: ylcv

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_WEIGHT',0,ZHOOK_HANDLE)
CALL GSTATS(1933,0)
CALL check(ydcv1,ydw)
CALL check(ydcv2,ydw)

CALL ALLOCATE_CTLVEC(ylcv,ydw)

ylcv%data = ydcv1%data * ydcv2%data
CALL GSTATS(1933,1)
CALL dot_product_ctlvec(ylcv,ydw,zz1,zz2,zz3,zz4,zz5,zz6,.false.)

CALL DEALLOCATE_CTLVEC(ylcv)

dot_product_weight=zz1+zz2+zz3+zz4+zz5+zz6

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_WEIGHT',1,ZHOOK_HANDLE)
END FUNCTION dot_product_weight

! ------------------------------------------------------------------

SUBROUTINE cv_sqnorm1(ydcv,pnorm)
TYPE (control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB), INTENT(OUT) :: pnorm
REAL(KIND=JPRB) :: zz1,zz2,zz3,zz4,zz5,zz6

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:CV_SQNORM1',0,ZHOOK_HANDLE)
CALL check(ydcv)
CALL dot_product_ctlvec(ydcv,ydcv,zz1,zz2,zz3,zz4,zz5,zz6,.true.)

pnorm=zz1+zz2+zz3+zz4+zz5+zz6

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:CV_SQNORM1',1,ZHOOK_HANDLE)
END SUBROUTINE cv_sqnorm1

! ------------------------------------------------------------------

SUBROUTINE cv_sqnorm4(ydcv,pnorm1,pnorm2,pnorm3,pnorm4,pnorm5,pnorm6)
TYPE (control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB), INTENT(OUT) :: pnorm1,pnorm2,pnorm3,pnorm4,pnorm5,pnorm6

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:CV_SQNORM4',0,ZHOOK_HANDLE)
CALL check(ydcv)
CALL dot_product_ctlvec(ydcv,ydcv,pnorm1,pnorm2,pnorm3,pnorm4,pnorm5,pnorm6,.true.)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:CV_SQNORM4',1,ZHOOK_HANDLE)
END SUBROUTINE cv_sqnorm4

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION ctlvec_norm(ydcv)
TYPE (control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB) :: zz

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:CTLVEC_NORM',0,ZHOOK_HANDLE)
CALL cv_sqnorm1(ydcv,zz)
ctlvec_norm=SQRT(zz)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:CTLVEC_NORM',1,ZHOOK_HANDLE)
END FUNCTION ctlvec_norm

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION maxval_cv(ydcv)
TYPE (control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB) :: zz

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:MAXVAL_CV',0,ZHOOK_HANDLE)
CALL GSTATS(256,0)
zz = MAXVAL(ydcv%data)
CALL MPL_ALLREDUCE(zz,'MAX',CDSTRING='CONTROL_VECTORS_PARA_MOD:MAXVAL_CV')
maxval_cv=zz
CALL GSTATS(256,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:MAXVAL_CV',1,ZHOOK_HANDLE)
END FUNCTION maxval_cv

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION minval_cv(ydcv)
TYPE (control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB) :: zz

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:MINVAL_CV',0,ZHOOK_HANDLE)
CALL GSTATS(256,0)
zz = MINVAL(ydcv%data)
CALL MPL_ALLREDUCE(zz,'MIN',CDSTRING='CONTROL_VECTORS_PARA_MOD:MINVAL_CV')
minval_cv=zz
CALL GSTATS(256,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:MINVAL_CV',1,ZHOOK_HANDLE)
END FUNCTION minval_cv

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION sum_cv(ydcv)
TYPE (control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB) :: zz

! At the moment, this function is only used to print diagnostics in
! m1qn3 if impres>=5 which is not the case in the IFS by default.
! It is NOT reproducible.

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:SUM_CV',0,ZHOOK_HANDLE)
CALL GSTATS(256,0)
zz=SUM(ydcv%data(:))
CALL MPL_ALLREDUCE(zz,'SUM',LDREPROD=.false., &
                 & CDSTRING='CONTROL_VECTORS_PARA_MOD:SUM_CV')
sum_cv = zz
CALL GSTATS(256,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:SUM_CV',1,ZHOOK_HANDLE)
END FUNCTION sum_cv

! ------------------------------------------------------------------

END MODULE CONTROL_VECTORS_PARA_MOD
