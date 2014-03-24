MODULE JB_CONTROL_VECTORS_PARA_MOD

!   Purpose.
!   --------
!     This module contains the distributed routines associated
!     to the CONTROL_VECTOR type.
!
!   Author.
!   -------
!     M. Fisher
!
!   Modifications.
!   -------------- 
!     Original   09-Aug-2012 Split from CONTROL_VECTORS_PARA_MOD
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPRB, JPIM
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE MPL_MODULE, ONLY: MPL_ALLREDUCE,MPL_MYRANK,MPL_NPROC,MPL_ABORT
USE ORDER_INDEPENDENT_SUMMATION_MOD, ONLY  : ORDER_INDEP_DOT_PRODUCT
USE JB_CONTROL_VECTORS_BASE_MOD, ONLY: JB_CONTROL_VECTOR, &
                              & ALLOCATE_JB_CTLVEC, DEALLOCATE_JB_CTLVEC, CHECK

IMPLICIT NONE
PRIVATE

PUBLIC DOT_PRODUCT, MAXVAL, MINVAL, SUM, JB_CTLVEC_SQNORM, JB_CTLVEC_NORM

! ------------------------------------------------------------------

INTERFACE DOT_PRODUCT
MODULE PROCEDURE dot_product_jbcv_jbcv, dot_product_jbcv_jbcv_weight, dot_product_jbcvs_jbcv
END INTERFACE

INTERFACE MAXVAL
MODULE PROCEDURE maxval_jbcv
END INTERFACE

INTERFACE MINVAL
MODULE PROCEDURE minval_jbcv
END INTERFACE

INTERFACE SUM
MODULE PROCEDURE sum_jbcv
END INTERFACE

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION dot_product_jbcv_jbcv(ydcv1,ydcv2)
TYPE (jb_control_vector), INTENT(IN) :: ydcv1,ydcv2
REAL(KIND=JPRB) :: zz
INTEGER(KIND=JPIM) :: jj,ilen,ileng

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_JBCV_JBCV',0,ZHOOK_HANDLE)

CALL check(ydcv1,ydcv2)

ilen = ydcv1%nsizel
ileng = ydcv1%nsizeg

IF(ydcv1%struct%lrepro) THEN
  dot_product_jbcv_jbcv= ORDER_INDEP_DOT_PRODUCT(ydcv1%data(1:ilen),ydcv2%data(1:ilen),KNG=ileng)
ELSE
  call gstats(1962,0)
  zz=0.0_jprb
  do jj=1,ilen
    zz=zz+ydcv1%data(jj)*ydcv2%data(jj)
  enddo
  call gstats(1962,1)
  call gstats_barrier(746)
  call gstats(657,0)
  CALL MPL_ALLREDUCE(zz,'SUM',LDREPROD=.TRUE.,CDSTRING='DOT_PRODUCT_JBCV_JBCV')
  call gstats(657,1)
  call gstats_barrier2(746)
  dot_product_jbcv_jbcv=zz
ENDIF

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_JBCV_JBCV',1,ZHOOK_HANDLE)
END FUNCTION dot_product_jbcv_jbcv

! ------------------------------------------------------------------
FUNCTION dot_product_jbcvs_jbcv(ydcv1,ydcv2)
TYPE (jb_control_vector), INTENT(IN) :: ydcv1(:),ydcv2
REAL(KIND=JPRB) :: dot_product_jbcvs_jbcv(size(ydcv1))
REAL(KIND=JPRB) :: zz(size(ydcv1))
INTEGER(KIND=JPIM) :: jj,ilen,ileng,isize1,ja

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_CVS_CV',0,ZHOOK_HANDLE)

CALL check(ydcv1(1),ydcv2)
isize1=size(ydcv1)

ilen = ydcv1(1)%nsizel
ileng = ydcv1(1)%nsizeg

IF(ydcv1(1)%struct%lrepro) THEN
  DO JA=1,isize1
    dot_product_jbcvs_jbcv(JA)= ORDER_INDEP_DOT_PRODUCT(ydcv1(JA)%data(1:ilen),ydcv2%data(1:ilen),KNG=ileng)
  ENDDO
ELSE
  call gstats(1234,0)
  zz(:)=0.0_jprb
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JA,JJ)
  DO JA=1,isize1
    do jj=1,ilen
      zz(JA)=zz(JA)+ydcv1(JA)%data(jj)*ydcv2%data(jj)
    enddo
  enddo
!$OMP END PARALLEL DO 
  call gstats(1234,1)
  call gstats_barrier(746)
  call gstats(657,0)
  CALL MPL_ALLREDUCE(zz,'SUM',LDREPROD=.TRUE.,CDSTRING='DOT_PRODUCT_CV_CV')
  call gstats(657,1)
  call gstats_barrier2(746)
  dot_product_jbcvs_jbcv(:)=zz(:)
ENDIF

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_CVS_CV',1,ZHOOK_HANDLE)

END FUNCTION dot_product_jbcvs_jbcv

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION dot_product_jbcv_jbcv_weight(ydcv1,ydcv2,ydw)
TYPE (jb_control_vector), INTENT(IN) :: ydcv1,ydcv2,ydw
REAL(KIND=JPRB) :: zz
INTEGER(KIND=JPIM) :: jj,ilen,ileng

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_JBCV_JBCV_WEIGHT',0,ZHOOK_HANDLE)
CALL check(ydcv1,ydcv2)

ilen = ydcv1%nsizel
ileng = ydcv1%nsizeg

IF(ydcv1%struct%lrepro) THEN
  dot_product_jbcv_jbcv_weight = &
   & ORDER_INDEP_DOT_PRODUCT(ydcv1%data(1:ilen),ydcv2%data(1:ilen),pw=ydw%data(1:ilen),KNG=ileng)
ELSE
  call gstats(1962,0)
  zz=0.0_jprb
  do jj=1,ilen
    zz=zz+ydcv1%data(jj)*ydcv2%data(jj)*ydw%data(jj)
  enddo
  call gstats(1962,1)
  call gstats_barrier(746)
  call gstats(657,0)
  CALL MPL_ALLREDUCE(zz,'SUM',LDREPROD=.TRUE.,CDSTRING='DOT_PRODUCT_JBCV_JBCV_WEIGHT')
  call gstats(657,1)
  call gstats_barrier2(746)
  dot_product_jbcv_jbcv_weight=zz
ENDIF
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_JBCV_JBCV_WEIGHT',1,ZHOOK_HANDLE)
END FUNCTION dot_product_jbcv_jbcv_weight

! ------------------------------------------------------------------

SUBROUTINE jb_ctlvec_sqnorm(ydcv,pnorm)
TYPE (jb_control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB), INTENT(OUT) :: pnorm

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:JB_CTLVEC_SQNORM',0,ZHOOK_HANDLE)
CALL check(ydcv)
!CALL dot_product_jb_ctlvec(ydcv,ydcv,pnorm,.true.)

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:JB_CTLVEC_SQNORM',1,ZHOOK_HANDLE)
END SUBROUTINE jb_ctlvec_sqnorm

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION jb_ctlvec_norm(ydcv)
TYPE (jb_control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB) :: zz

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:JB_CTLVEC_NORM',0,ZHOOK_HANDLE)
CALL jb_ctlvec_sqnorm(ydcv,zz)
jb_ctlvec_norm=SQRT(zz)

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:JB_CTLVEC_NORM',1,ZHOOK_HANDLE)
END FUNCTION jb_ctlvec_norm

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION maxval_jbcv(ydcv)
TYPE (jb_control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB) :: zz

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:MAXVAL_JBCV',0,ZHOOK_HANDLE)
CALL GSTATS(256,0)
zz = MAXVAL(ydcv%data)
CALL MPL_ALLREDUCE(zz,'MAX',CDSTRING='JB_CONTROL_VECTORS_PARA_MOD:MAXVAL_JBCV')
maxval_jbcv=zz
CALL GSTATS(256,1)

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:MAXVAL_JBCV',1,ZHOOK_HANDLE)
END FUNCTION maxval_jbcv

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION minval_jbcv(ydcv)
TYPE (jb_control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB) :: zz

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:MINVAL_CV',0,ZHOOK_HANDLE)
CALL GSTATS(256,0)
zz = MINVAL(ydcv%data)
CALL MPL_ALLREDUCE(zz,'MIN',CDSTRING='JB_CONTROL_VECTORS_PARA_MOD:MINVAL_JBCV')
minval_jbcv=zz
CALL GSTATS(256,1)

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:MINVAL_JBCV',1,ZHOOK_HANDLE)
END FUNCTION minval_jbcv

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION sum_jbcv(ydcv)
TYPE (jb_control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB) :: zz

! At the moment, this function is only used to print diagnostics in
! m1qn3 if impres>=5 which is not the case in the IFS by default.
! It is NOT reproducible.

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:SUM_JBCV',0,ZHOOK_HANDLE)
CALL GSTATS(256,0)
zz=SUM(ydcv%data(:))
CALL MPL_ALLREDUCE(zz,'SUM',LDREPROD=.false., &
                 & CDSTRING='JB_CONTROL_VECTORS_PARA_MOD:SUM_JBCV')
sum_jbcv = zz
CALL GSTATS(256,1)

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_PARA_MOD:SUM_JBCV',1,ZHOOK_HANDLE)
END FUNCTION sum_jbcv

! ------------------------------------------------------------------

END MODULE JB_CONTROL_VECTORS_PARA_MOD
