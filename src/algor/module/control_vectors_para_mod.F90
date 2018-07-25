MODULE CONTROL_VECTORS_PARA_MOD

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
!     M.Hamrud   25-Aug-2009 Remove use of DOT_PRODUCT_CTLVEC for most cases,
!                use simple dot-product or reproducible sum instead
!     M.Fisher   15-Feb-2013 Put globals into structures
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPRB, JPIM
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMLUN,  ONLY : NULOUT
USE YOMMP0  , ONLY: MYPROC
USE MPL_MODULE, ONLY: MPL_ALLREDUCE,MPL_MYRANK,MPL_NPROC,MPL_ABORT
USE ORDER_INDEPENDENT_SUMMATION_MOD, ONLY  : ORDER_INDEP_DOT_PRODUCT
USE CONTROL_VECTORS_BASE_MIX, ONLY: CONTROL_VECTOR, &
                              & ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC, CHECK
IMPLICIT NONE
PRIVATE
PUBLIC DOT_PRODUCT, MAXVAL, MINVAL, SUM, CTLVEC_SQNORM, CTLVEC_NORM

! ------------------------------------------------------------------

INTERFACE DOT_PRODUCT
MODULE PROCEDURE dot_product_cv_cv, dot_product_weight,dot_product_cvs_cv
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
REAL(KIND=JPRB) :: zz
INTEGER(KIND=JPIM) :: jj,ilen,ileng

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_CV_CV',0,ZHOOK_HANDLE)

CALL check(ydcv1,ydcv2)

CALL DPLENS(ydcv1,ilen,ileng)
IF(ydcv1%struct%lrepro) THEN
  dot_product_cv_cv= ORDER_INDEP_DOT_PRODUCT(ydcv1%data(1:ilen),ydcv2%data(1:ilen),KNG=ileng)
ELSE
  call gstats(1962,0)
  zz=0.0_jprb
  do jj=1,ilen
    zz=zz+ydcv1%data(jj)*ydcv2%data(jj)
  enddo
  call gstats(1962,1)
  call gstats_barrier(746)
  call gstats(657,0)
  CALL MPL_ALLREDUCE(zz,'SUM',LDREPROD=.TRUE.,CDSTRING='DOT_PRODUCT_CV_CV')
  call gstats(657,1)
  call gstats_barrier2(746)
  dot_product_cv_cv=zz
ENDIF

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_CV_CV',1,ZHOOK_HANDLE)
END FUNCTION dot_product_cv_cv

! ------------------------------------------------------------------
FUNCTION dot_product_cvs_cv(ydcv1,ydcv2)
TYPE (control_vector), INTENT(IN) :: ydcv1(:),ydcv2
REAL(KIND=JPRB) :: dot_product_cvs_cv(size(ydcv1))
REAL(KIND=JPRB) :: zz(size(ydcv1))
INTEGER(KIND=JPIM) :: jj,ilen,ileng,isize1,ja

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_CVS_CV',0,ZHOOK_HANDLE)

CALL check(ydcv1(1),ydcv2)
isize1=size(ydcv1)
CALL DPLENS(ydcv2,ilen,ileng)
IF(ydcv2%struct%lrepro) THEN
  DO JA=1,isize1
    dot_product_cvs_cv(JA)= ORDER_INDEP_DOT_PRODUCT(ydcv1(JA)%data(1:ilen),ydcv2%data(1:ilen),KNG=ileng)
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
  dot_product_cvs_cv(:)=zz(:)
ENDIF

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_CVS_CV',1,ZHOOK_HANDLE)

END FUNCTION dot_product_cvs_cv

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION dot_product_weight(ydcv1,ydcv2,ydw)
TYPE (control_vector), INTENT(IN) :: ydcv1,ydcv2,ydw
REAL(KIND=JPRB) :: zz
INTEGER(KIND=JPIM) :: jj,ilen,ileng

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_WEIGHT',0,ZHOOK_HANDLE)
CALL check(ydcv1,ydcv2)
CALL DPLENS(ydcv1,ilen,ileng)
IF(ydcv1%struct%lrepro) THEN
  dot_product_weight = &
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
  CALL MPL_ALLREDUCE(zz,'SUM',LDREPROD=.TRUE.,CDSTRING='DOT_PRODUCT_CV_CV')
  call gstats(657,1)
  call gstats_barrier2(746)
  dot_product_weight=zz
ENDIF
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DOT_PRODUCT_WEIGHT',1,ZHOOK_HANDLE)
END FUNCTION dot_product_weight

! ------------------------------------------------------------------

SUBROUTINE cv_sqnorm1(ydcv,pnorm)
TYPE (control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB), INTENT(OUT) :: pnorm
REAL(KIND=JPRB) :: zz1,zz2,zz3,zz4,zz5,zz6
REAL(KIND=JPRB) :: zza

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:CV_SQNORM1',0,ZHOOK_HANDLE)
CALL check(ydcv)
CALL dot_product_ctlvec(ydcv,ydcv,zz1,zz2,zz3,zz4,zz5,zz6,zza,.true.)
IF (ydcv%nalpha>0) then
pnorm=zz1+zz2+zz3+zz4+zz5+zz6+zza
ELSE
pnorm=zz1+zz2+zz3+zz4+zz5+zz6  
ENDIF


IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:CV_SQNORM1',1,ZHOOK_HANDLE)
END SUBROUTINE cv_sqnorm1

! ------------------------------------------------------------------

SUBROUTINE cv_sqnorm4(ydcv,pnorm1,pnorm2,pnorm3,pnorm4,pnorm5,pnorm6,&
    & proda)
TYPE (control_vector), INTENT(IN) :: ydcv
REAL(KIND=JPRB), INTENT(OUT) :: pnorm1,pnorm2,pnorm3,pnorm4,pnorm5,pnorm6
REAL(KIND=JPRB), OPTIONAL, INTENT(OUT) :: proda
REAL(KIND=JPRB) :: zza

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:CV_SQNORM4',0,ZHOOK_HANDLE)
CALL check(ydcv)
CALL dot_product_ctlvec(ydcv,ydcv,&
  & pnorm1,pnorm2,pnorm3,pnorm4,pnorm5,pnorm6,zza,.true.)

IF (PRESENT(proda))  proda=zza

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

SUBROUTINE dplens(ydcv,klen,kleng)

! Adjusts length of control variable used in dot-product to avoid 
! double counting for the parts of the contol variable that is replicated
! on different mpi tasks (currently VarBC part and in a more complex way
! the mean winds for Aladin)

TYPE (control_vector), INTENT(IN) :: ydcv ! Control variable
INTEGER(KIND=JPIM),INTENT(OUT) :: klen    ! Adjusted local lenght of ctv
INTEGER(KIND=JPIM),INTENT(OUT) :: kleng   ! Adjusted global lenght of ctv

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DPLENS',0,ZHOOK_HANDLE)

! Avoid counting VarBC ctl var more than once
if(ydcv%struct%myproc == 1) then
  klen=ydcv%nsizel
else
  klen=ydcv%nsizel-ydcv%npara
endif
IF (ydcv%lam1d) THEN
  !CALL MPL_ABORT('NEEDS ALADIN CHECKING /MH')
  !Avoid counting mean winds more than once (not tested)
  if(ydcv%struct%mysetw /= 1) then
    klen=klen-ydcv%struct%nflevl*ydcv%ns1d
  endif
ENDIF
IF(ydcv%struct%lrepro) THEN
!Adjustments to global length should reflect those above for local lenghts
  kleng=ydcv%nsizeg-(ydcv%struct%nproc-1)*ydcv%npara  
  IF (ydcv%lam1d)  kleng=kleng-(ydcv%struct%nprtrw-1)*ydcv%struct%nflevg*ydcv%ns1d
ENDIF
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_PARA_MOD:DPLENS',1,ZHOOK_HANDLE)
END SUBROUTINE dplens
! ------------------------------------------------------------------

END MODULE CONTROL_VECTORS_PARA_MOD
