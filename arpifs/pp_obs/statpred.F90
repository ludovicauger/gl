SUBROUTINE statpred
!-----------------------------------------------------------------------
!   STATPRED - Finalize and print bias predictor statistics
!
!   Purpose. 
!   --------
!   Finalizes bias predictor statistics collected in BIASPRED
!
!   Interface.
!   ----------
!   CALL STATPRED ()
!
!   Implicit input:  
!      CPREDDESC - predictor descriptors
!      PPREDNORM - predictor scaling constants
!      MPREDXCNT - matrix with sample counts
!      APREDMEAN - predictor sums
!      APREDXCOV - predictor products
!
!   Implicit output: 
!      APREDMEAN - predictor means
!      APREDXCOV - predictor covariances
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomlun ,  ONLY : nulout
USE yomancs,  ONLY : rmdi 
USE yomvarbc, ONLY : JPMXNPRED , CPREDDESC, PPREDNORM, &
                   & MPREDXCNT,  APREDMEAN, APREDXCOV, &
                   & MPREDXHST, JPMXNGROUP, NBINS
USE YOMVAR, ONLY : LREPRO4DVAR
USE MPL_MODULE, ONLY : MPL_ALLREDUCE

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: nw = (JPMXNPRED+1)*(JPMXNPRED+1)
REAL(KIND=JPRB)               :: zcorr, zwork(nw)
INTEGER(KIND=JPIM)            :: i, j, ii, iwork(nw),iwork2(JPMXNGROUP*NBINS)
CHARACTER(LEN=8)              :: clpred(0:JPMXNPRED)
REAL(KIND=JPRB)               :: zhook_handle

!------------------------------------------------------------------------

! Sum across processors
! ---------------------
IF (lhook) CALL dr_hook('STATPRED',0,zhook_handle)
ii = 0
DO i = 0, JPMXNPRED
  DO j = i, JPMXNPRED
    ii = ii + 1
    iwork(ii) = MPREDXCNT(i,j)
    zwork(ii) = APREDXCOV(i,j)
 ENDDO
ENDDO
CALL mpl_allreduce(   iwork,'sum',ldreprod=.false.,CDSTRING='STATPRED:')
IF(.NOT.LREPRO4DVAR)THEN
  CALL mpl_allreduce(APREDMEAN,'sum',ldreprod=.true.,CDSTRING='STATPRED:')
  CALL mpl_allreduce(   zwork,'sum',ldreprod=.true.,CDSTRING='STATPRED:')
ENDIF
ii = 0
DO i = 0, JPMXNPRED
  DO j = i, JPMXNPRED
    ii = ii + 1
    MPREDXCNT(i,j) = iwork(ii)
    APREDXCOV(i,j) = zwork(ii)
  ENDDO
ENDDO

ii = 0
DO i = 0, JPMXNGROUP
  DO j = i, NBINS
    ii = ii + 1
    iwork2(ii)= MPREDXHST(i,j)
 ENDDO
ENDDO
CALL mpl_allreduce(   iwork2,'sum',ldreprod=.false.,CDSTRING='STATPRED:')
ii = 0
DO i = 0, JPMXNGROUP
  DO j = i, NBINS
    ii = ii + 1
    MPREDXHST(i,j) = iwork2(ii)
  ENDDO
ENDDO

! Compute predictor means
! ----------------------- 
DO i = 0, JPMXNPRED
  IF (MPREDXCNT(i,i)>0) THEN
    APREDMEAN(i) = APREDMEAN(i)/MPREDXCNT(i,i)
  ELSE
    APREDMEAN(i) = rmdi
  ENDIF
ENDDO

! Compute predictor covariances
! -----------------------------
DO i = 0, JPMXNPRED
  DO j = i, JPMXNPRED
    IF (MPREDXCNT(i,j)>0) THEN
      APREDXCOV(i,j) = APREDXCOV(i,j)/MPREDXCNT(i,j) - APREDMEAN(i)*APREDMEAN(j)
    ELSE
      APREDXCOV(i,j) = rmdi
    ENDIF
    APREDXCOV(j,i) = APREDXCOV(i,j)
  ENDDO
  APREDXCOV(i,i) = max(0.0_JPRB,APREDXCOV(i,i))
ENDDO

! Print predictor descriptions and statistics
! ------------------------------------------- 
WRITE(nulout,'(/,a,/)') 'STATPRED: Bias predictor information:'
DO i = 0, JPMXNPRED
  IF (i<10) THEN
    WRITE(clpred(i),'(a1,i1,6x)') 'p', i
  ELSE
    WRITE(clpred(i),'(a1,i2,5x)') 'p', i
  ENDIF
  IF (i==0) THEN
     WRITE(nulout,'(3a)') TRIM(clpred(0)), ': ', CPREDDESC(0)
  ELSE
    IF (SIZE(PPREDNORM,1)==1) &
     & WRITE(nulout,'(4a,f8.1)') &
     & TRIM(clpred(i)), ': ', CPREDDESC(i), ' divided by ', PPREDNORM(1,i)
    IF (SIZE(PPREDNORM,1)==2) &
     & WRITE(nulout,'(4a,f10.1,a,f10.1)') &
     & TRIM(clpred(i)), ': ', CPREDDESC(i), ' minus ', PPREDNORM(1,i), &
     &                                     ' divided by ', PPREDNORM(2,i)
  ENDIF
ENDDO

WRITE(nulout,'(/,29x,a)') 'cross-correlations:'    
WRITE(nulout,'(3x,a,4x,a,4x,a,3x,99a8)') 'nsample','mean','stdv', clpred

DO i = 0, JPMXNPRED
  IF (MPREDXCNT(i,i)>0) THEN
    clpred(0:JPMXNPRED) = '      '
    DO j = 0, JPMXNPRED
      IF (MPREDXCNT(i,j)>0 .AND. APREDXCOV(i,i)*APREDXCOV(j,j)>0) THEN
        zcorr = APREDXCOV(i,j)/sqrt(APREDXCOV(i,i)*APREDXCOV(j,j))
        WRITE(clpred(j),'(f8.3)') zcorr
      ENDIF
    ENDDO
    WRITE(nulout,'(a,i1,i8,2f8.3,99a8)') &
     & 'p',i,MPREDXCNT(i,i),APREDMEAN(i),sqrt(APREDXCOV(i,i)),clpred  
  ELSE
    WRITE(nulout,'(a,i1,i8)') 'p',i,MPREDXCNT(i,i)
  ENDIF 
ENDDO
IF (lhook) CALL dr_hook('STATPRED',1,zhook_handle)

END SUBROUTINE statpred
