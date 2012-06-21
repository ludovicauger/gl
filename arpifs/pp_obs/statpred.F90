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
!      preddesc - predictor descriptors
!      prednorm - predictor scaling constants
!      predxcnt - matrix with sample counts
!      predmean - predictor sums
!      predxcov - predictor products
!
!   Implicit output: 
!      predmean - predictor means
!      predxcov - predictor covariances
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
!   Modifications.
!   --------------
!   Original    2004/03/19
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomlun ,  ONLY : nulout
USE yomancs,  ONLY : rmdi 
USE yomvarbc, ONLY : mxnpred , preddesc, prednorm, &
                   & predxcnt, predmean, predxcov
USE mpl_module

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: nw = (mxnpred+1)*(mxnpred+1)
REAL(KIND=JPRB)               :: zcorr, zwork(nw)
INTEGER(KIND=JPIM)            :: i, j, ii, iwork(nw)
CHARACTER(LEN=8)              :: clpred(0:mxnpred)
REAL(KIND=JPRB)               :: zhook_handle

!------------------------------------------------------------------------

! Sum across processors
! ---------------------
IF (lhook) CALL dr_hook('STATPRED',0,zhook_handle)
ii = 0
DO i = 0, mxnpred
  DO j = i, mxnpred
    ii = ii + 1
    iwork(ii) = predxcnt(i,j)
    zwork(ii) = predxcov(i,j)
  ENDDO
ENDDO
CALL mpl_allreduce(   iwork,'sum',ldreprod=.false.,CDSTRING='STATPRED:')
CALL mpl_allreduce(predmean,'sum',ldreprod=.false.,CDSTRING='STATPRED:')
CALL mpl_allreduce(   zwork,'sum',ldreprod=.false.,CDSTRING='STATPRED:')
ii = 0
DO i = 0, mxnpred
  DO j = i, mxnpred
    ii = ii + 1
    predxcnt(i,j) = iwork(ii)
    predxcov(i,j) = zwork(ii)
  ENDDO
ENDDO

! Compute predictor means
! ----------------------- 
DO i = 0, mxnpred
  IF (predxcnt(i,i)>0) THEN
    predmean(i) = predmean(i)/predxcnt(i,i)
  ELSE
    predmean(i) = rmdi
  ENDIF
ENDDO

! Compute predictor covariances
! -----------------------------
DO i = 0, mxnpred
  DO j = i, mxnpred
    IF (predxcnt(i,j)>0) THEN
      predxcov(i,j) = predxcov(i,j)/predxcnt(i,j) - predmean(i)*predmean(j)
    ELSE
      predxcov(i,j) = rmdi
    ENDIF
    predxcov(j,i) = predxcov(i,j)
  ENDDO
  predxcov(i,i) = max(0.0_JPRB,predxcov(i,i))
ENDDO

! Print predictor descriptions and statistics
! ------------------------------------------- 
WRITE(nulout,'(/,a,/)') 'STATPRED: Bias predictor information:'
DO i = 0, mxnpred
  IF (i<10) THEN
    WRITE(clpred(i),'(a1,i1,6x)') 'p', i
  ELSE
    WRITE(clpred(i),'(a1,i2,5x)') 'p', i
  ENDIF
  IF (i==0) THEN
     WRITE(nulout,'(3a)') TRIM(clpred(0)), ': ', preddesc(0)
  ELSE
    IF (SIZE(prednorm,1)==1) &
     & WRITE(nulout,'(4a,f8.1)') &
     & TRIM(clpred(i)), ': ', preddesc(i), ' divided by ', prednorm(1,i)
    IF (SIZE(prednorm,1)==2) &
     & WRITE(nulout,'(4a,f8.1,a,f8.1)') &
     & TRIM(clpred(i)), ': ', preddesc(i), ' minus ', prednorm(1,i), &
     &                                     ' divided by ', prednorm(2,i)
  ENDIF
ENDDO

WRITE(nulout,'(/,29x,a)') 'cross-correlations:'    
WRITE(nulout,'(3x,a,4x,a,4x,a,3x,99a8)') 'nsample','mean','stdv', clpred

DO i = 0, mxnpred
  IF (predxcnt(i,i)>0) THEN
    clpred(0:mxnpred) = '      '
    DO j = 0, mxnpred
      IF (predxcnt(i,j)>0 .AND. predxcov(i,i)*predxcov(j,j)>0) THEN
        zcorr = predxcov(i,j)/sqrt(predxcov(i,i)*predxcov(j,j))
        WRITE(clpred(j),'(f8.3)') zcorr
      ENDIF
    ENDDO
    WRITE(nulout,'(a,i1,i8,2f8.3,99a8)') &
     & 'p',i,predxcnt(i,i),predmean(i),sqrt(predxcov(i,i)),clpred  
  ELSE
    WRITE(nulout,'(a,i1,i8)') 'p',i,predxcnt(i,i)
  ENDIF 
ENDDO
IF (lhook) CALL dr_hook('STATPRED',1,zhook_handle)

END SUBROUTINE statpred
