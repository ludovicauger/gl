SUBROUTINE CVAR2INAD (YDVAZG)

!     CVAR2INAD : Transformation of model fields, inverse adjoint

!     Purpose: Transform from Jb-normalized departures w.r.t. background
!     --------           to model variables

!     Externals: CVARU2IAD BALVERTAD BALSTATAD CVARU3IAD
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications:
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  21:02:92 - Use of eigenvectors of vertical correlations
!        Bill Heckley  15:06:92 - Remove the 2 delta eta wave in the T feled
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley, Erik Andersson, Philippe Courtier 07:06:93 - revised
!                                 approach to 2 delta eta noise problem
!        Mike Fisher   95-01-20   LSUBFG and CALL MLTEPSINAD
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne.1, cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2IAD and MLTEPSINAD
!        F. Bouttier   96-07-17   Clean comments
!        John Derber   96-07-17   No call to MLTEPS if LSTABAL
!        John Derber   96-08-27   No call to CVARU2I if LSTABAL
!        F. Bouttier   96-12-13   Change STABAL scalar product
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!        M. Siroka     98-06-16   LSTABAL & LELAM
!        Mike Fisher 2000-10-26   Jb vertical coordinate
!        Mike Fisher 2001-12-03   Omega-equation balance operator
!        Y.Tremolet  2002-08-05   Use control_vectors.
!        D. Dee      2003-12-12   Variational bias correction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher      17-Mar-2004 Wavelet Jb
!        Y.Tremolet    18-Mar-2004 Model error change of variable
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control variable
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCVA   , ONLY : YSCALPSQRT, YRSCALPSQRT, NVATOVV, NVA1D
USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,YSKFROT   ,YSKFMAT   ,SKFSUBMAT
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, LVARBC, LTSCV
USE YOMVARBC , ONLY : YVARBC, NOBGROUP, NOBPARAM
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
USE YOMDIMO , ONLY  : NOBTOV   ,NOBNTV
USE YOMSP, ONLY: SPA1
USE YOMDIM  , ONLY: NFLEVL
USE MODEL_ERROR, ONLY: LQEQB, ALPHAQ
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR, DOT_PRODUCT, ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC
USE CONTROL_VECTORS_COMM, ONLY : ALLGATHER_CVSECTION, SET_CVSECTION
USE YOMTS,  ONLY: TSCVX, TSCVER


IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZG 
TYPE(control_vector) :: YL_ZVAZG
REAL(KIND=JPRB) :: ZWORK1(NSKFVECS)
REAL(KIND=JPRB) :: ZPS,ZZ
INTEGER(KIND=JPIM) :: ii, JI, JJ, jf, js, jg, ibeg, iend
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cvarbcinad.intfb.h"
#include "sqrtbinad.intfb.h"
#include "sqrtqinad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2INAD',0,ZHOOK_HANDLE)
CALL ALLOCATE_CTLVEC(YL_ZVAZG)
YL_ZVAZG%data = 0.0_JPRB

! Parameters to be estimated

IF (LVARBC) THEN ! Obs bias parameters
  CALL CVARBCINAD
  IF (nobparam/=SIZE(YL_ZVAZG%params)) &
   & CALL ABOR1('CVAR2INAD: Parameter section of control variable wrong length')
  ibeg = 1
  DO jg = 1, nobgroup
    iend = ibeg + yvarbc(jg)%nparam - 1
    YL_ZVAZG%params(ibeg:iend) = yvarbc(jg)%params
    ibeg = iend + 1
  ENDDO
ENDIF

! MEAN WIND (LAM)

IF (YDVAZG%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO js=1,NFLEVL
      ii=ii+1
      YL_ZVAZG%lamcv(ii) = SPA1(js,jf)
    ENDDO
  ENDDO
ENDIF


! TOVS control variable

IF (YDVAZG%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      IF (TOVSCVER(js,jf)/=RMDI) THEN
        YL_ZVAZG%tovscv(ii) = TOVSCVX(js,jf) * TOVSCVER(js,jf)
      ENDIF
    ENDDO
  ENDDO
ENDIF

! TS control variable


IF (YDVAZG%ltscv) THEN
  ii=0
    DO js=1,NOBNTV
      ii=ii+1
      IF (TSCVER/=RMDI) THEN
        YL_ZVAZG%tscv(ii) = TSCVX(js) * TSCVER
      ENDIF
  ENDDO
ENDIF

! Model Error
IF (YL_ZVAZG%LMODERR) THEN
  IF (LQEQB) THEN
    CALL ABOR1('CVAR2INAD: SQRTBINAD cannot be called twice anymore...')
    IF (SIZE(YL_ZVAZG%moderr)/=SIZE(YL_ZVAZG%initcv)) &
      & CALL ABOR1('CVAR2INAD: Q=B impossible')
    zz=1.0_JPRB/ALPHAQ
    YL_ZVAZG%moderr(:)=zz*YL_ZVAZG%moderr(:)
    CALL SQRTBINAD(YL_ZVAZG)
  ELSE
    CALL SQRTQINAD(YL_ZVAZG)
  ENDIF
ENDIF

! Initial condition
IF (YL_ZVAZG%LINITCV) THEN
  CALL SQRTBINAD(YL_ZVAZG)
ENDIF

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  YL_ZVAZG%data = YL_ZVAZG%data * YSCALPSQRT%data

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(YL_ZVAZG,YSKFROT(JJ))
    YL_ZVAZG%data = YL_ZVAZG%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  CALL ALLGATHER_CVSECTION(YL_ZVAZG,ZWORK1,1,NSKFVECS)

  DO JJ=1,NSKFVECS
    ZWORK1(JJ) = ZWORK1(JJ) + DOT_PRODUCT(YSKFMAT(JJ),YL_ZVAZG)
  ENDDO

  DO ji=1,NSKFVECS
    ZWORK1(ji) = ZWORK1(ji)/SKFSUBMAT(ji,ji)
    DO jj=ji+1,NSKFVECS
      ZWORK1(jj) = ZWORK1(jj) - ZWORK1(ji)*SKFSUBMAT(ji,jj)
    ENDDO
  ENDDO

  CALL SET_CVSECTION(ZWORK1,YL_ZVAZG,1,NSKFVECS)

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(YL_ZVAZG,YSKFROT(JJ))
    YL_ZVAZG%data = YL_ZVAZG%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  YDVAZG%data = YDVAZG%data + YL_ZVAZG%data * YRSCALPSQRT%data
ELSE
  YDVAZG%data = YDVAZG%data + YL_ZVAZG%data
ENDIF

CALL DEALLOCATE_CTLVEC(YL_ZVAZG)

IF (LHOOK) CALL DR_HOOK('CVAR2INAD',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2INAD
