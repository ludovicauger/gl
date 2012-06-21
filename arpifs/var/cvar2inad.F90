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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCVA   , ONLY : NVAPARAM, YSCALPSQRT, YRSCALPSQRT
USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,YSKFROT   ,YSKFMAT   ,SKFSUBMAT
USE YOMVAR   , ONLY : LTOVSCV, LMODERR
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
USE YOMANCS  , ONLY : RMDI
USE ESTIM_PARAM, ONLY: ESTPARAM, EPARAMMN
USE MODEL_ERROR, ONLY: LQEQB, SPMODERR
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM
USE MPL_MODULE

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZG 
TYPE(control_vector) :: YL_ZVAZX
REAL(KIND=JPRB) :: ZWORK1(NSKFVECS)
REAL(KIND=JPRB) :: ZPS
INTEGER(KIND=JPIM) :: JI, JJ, ii, idim
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cainin.intfb.h"
#include "cvarmerrin.intfb.h"
#include "sqrtbinad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2INAD',0,ZHOOK_HANDLE)
CALL ALLOCATE_CTLVEC(YL_ZVAZX)

IF (LTOVSCV) THEN
  WHERE (TOVSCVER(:,:)/=RMDI) TOVSCVX(:,:)=TOVSCVX(:,:)*TOVSCVER(:,:)
ENDIF

IF (LMODERR) CALL CVARMERRIN(SPMODERR)

IF (NVAPARAM>0) THEN
  CALL MPL_ALLREDUCE(ESTPARAM,'SUM',LDREPROD=.FALSE.,CDSTRING='CVAR2INAD:')
  DO ii=1,NVAPARAM
    ESTPARAM(ii) = ESTPARAM(ii) * EPARAMMN(ii)
  ENDDO
ENDIF

! Store in proper arrays
CALL CAININ(YL_ZVAZX)

idim=SIZE(YL_ZVAZX%initcv)
CALL SQRTBINAD(idim,YL_ZVAZX%initcv)

IF (LMODERR.AND.LQEQB) THEN
  idim=SIZE(YL_ZVAZX%moderr)
  CALL SQRTBINAD(idim,YL_ZVAZX%moderr)
ENDIF

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  YL_ZVAZX%data = YL_ZVAZX%data * YSCALPSQRT%data

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(YL_ZVAZX,YSKFROT(JJ))
    YL_ZVAZX%data = YL_ZVAZX%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  CALL ALLGATHER_CVSECTION(YL_ZVAZX,ZWORK1,1,NSKFVECS)

  DO JJ=1,NSKFVECS
    ZWORK1(JJ) = ZWORK1(JJ) + DOT_PRODUCT(YSKFMAT(JJ),YL_ZVAZX)
  ENDDO

  DO ji=1,NSKFVECS
    ZWORK1(ji) = ZWORK1(ji)/SKFSUBMAT(ji,ji)
    DO jj=ji+1,NSKFVECS
      ZWORK1(jj) = ZWORK1(jj) - ZWORK1(ji)*SKFSUBMAT(ji,jj)
    ENDDO
  ENDDO

  CALL SET_CVSECTION(ZWORK1,YL_ZVAZX,1,NSKFVECS)

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(YL_ZVAZX,YSKFROT(JJ))
    YL_ZVAZX%data = YL_ZVAZX%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  YDVAZG%data = YDVAZG%data + YL_ZVAZX%data * YRSCALPSQRT%data
ELSE
  YDVAZG%data = YDVAZG%data + YL_ZVAZX%data
ENDIF

CALL DEALLOCATE_CTLVEC(YL_ZVAZX)

IF (LHOOK) CALL DR_HOOK('CVAR2INAD',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2INAD
