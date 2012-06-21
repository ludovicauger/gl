SUBROUTINE CVAR2INAD (PVAZG)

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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVAPARAM, SCALPSQRT_DV, RSCALPSQRT_DV
USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,SKFROT   ,SKFMAT   ,SKFSUBMAT
USE YOMVAR   , ONLY : LTOVSCV, LMODERR
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
USE YOMANCS  , ONLY : RMDI
USE YEMVARGP , ONLY : LEVARGP
USE YOMMP    , ONLY : MYLEVS
USE ESTIM_PARAM, ONLY: ESTPARAM, EPARAMMN
USE MODEL_ERROR, ONLY: LQEQB, SPMODERR
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM
USE MPL_MODULE

IMPLICIT NONE

TYPE(control_vector), INTENT(INOUT) :: PVAZG

TYPE(control_vector) :: ZVAZX
REAL_B :: ZWORK1(NSKFVECS)
REAL_B :: ZPS
INTEGER_M :: JI, JJ, ii, idim

!     ------------------------------------------------------------------

CALL ALLOCATE_CTLVEC(ZVAZX)

IF (LTOVSCV) THEN
  WHERE (TOVSCVER(:,:)/=RMDI) TOVSCVX(:,:)=TOVSCVX(:,:)*TOVSCVER(:,:)
ENDIF

IF (LMODERR) CALL CVARMERRIN(SPMODERR)

IF (NVAPARAM>0) THEN
  CALL MPL_ALLREDUCE(ESTPARAM,'SUM',LDREPROD=.FALSE.)
  DO ii=1,NVAPARAM
    ESTPARAM(ii) = ESTPARAM(ii) * EPARAMMN(ii)
  ENDDO
ENDIF

! Store in proper arrays
CALL CAININ(ZVAZX)

idim=SIZE(ZVAZX%initcv)
CALL SQRTBINAD(idim,ZVAZX%initcv)

IF (LMODERR.AND.LQEQB) THEN
  idim=SIZE(ZVAZX%moderr)
  CALL SQRTBINAD(idim,ZVAZX%moderr)
ENDIF

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  ZVAZX%data = ZVAZX%data * SCALPSQRT_DV%data

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(ZVAZX,SKFROT(JJ))
    ZVAZX%data = ZVAZX%data - ZPS*SKFROT(JJ)%data
  ENDDO

  CALL ALLGATHER_CVSECTION(ZVAZX,ZWORK1,1,NSKFVECS)

  DO JJ=1,NSKFVECS
    ZWORK1(JJ) = ZWORK1(JJ) + DOT_PRODUCT(SKFMAT(JJ),ZVAZX)
  ENDDO

  DO ji=1,NSKFVECS
    ZWORK1(ji) = ZWORK1(ji)/SKFSUBMAT(ji,ji)
    DO jj=ji+1,NSKFVECS
      ZWORK1(jj) = ZWORK1(jj) - ZWORK1(ji)*SKFSUBMAT(ji,jj)
    ENDDO
  ENDDO

  CALL SET_CVSECTION(ZWORK1,ZVAZX,1,NSKFVECS)

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(ZVAZX,SKFROT(JJ))
    ZVAZX%data = ZVAZX%data - ZPS*SKFROT(JJ)%data
  ENDDO

  PVAZG%data = PVAZG%data + ZVAZX%data * RSCALPSQRT_DV%data
ELSE
  PVAZG%data = PVAZG%data + ZVAZX%data
ENDIF

CALL DEALLOCATE_CTLVEC(ZVAZX)

RETURN
END SUBROUTINE CVAR2INAD
