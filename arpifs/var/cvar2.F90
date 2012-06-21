SUBROUTINE CVAR2 (YDVAZX)

!     CVAR2 : Transformation of model fields

!     Purpose: Transform from model variables
!     --------           to Jb-normalized departures w.r.t. background

!     Externals: SUBBGS CVARU2 BALSTAT BALVERTI CVARU3
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley  07:06:93   separation of code into lower level routines
!        Mike Fisher   95-01-20   LSUBBG and CALL MLTEPS
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne. 1, cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2 and MLTEPS
!        F. Bouttier   96-07-17   Clean comments
!        F. Bouttier   96-12-13   Implement LSTABAL option
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!        M. Siroka     98-05-13   LELAM for LSTABAL option
!        Mike Fisher 2000-10-26   Jb vertical coordinate
!        Mike Fisher 2001-12-03   Omega-equation balance operator
!        Y.Tremolet  2002-08-05   Use control_vectors.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMJG    , ONLY : LSUBBG
USE YOMCVA   , ONLY : NVAPARAM, YSCALPSQRT, YRSCALPSQRT
USE YOMSKF   , ONLY : LSKF, NSKFVECS, YSKFROT, YSKFMAT, SKFSUBMAT
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, LMODERR
USE ESTIM_PARAM, ONLY: ESTPARAM, EPARAMMN
USE MODEL_ERROR, ONLY: LQEQB, SPMODERR
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
REAL(KIND=JPRB) :: ZWORK1(NSKFVECS), ZWORK2(NSKFVECS)

INTEGER(KIND=JPIM) :: ii, JI, JJ, idim
REAL(KIND=JPRB) :: ZPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cainin.intfb.h"
#include "cvarmerr.intfb.h"
#include "sqrtb.intfb.h"
#include "subbgs.intfb.h"

!     ------------------------------------------------------------------

!     1.    Convert X into X-Xb : subtract background
!           ------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2',0,ZHOOK_HANDLE)
IF (LSUBBG) CALL SUBBGS

!     3.    Apply B matrix
!           --------------
IF (LTOVSCV) THEN
  WHERE (TOVSCVER(:,:)/=RMDI) TOVSCVX(:,:)=TOVSCVX(:,:)/TOVSCVER(:,:)
ENDIF

DO ii=1,NVAPARAM
  ESTPARAM(ii) = ESTPARAM(ii) / EPARAMMN(ii)
ENDDO

IF (LMODERR) CALL CVARMERR(SPMODERR)

CALL CAININ(YDVAZX)

idim=SIZE(YDVAZX%initcv)
CALL SQRTB(idim,YDVAZX%initcv)

IF (LMODERR.AND.LQEQB) THEN
  idim=SIZE(YDVAZX%moderr)
  CALL SQRTB(idim,YDVAZX%moderr)
ENDIF

!     4.    Simplified Kalman Filter
!           ------------------------
IF (LSKF) THEN
  YDVAZX%data = YDVAZX%data * YSCALPSQRT%data

!*     Apply the rotation matrix

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(YDVAZX,YSKFROT(JJ))
    YDVAZX%data = YDVAZX%data - ZPS*YSKFROT(JJ)%data
  ENDDO

!*     Apply the square root inverse covariance matrix

  CALL ALLGATHER_CVSECTION(YDVAZX,ZWORK1,1,NSKFVECS)

  DO jj=1,NSKFVECS
    YDVAZX%data(:) = YDVAZX%data(:) + YSKFMAT(jj)%data(:)*ZWORK1(jj)
  ENDDO

  ZWORK2(:)=0.0_JPRB
  DO ji=1,NSKFVECS
    DO jj=ji,NSKFVECS
      ZWORK2(ji) = ZWORK2(ji) + SKFSUBMAT(ji,jj)*ZWORK1(jj)
    ENDDO
  ENDDO

  CALL SET_CVSECTION(ZWORK2,YDVAZX,1,NSKFVECS)

!*     Apply the inverse of the rotation matrix

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(YDVAZX,YSKFROT(JJ))
    YDVAZX%data = YDVAZX%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  YDVAZX%data = YDVAZX%data * YRSCALPSQRT%data
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2
