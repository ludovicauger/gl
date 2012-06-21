SUBROUTINE CVAR2 (PVAZX)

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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMJG    , ONLY : LSUBBG
USE YOMCVA   , ONLY : NVAPARAM, SCALPSQRT_DV, RSCALPSQRT_DV
USE YOMSKF   , ONLY : LSKF, NSKFVECS, SKFROT, SKFMAT, SKFSUBMAT
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, LMODERR
USE ESTIM_PARAM, ONLY: ESTPARAM, EPARAMMN
USE MODEL_ERROR, ONLY: LQEQB, SPMODERR
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM

IMPLICIT NONE

TYPE(control_vector), INTENT(INOUT) :: PVAZX

REAL_B :: ZWORK1(NSKFVECS), ZWORK2(NSKFVECS)

INTEGER_M :: ii, JI, JJ, idim
INTEGER_M, ALLOCATABLE :: indx(:)
REAL_B :: ZPS

!     ------------------------------------------------------------------

!     1.    Convert X into X-Xb : subtract background
!           ------------------------------------------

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

CALL CAININ(PVAZX)

idim=SIZE(PVAZX%initcv)
CALL SQRTB(idim,PVAZX%initcv)

IF (LMODERR.AND.LQEQB) THEN
  idim=SIZE(PVAZX%moderr)
  CALL SQRTB(idim,PVAZX%moderr)
ENDIF

!     4.    Simplified Kalman Filter
!           ------------------------
IF (LSKF) THEN
  PVAZX%data = PVAZX%data * SCALPSQRT_DV%data

!*     Apply the rotation matrix

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(PVAZX,SKFROT(JJ))
    PVAZX%data = PVAZX%data - ZPS*SKFROT(JJ)%data
  ENDDO

!*     Apply the square root inverse covariance matrix

  CALL ALLGATHER_CVSECTION(PVAZX,ZWORK1,1,NSKFVECS)

  DO jj=1,NSKFVECS
    PVAZX%data(:) = PVAZX%data(:) + SKFMAT(jj)%data(:)*ZWORK1(jj)
  ENDDO

  ZWORK2(:)=_ZERO_
  DO ji=1,NSKFVECS
    DO jj=ji,NSKFVECS
      ZWORK2(ji) = ZWORK2(ji) + SKFSUBMAT(ji,jj)*ZWORK1(jj)
    ENDDO
  ENDDO

  CALL SET_CVSECTION(ZWORK2,PVAZX,1,NSKFVECS)

!*     Apply the inverse of the rotation matrix

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(PVAZX,SKFROT(JJ))
    PVAZX%data = PVAZX%data - ZPS*SKFROT(JJ)%data
  ENDDO

  PVAZX%data = PVAZX%data * RSCALPSQRT_DV%data
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CVAR2
