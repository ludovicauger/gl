SUBROUTINE CVAR2AD (PVAZG)

!     CVAR2AD : Transformation of model fields, adjoint

!     Purpose: Transform from model variables
!     --------           to Jb-normalized departures w.r.t. background, adjoint

!     Externals: CVARU3AD CVARU2AD BALVERTIAD BALSTATAD
!     ----------

!     Author.     W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  21:02:92 - Use of eigenvectors of vertical correlations
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley  07:06:93   separation of code into lower level routines
!        Mike Fisher   95-01-20   LSUBFG and CALL MLTEPSAD
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne.1 ,cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2AD and MLTEPSAD
!        F. Bouttier   96-07-17   Clean comments
!        John Derber   96-07-17   No call to MLTEPS if LSTABAL
!        F. Bouttier   96-12-13   Implement LSTABAL option
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!        M. Siroka     98-06-16   LSTABAL & LELAM option
!        Mike Fisher 2000-10-26   Jb vertical coordinate
!        Mike Fisher 2001-12-03   Omega-equation balance operator
!        Y.Tremolet  2002-08-05   Use control_vectors.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVAPARAM, SCALPSQRT_DV, RSCALPSQRT_DV
USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,SKFROT   ,SKFMAT   ,SKFSUBMAT
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, LMODERR
USE ESTIM_PARAM, ONLY: ESTPARAM, EPARAMMN
USE MODEL_ERROR, ONLY: LQEQB, SPMODERR
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM

IMPLICIT NONE

TYPE(control_vector), INTENT(INOUT) :: PVAZG

REAL_B :: ZWORK1(NSKFVECS), ZWORK2(NSKFVECS)
REAL_B :: ZPS
INTEGER_M :: JI, JJ, ii, idim

!     ------------------------------------------------------------------

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  PVAZG%data = PVAZG%data * SCALPSQRT_DV%data

!*     Apply the inverse transpose of the rotation matrix

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(PVAZG,SKFROT(JJ))
    PVAZG%data = PVAZG%data - ZPS*SKFROT(JJ)%data
  ENDDO

!*     Apply the square root inverse covariance matrix

  CALL ALLGATHER_CVSECTION(PVAZG,ZWORK2,1,NSKFVECS)

  ZWORK1=ZWORK2  ! Otherwise needs adding inside SET_CVSECTION

  DO ji=1,NSKFVECS
    DO jj=ji,NSKFVECS
      ZWORK1(jj) = ZWORK1(jj) + SKFSUBMAT(ji,jj)*ZWORK2(ji)
    ENDDO
  ENDDO

  DO jj=1,NSKFVECS
    ZWORK1(jj) = ZWORK1(jj) + DOT_PRODUCT(SKFMAT(jj),PVAZG)
  ENDDO

  CALL SET_CVSECTION(ZWORK1,PVAZG,1,NSKFVECS)

!*     Apply the transpose of the rotation matrix

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(PVAZG,SKFROT(JJ))
    PVAZG%data = PVAZG%data - ZPS*SKFROT(JJ)%data
  ENDDO

  PVAZG%data = PVAZG%data * RSCALPSQRT_DV%data
ENDIF

!     3.    Square root of correlation operator
!           -----------------------------------

idim=SIZE(PVAZG%initcv)
CALL SQRTBAD(idim,PVAZG%initcv)

IF (LMODERR.AND.LQEQB) THEN
  idim=SIZE(PVAZG%moderr)
  CALL SQRTBAD(idim,PVAZG%moderr)
ENDIF

CALL CAIN(PVAZG)

IF (LMODERR) CALL CVARMERR(SPMODERR)

DO ii=1,NVAPARAM
  ESTPARAM(ii) = ESTPARAM(ii) / EPARAMMN(ii)
ENDDO

IF (LTOVSCV) THEN
  WHERE (TOVSCVER(:,:)/=RMDI) TOVSCVX(:,:)=TOVSCVX(:,:)/TOVSCVER(:,:)
ENDIF

RETURN
END SUBROUTINE CVAR2AD
