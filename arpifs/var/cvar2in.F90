SUBROUTINE CVAR2IN(PVAZX)

!     CVAR2IN : Transformation of model fields, inverse

!     Purpose: Transform from Jb-normalized departures w.r.t. background
!     --------           to model variables

!     Externals: CVARU3I CVARU2I BALSTAT BALVERT ADDBGS
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  21:02:92 - Use of eigenvectors of vertical correlations
!        Bill Heckley  15:06:92 - Remove the 2 delta eta wave in the T feled
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley, Erik Andersson, Philippe Courtier 07:06:93 - revised
!                                 approach to 2 delta eta noise problem
!        Mike Fisher   95-01-20   LSUBBG and CALL MLTEPSIN
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne. 1,cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2I and MLTEPSIN
!        F. Bouttier   96-07-17   Clean comments
!        John Derber   96-07-17   No call to MLTEPS if LSTABAL
!        John Derber   96-08-27   No call to CVARU2I if LSTABAL
!        F. Bouttier   96-12-13   Change STABAL scalar product
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!        M. Siroka     98-05-13   LELAM and STABAL option
!        Mike Fisher 2000-10-26   Jb vertical coordinate
!        Mike Fisher 2001-12-03   Omega-equation balance operator
!        Y.Tremolet  2002-08-05   Use control_vectors.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMJG    , ONLY : LSUBBG
USE YOMCVA   , ONLY : SCALPSQRT_DV, RSCALPSQRT_DV, NVAPARAM
USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,SKFROT   ,SKFMAT   ,SKFSUBMAT
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, LMODERR
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
USE ESTIM_PARAM, ONLY: ESTPARAM, EPARAMMN
USE MODEL_ERROR, ONLY: LQEQB, SPMODERR
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM

IMPLICIT NONE

TYPE(control_vector) ,INTENT(IN) :: PVAZX

REAL_B :: ZWORK1(NSKFVECS)
TYPE(control_vector) :: ZVAZX

INTEGER_M :: ii, JI, JJ, idim
REAL_B :: ZPS

!     ------------------------------------------------------------------

CALL ALLOCATE_CTLVEC(ZVAZX)

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  ZVAZX%data = PVAZX%data * SCALPSQRT_DV%data

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(ZVAZX,SKFROT(JJ))
    ZVAZX%data = ZVAZX%data - ZPS*SKFROT(JJ)%data
  ENDDO

  CALL ALLGATHER_CVSECTION(ZVAZX,ZWORK1,1,NSKFVECS)

  DO JI=NSKFVECS,1,-1
    DO JJ=JI+1,NSKFVECS
      ZWORK1(JI) = ZWORK1(JI)-ZWORK1(JJ)*SKFSUBMAT(JI,JJ)
    ENDDO
    ZWORK1(JI) = ZWORK1(JI)/SKFSUBMAT(JI,JI)
  ENDDO

  DO jj=1,NSKFVECS
    ZVAZX%data = ZVAZX%data + SKFMAT(jj)%data * ZWORK1(jj)
  ENDDO

  CALL SET_CVSECTION(ZWORK1,ZVAZX,1,NSKFVECS)

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(ZVAZX,SKFROT(JJ))
    ZVAZX%data = ZVAZX%data - ZPS*SKFROT(JJ)%data
  ENDDO

  ZVAZX%data = ZVAZX%data * RSCALPSQRT_DV%data
ELSE
  ZVAZX = PVAZX
ENDIF

!     3.    Apply B matrix (inverse)
!           ------------------------
idim=SIZE(ZVAZX%initcv)
CALL SQRTBIN(idim,ZVAZX%initcv)

IF (LMODERR.AND.LQEQB) THEN
  idim=SIZE(ZVAZX%moderr)
  CALL SQRTBIN(idim,ZVAZX%moderr)
ENDIF

! Store in proper arrays
CALL CAIN(ZVAZX)

IF (LMODERR) CALL CVARMERRIN(SPMODERR)

IF (LTOVSCV) THEN
  WHERE (TOVSCVER(:,:)/=RMDI) TOVSCVX(:,:)=TOVSCVX(:,:)*TOVSCVER(:,:)
ENDIF

DO ii=1,NVAPARAM 
  ESTPARAM(ii) = ESTPARAM(ii) * EPARAMMN(ii)
ENDDO

CALL DEALLOCATE_CTLVEC(ZVAZX)

!     1.    Convert X into X+Xb : add background
!           -------------------------------------

CALL GSTATS(1844,0)
IF (LSUBBG) CALL ADDBGS
CALL GSTATS(1844,1)

RETURN
END SUBROUTINE CVAR2IN
