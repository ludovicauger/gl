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
!        D. Dee      2003-12-12   Variational bias correction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher    17-Mar-2004  Wavelet Jb 
!        Y.Tremolet    18-Mar-2004 Model error change of variable
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control variable
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMJG    , ONLY : LSUBBG
USE YOMCVA   , ONLY : YSCALPSQRT, YRSCALPSQRT, NVATOVV, NVA1D
USE YOMSKF   , ONLY : LSKF, NSKFVECS, YSKFROT, YSKFMAT, SKFSUBMAT
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV,  LVARBC,  LTSCV
USE YOMVARBC , ONLY : YVARBC, NOBGROUP, NOBPARAM
USE YOMTVRAD , ONLY : TOVSCVX, TOVSCVER
USE YOMDIMO , ONLY: NOBTOV   , NOBNTV
USE YOMSP, ONLY: SPA1
USE YOMDIM  , ONLY: NFLEVL
USE MODEL_ERROR, ONLY: LQEQB, ALPHAQ
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR, DOT_PRODUCT
USE CONTROL_VECTORS_COMM, ONLY : ALLGATHER_CVSECTION, SET_CVSECTION
USE YOMTS, ONLY : TSCVX, TSCVER


IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
REAL(KIND=JPRB) :: ZWORK1(NSKFVECS), ZWORK2(NSKFVECS)

INTEGER(KIND=JPIM) :: ii, JI, JJ, js, jf, jg, ibeg, iend
REAL(KIND=JPRB) :: ZPS, zz
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cvarbc.intfb.h"
#include "sqrtb.intfb.h"
#include "sqrtq.intfb.h"
#include "subbgs.intfb.h"

!     ------------------------------------------------------------------

!     1.    Convert X into X-Xb : subtract background
!           ------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2',0,ZHOOK_HANDLE)
IF (LSUBBG) CALL SUBBGS

!     3.    Apply B matrix
!           --------------

! Parameters to be estimated

IF (LVARBC) THEN ! Obs bias parameters
  IF (nobparam/=SIZE(YDVAZX%params)) &
   & CALL ABOR1('CVAR2: Parameter section of control variable wrong length')
  CALL CVARBC
  ibeg = 1
  DO jg = 1, nobgroup
    iend = ibeg + yvarbc(jg)%nparam - 1
    YDVAZX%params(ibeg:iend) = yvarbc(jg)%params
    ibeg = iend + 1
  ENDDO
ENDIF

! MEAN WIND (LAM)

IF (YDVAZX%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO js=1,NFLEVL
      ii=ii+1
      YDVAZX%lamcv(ii) = SPA1(js,jf)
    ENDDO
  ENDDO
ENDIF

! TOVS control variable

IF (YDVAZX%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      IF (TOVSCVER(js,jf)/=RMDI) THEN
        YDVAZX%tovscv(ii) = TOVSCVX(js,jf) / TOVSCVER(js,jf)
      ELSE
        YDVAZX%tovscv(ii) = 0.0_JPRB
      ENDIF
    ENDDO
  ENDDO
ENDIF
! TS control variable

IF (YDVAZX%ltscv) THEN
  ii=0
    DO js=1,NOBNTV
      ii=ii+1
      IF (TSCVER/=RMDI) THEN
        YDVAZX%tscv(ii) = TSCVX(js) / TSCVER
      ELSE
        YDVAZX%tscv(ii) = 0.0_JPRB
      ENDIF
  ENDDO
ENDIF

! Model Error
IF (YDVAZX%LMODERR) THEN
  IF (LQEQB) THEN
    CALL ABOR1('CVAR2: SQRTB cannot be called twice anymore...')
    IF (SIZE(YDVAZX%moderr)/=SIZE(YDVAZX%initcv)) &
      & CALL ABOR1('CVAR2: Q=B impossible')
    CALL SQRTB(YDVAZX)
    zz=1.0_JPRB*ALPHAQ
    YDVAZX%moderr(:)=zz*YDVAZX%moderr(:)
  ELSE
    CALL SQRTQ(YDVAZX)
  ENDIF
ENDIF

! Initial condition
IF (YDVAZX%LINITCV) THEN
  CALL SQRTB(YDVAZX)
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
