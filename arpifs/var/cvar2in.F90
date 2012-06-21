SUBROUTINE CVAR2IN(YDVAZX)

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
!        D. Dee      2003-12-12   Variational bias correction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher      17-Mar-2004 Wavelet Jb
!        Y.Tremolet    18-Mar-2004 Model error change of variable
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control variable
!        C.Soci        07-Oct-2004 set SPA1 to 0 when no initial condition
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : NCONF, LELAM
USE YOMCT0B  , ONLY : LECMWF
USE YOMJG    , ONLY : LSUBBG
USE YOMCVA   , ONLY : YSCALPSQRT, YRSCALPSQRT, NVATOVV, NVA1D
USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,YSKFROT   ,YSKFMAT   ,SKFSUBMAT
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV,  LVARBC
USE YOMVARBC , ONLY : YVARBC, NOBGROUP, NOBPARAM
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
USE YOMDIMO , ONLY: NOBTOV     ,NOBNTV
USE YOMSP   , ONLY: SPA3, SPA2, SPA1
USE YOMDIM  , ONLY: NFLEVL
USE MODEL_ERROR, ONLY: LQEQB, ALPHAQ
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR, DOT_PRODUCT, ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC, &
                          & ASSIGNMENT(=)
USE CONTROL_VECTORS_COMM, ONLY : ALLGATHER_CVSECTION, SET_CVSECTION
USE YOMTS,  ONLY: TSCVX, TSCVER

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDVAZX 
REAL(KIND=JPRB) :: ZWORK1(NSKFVECS)
TYPE(control_vector) :: YL_ZVAZX

INTEGER(KIND=JPIM) :: ii, JI, JJ, jf, js, jg, ibeg, iend
REAL(KIND=JPRB) :: ZPS, ZZ
LOGICAL :: LL2DIMO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "addbgs.intfb.h"
#include "cvarbcin.intfb.h"
#include "sqrtbin.intfb.h"
#include "sqrtqin.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2IN',0,ZHOOK_HANDLE)
CALL ALLOCATE_CTLVEC(YL_ZVAZX)

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  YL_ZVAZX%data = YDVAZX%data * YSCALPSQRT%data

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(YL_ZVAZX,YSKFROT(JJ))
    YL_ZVAZX%data = YL_ZVAZX%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  CALL ALLGATHER_CVSECTION(YL_ZVAZX,ZWORK1,1,NSKFVECS)

  DO JI=NSKFVECS,1,-1
    DO JJ=JI+1,NSKFVECS
      ZWORK1(JI) = ZWORK1(JI)-ZWORK1(JJ)*SKFSUBMAT(JI,JJ)
    ENDDO
    ZWORK1(JI) = ZWORK1(JI)/SKFSUBMAT(JI,JI)
  ENDDO

  DO jj=1,NSKFVECS
    YL_ZVAZX%data = YL_ZVAZX%data + YSKFMAT(jj)%data * ZWORK1(jj)
  ENDDO

  CALL SET_CVSECTION(ZWORK1,YL_ZVAZX,1,NSKFVECS)

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(YL_ZVAZX,YSKFROT(JJ))
    YL_ZVAZX%data = YL_ZVAZX%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  YL_ZVAZX%data = YL_ZVAZX%data * YRSCALPSQRT%data
ELSE
  YL_ZVAZX = YDVAZX
ENDIF

!     3.    Apply B matrix (inverse). Result returned in SPA3 and SPA2.
!           -----------------------------------------------------------

! Initial condition
IF (YL_ZVAZX%LINITCV) THEN
  CALL SQRTBIN(YL_ZVAZX)
ELSE
  SPA3(:,:,:)=0.0_JPRB
  SPA2(:,:)  =0.0_JPRB
  IF (LELAM) SPA1(:,:)=0.0_JPRB
ENDIF

! Model Error
IF (YL_ZVAZX%LMODERR) THEN
  IF (LQEQB) THEN
    CALL ABOR1('CVAR2IN: SQRTBIN cannot be called twice anymore...')
    IF (SIZE(YL_ZVAZX%moderr)/=SIZE(YL_ZVAZX%initcv)) &
      & CALL ABOR1('CVAR2IN: Q=B impossible')
    CALL SQRTBIN(YL_ZVAZX)
    zz=1.0_JPRB/ALPHAQ
    YL_ZVAZX%moderr(:)=zz*YL_ZVAZX%moderr(:)
  ELSE
    CALL SQRTQIN(YL_ZVAZX)
  ENDIF
ENDIF

! TOVS control variable

IF (YL_ZVAZX%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      IF (TOVSCVER(js,jf)/=RMDI) THEN
        TOVSCVX(js,jf)=YL_ZVAZX%tovscv(ii) * TOVSCVER(js,jf)
      ELSE
        TOVSCVX(js,jf)=0.0_JPRB
      ENDIF
    ENDDO
  ENDDO
ENDIF


! TS control variable

 
IF (YL_ZVAZX%ltscv) THEN
  ii=0
    DO js=1,NOBNTV
      ii=ii+1
      IF (TSCVER/=RMDI) THEN
        TSCVX(js)=YL_ZVAZX%tscv(ii) * TSCVER
      ELSE
        TSCVX(js)=0.0_JPRB
      ENDIF
  ENDDO
ENDIF


! MEAN WIND (LAM)

LL2DIMO = (NCONF/100 /= 1) .AND. (NCONF /= 801)

IF (YL_ZVAZX%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO js=1,NFLEVL
      ii=ii+1
      SPA1(js,jf)=YL_ZVAZX%lamcv(ii)
    ENDDO
  ENDDO
ELSEIF (LELAM .AND. LL2DIMO) THEN
  SPA1(:,:)=0.0_JPRB
ENDIF

! Parameters to be estimated

IF (LVARBC) THEN ! Obs bias parameters
  IF (nobparam/=SIZE(YL_ZVAZX%params)) &
   & CALL ABOR1('CVAR2IN: Parameter section of control variable wrong length')
  ibeg = 1
  DO jg = 1, nobgroup
    iend = ibeg + yvarbc(jg)%nparam - 1
    yvarbc(jg)%params = YL_ZVAZX%params(ibeg:iend)
    ibeg = iend + 1
  ENDDO
  CALL CVARBCIN
ENDIF

CALL DEALLOCATE_CTLVEC(YL_ZVAZX)

!     1.    Convert X into X+Xb : add background
!           -------------------------------------

CALL GSTATS(1844,0)
IF (LSUBBG) CALL ADDBGS
CALL GSTATS(1844,1)

IF (LHOOK) CALL DR_HOOK('CVAR2IN',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2IN
