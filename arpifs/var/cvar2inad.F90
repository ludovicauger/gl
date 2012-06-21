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
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!        Y.Tremolet    27-Jul-2004 Improve model error
!        P.Burton :  29-09-04 LVARBC cleanup
!        C. Fischer    21-May-2005 really loop on lam1d cv component and scale by 
!                      its mean wind std dev
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMCVA   , ONLY : YSCALPSQRT, YRSCALPSQRT, NVATOVV, NVA1D
USE YOMJG    , ONLY : TMEANUVER
USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,YSKFROT   ,YSKFMAT   ,SKFSUBMAT
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, LVARBC, LTSCV
USE YOMVARBC , ONLY : YVARBC, NOBGROUP, NOBPARAM
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER,NVATOVLEN
USE YOMSPJB  , ONLY : SPA1JB
USE YOMDIM   , ONLY : NFLEVL
USE MODEL_ERROR, ONLY: LQEQB, ALPHAQ, SPMODERR, GPMODERR, NCOMP_MODERR, &
                     & NGRBMERRCV
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR, ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC,&
                          & DOT_PRODUCT
USE YOMDIMO , ONLY  : NOBNTV
USE CONTROL_VECTORS_COMM, ONLY : ALLGATHER_CVSECTION, SET_CVSECTION
USE SPECTRAL_FIELDS
USE YOMTS,  ONLY: TSCVX, TSCVER
USE YOMMP,  ONLY: MYLEVS

IMPLICIT NONE

TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDVAZG 

TYPE(control_vector) :: YLVAZG
TYPE(SPECTRAL_FIELD) :: YLSPERR
INTEGER(KIND=JPIM) :: ii,ji,jj,jf,js,il,jg,ibeg,iend
REAL(KIND=JPRB) :: ZWORK1(NSKFVECS)
REAL(KIND=JPRB) :: ZPS,ZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cvarbcinad.intfb.h"
#include "sqrtbinad.intfb.h"
#include "sqrtqinad.intfb.h"
#include "spgp2spec.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2INAD',0,ZHOOK_HANDLE)
CALL ALLOCATE_CTLVEC(YLVAZG)
YLVAZG%data = 0.0_JPRB

! Parameters to be estimated

IF (LVARBC) THEN ! Obs bias parameters
  CALL CVARBCINAD
  IF (NOBPARAM/=SIZE(YLVAZG%params)) &
   & CALL ABOR1('CVAR2INAD: Parameter section of control variable wrong length')
  ibeg = 1
  DO jg = 1, NOBGROUP
    iend = ibeg + YVARBC(jg)%NPARAM - 1
    YLVAZG%params(ibeg:iend) = YVARBC(jg)%APARAMS
    ibeg = iend + 1
  ENDDO
ENDIF

! MEAN WIND (LAM)

IF (YDVAZG%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO js=1,NFLEVL
      il=MYLEVS(js)
      ii=ii+1
      YLVAZG%lamcv(ii) = SPA1JB(js,jf) * TMEANUVER(il,jf)
    ENDDO
  ENDDO
ENDIF


! TOVS control variable

IF (YDVAZG%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NVATOVLEN
      ii=ii+1
      IF (TOVSCVER(js,jf)/=RMDI) THEN
        YLVAZG%tovscv(ii) = TOVSCVX(js,jf) * TOVSCVER(js,jf)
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
        YLVAZG%tscv(ii) = TSCVX(js) * TSCVER
      ENDIF
  ENDDO
ENDIF

! Model Error
IF (YLVAZG%nmoderr>0) THEN
  IF (LQEQB) THEN
    CALL ABOR1('CVAR2INAD: SQRTBINAD cannot be called twice anymore...')
    IF (SIZE(YLVAZG%moderr)/=SIZE(YLVAZG%initcv)) &
      & CALL ABOR1('CVAR2INAD: Q=B impossible')
    zz=1.0_JPRB/SQRT(ALPHAQ)
    YLVAZG%moderr(:)=zz*YLVAZG%moderr(:)
    CALL SQRTBINAD(YLVAZG)
  ELSE
    CALL ALLOCATE_SPEC(YLSPERR,YLVAZG%nserr,0, &
                     & YLVAZG%ns3d,YLVAZG%ns2d,0,NGRBMERRCV)
    ii=0
    il=YLSPERR%nspsizel
    DO jj=1,NCOMP_MODERR
      CALL SPGP2SPEC(SPMODERR(jj),GPMODERR(jj),YLSPERR)
      CALL SQRTQINAD(YLSPERR)
      YLVAZG%MODERR(ii+1:ii+il)=YLSPERR
      ii=ii+il
    ENDDO
    CALL DEALLOCATE_SPEC(YLSPERR)
    IF (ii/=SIZE(YLVAZG%MODERR)) CALL ABOR1('CVAR2INAD: Error size model error')
  ENDIF
ENDIF

! Initial condition
IF (YLVAZG%LINITCV) THEN
  CALL SQRTBINAD(YLVAZG)
ENDIF

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  YLVAZG%data = YLVAZG%data * YSCALPSQRT%data

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(YLVAZG,YSKFROT(JJ))
    YLVAZG%data = YLVAZG%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  CALL ALLGATHER_CVSECTION(YLVAZG,ZWORK1,1,NSKFVECS)

  DO JJ=1,NSKFVECS
    ZWORK1(JJ) = ZWORK1(JJ) + DOT_PRODUCT(YSKFMAT(JJ),YLVAZG)
  ENDDO

  DO ji=1,NSKFVECS
    ZWORK1(ji) = ZWORK1(ji)/SKFSUBMAT(ji,ji)
    DO jj=ji+1,NSKFVECS
      ZWORK1(jj) = ZWORK1(jj) - ZWORK1(ji)*SKFSUBMAT(ji,jj)
    ENDDO
  ENDDO

  CALL SET_CVSECTION(ZWORK1,YLVAZG,1,NSKFVECS)

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(YLVAZG,YSKFROT(JJ))
    YLVAZG%data = YLVAZG%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  YDVAZG%data = YDVAZG%data + YLVAZG%data * YRSCALPSQRT%data
ELSE
  YDVAZG%data = YDVAZG%data + YLVAZG%data
ENDIF

CALL DEALLOCATE_CTLVEC(YLVAZG)

IF (LHOOK) CALL DR_HOOK('CVAR2INAD',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2INAD
