SUBROUTINE CVAR2AD (YDVAZG)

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
!        D. Dee      2003-12-12   Variational bias correction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher    17-Mar-2004  Wavelet Jb
!        Y.Tremolet    18-Mar-2004 Model error change of variable
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!        Y.Tremolet    27-Jul-2004 Improve model error
!        P.Burton :  29-09-04 LVARBC cleanup
!        C. Fischer    21-May-2005 really loop on lam1d cv component and scale by 
!                      its mean wind std dev
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCVA   , ONLY : YSCALPSQRT, YRSCALPSQRT, NVATOVV, NVA1D
USE YOMJG    , ONLY : TMEANUVER
USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,YSKFROT   ,YSKFMAT   ,SKFSUBMAT
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, LVARBC, LTSCV
USE YOMVARBC , ONLY : YVARBC, NOBGROUP, NOBPARAM
USE YOMTVRAD , ONLY : TOVSCVX, TOVSCVER,NVATOVLEN
USE YOMSPJB , ONLY: SPA3JB, SPA2JB, SPA1JB
USE YOMDIMO , ONLY: NOBNTV
USE YOMDIM  , ONLY: NFLEVL
USE MODEL_ERROR, ONLY: LQEQB, ALPHAQ, SPMODERR, GPMODERR, NCOMP_MODERR, &
                     & NGRBMERRCV
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR, DOT_PRODUCT
USE CONTROL_VECTORS_COMM, ONLY : ALLGATHER_CVSECTION, SET_CVSECTION
USE SPECTRAL_FIELDS
USE YOMTS, ONLY: TSCVX, TSCVER
USE YOMMP,  ONLY: MYLEVS

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZG 

TYPE(SPECTRAL_FIELD) :: YLSPERR
INTEGER(KIND=JPIM) :: ii,ji,jj,jf,js,il,jg,ibeg,iend
REAL(KIND=JPRB) :: ZWORK1(NSKFVECS), ZWORK2(NSKFVECS)
REAL(KIND=JPRB) :: ZPS, zz
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cvarbcad.intfb.h"
#include "sqrtbad.intfb.h"
#include "sqrtqad.intfb.h"
#include "spec2spgp.intfb.h"

!     ------------------------------------------------------------------

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2AD',0,ZHOOK_HANDLE)
IF (LSKF) THEN
  YDVAZG%data = YDVAZG%data * YSCALPSQRT%data

!*     Apply the inverse transpose of the rotation matrix

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(YDVAZG,YSKFROT(JJ))
    YDVAZG%data = YDVAZG%data - ZPS*YSKFROT(JJ)%data
  ENDDO

!*     Apply the square root inverse covariance matrix

  CALL ALLGATHER_CVSECTION(YDVAZG,ZWORK2,1,NSKFVECS)

  ZWORK1=ZWORK2  ! Otherwise needs adding inside SET_CVSECTION

  DO ji=1,NSKFVECS
    DO jj=ji,NSKFVECS
      ZWORK1(jj) = ZWORK1(jj) + SKFSUBMAT(ji,jj)*ZWORK2(ji)
    ENDDO
  ENDDO

  DO jj=1,NSKFVECS
    ZWORK1(jj) = ZWORK1(jj) + DOT_PRODUCT(YSKFMAT(jj),YDVAZG)
  ENDDO

  CALL SET_CVSECTION(ZWORK1,YDVAZG,1,NSKFVECS)

!*     Apply the transpose of the rotation matrix

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(YDVAZG,YSKFROT(JJ))
    YDVAZG%data = YDVAZG%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  YDVAZG%data = YDVAZG%data * YRSCALPSQRT%data
ENDIF

!     3.    Square root of correlation operator
!           -----------------------------------

! Initial condition
IF (YDVAZG%LINITCV) THEN
  CALL SQRTBAD(YDVAZG)
ELSE
  SPA3JB(:,:,:)=0.0_JPRB
  SPA2JB(:,:)  =0.0_JPRB
ENDIF

! Model Error
IF (YDVAZG%nmoderr>0) THEN
  IF (LQEQB) THEN
    CALL ABOR1('CVAR2AD: SQRTBAD cannot be called twice anymore...')
    IF (SIZE(YDVAZG%moderr)/=SIZE(YDVAZG%initcv)) &
      & CALL ABOR1('CVAR2AD: Q=B impossible')
    zz=1.0_JPRB*SQRT(ALPHAQ)
    YDVAZG%moderr(:)=zz*YDVAZG%moderr(:)
    CALL SQRTBAD(YDVAZG)
  ELSE
    CALL ALLOCATE_SPEC(YLSPERR,YDVAZG%nserr,0, &
                     & YDVAZG%ns3d,YDVAZG%ns2d,0,NGRBMERRCV)
    ii=0
    il=YLSPERR%nspsizel
    DO jj=1,NCOMP_MODERR
      YLSPERR=YDVAZG%MODERR(ii+1:ii+il)
      ii=ii+il
      CALL SQRTQAD(YLSPERR)
      CALL SPEC2SPGP(YLSPERR,SPMODERR(jj),GPMODERR(jj))
    ENDDO
    CALL DEALLOCATE_SPEC(YLSPERR)
    IF (ii/=SIZE(YDVAZG%MODERR)) CALL ABOR1('CVAR2AD: Error size model error')
  ENDIF
ENDIF
! Parameters to be estimated

IF (LVARBC) THEN ! Obs bias parameters
  IF (NOBPARAM/=SIZE(YDVAZG%params)) &
   & CALL ABOR1('CVAR2AD: Parameter section of control variable wrong length')
  ibeg = 1
  DO jg = 1, NOBGROUP
    iend = ibeg + YVARBC(jg)%NPARAM - 1
    YVARBC(jg)%APARAMS = YDVAZG%params(ibeg:iend)
    ibeg = iend + 1
  ENDDO
  CALL CVARBCAD
ENDIF



! MEAN WIND (LAM)

IF (YDVAZG%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO js=1,NFLEVL
      il=MYLEVS(js)
      ii=ii+1
      IF (TMEANUVER(il,jf)/=0.) THEN
        SPA1JB(js,jf) = SPA1JB(js,jf) + YDVAZG%lamcv(ii) / TMEANUVER(il,jf)
      ENDIF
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
        TOVSCVX(js,jf) = TOVSCVX(js,jf) + YDVAZG%tovscv(ii) / TOVSCVER(js,jf)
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
        TSCVX(js) = TSCVX(js) + YDVAZG%tscv(ii) / TSCVER
      ENDIF
    ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('CVAR2AD',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2AD
