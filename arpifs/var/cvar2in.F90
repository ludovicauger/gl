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
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!        Y.Tremolet    27-Jul-2004 Improve model error
!        C.Soci        07-Oct-2004 set SPA1 to 0 when no initial condition
!        P.Burton :  29-09-04 LVARBC cleanup
!        C. Fischer    21-May-2005 really loop on lam1d cv component and scale by 
!                      its mean wind std dev
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NCONF, LELAM
USE YOMCT0B  , ONLY : LECMWF
USE YOMJG    , ONLY : LSUBBG, TMEANUVER
USE YOMCVA   , ONLY : YSCALPSQRT, YRSCALPSQRT, NVATOVV, NVA3D,  NVA2D,  NVA1D
USE YOMSKF   , ONLY : LSKF, NSKFVECS, YSKFROT, YSKFMAT, SKFSUBMAT
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV,  LVARBC
USE YOMVARBC , ONLY : YVARBC, NOBGROUP, NOBPARAM
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER,NVATOVLEN
USE YOMDIM  ,  ONLY : NFLEVL, NFLSUR, NSPEC2
USE YOMSPJB ,  ONLY : SPA3JB, SPA2JB, SPA1JB
USE MODEL_ERROR, ONLY: LQEQB, ALPHAQ, SPMODERR, GPMODERR, NCOMP_MODERR, &
                     & NGRBMERRCV
USE CONTROL_VECTORS, ONLY: CONTROL_VECTOR, ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC, &
                         & ASSIGNMENT(=), DOT_PRODUCT
USE YOMDIMO , ONLY: NOBNTV
USE CONTROL_VECTORS_COMM, ONLY : ALLGATHER_CVSECTION, SET_CVSECTION
USE SPECTRAL_FIELDS
USE YOMTS,  ONLY: TSCVX, TSCVER
USE YOMMP,  ONLY: MYLEVS

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(IN) :: YDVAZX 

TYPE(control_vector) :: YLVAZX
TYPE(SPECTRAL_FIELD) :: YLSPERR
INTEGER(KIND=JPIM) :: ii,ji,jj,jf,js,il,jg,ibeg,iend
REAL(KIND=JPRB) :: ZWORK1(NSKFVECS)
REAL(KIND=JPRB) :: ZPS, ZZ
LOGICAL :: LL2DIMO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "addbgs.intfb.h"
#include "cvarbcin.intfb.h"
#include "sqrtbin.intfb.h"
#include "sqrtqin.intfb.h"
#include "spec2spgp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2IN',0,ZHOOK_HANDLE)
CALL ALLOCATE_CTLVEC(YLVAZX)

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  YLVAZX%data = YDVAZX%data * YSCALPSQRT%data

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(YLVAZX,YSKFROT(JJ))
    YLVAZX%data = YLVAZX%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  CALL ALLGATHER_CVSECTION(YLVAZX,ZWORK1,1,NSKFVECS)

  DO JI=NSKFVECS,1,-1
    DO JJ=JI+1,NSKFVECS
      ZWORK1(JI) = ZWORK1(JI)-ZWORK1(JJ)*SKFSUBMAT(JI,JJ)
    ENDDO
    ZWORK1(JI) = ZWORK1(JI)/SKFSUBMAT(JI,JI)
  ENDDO

  DO jj=1,NSKFVECS
    YLVAZX%data = YLVAZX%data + YSKFMAT(jj)%data * ZWORK1(jj)
  ENDDO

  CALL SET_CVSECTION(ZWORK1,YLVAZX,1,NSKFVECS)

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(YLVAZX,YSKFROT(JJ))
    YLVAZX%data = YLVAZX%data - ZPS*YSKFROT(JJ)%data
  ENDDO

  YLVAZX%data = YLVAZX%data * YRSCALPSQRT%data
ELSE
  YLVAZX = YDVAZX
ENDIF

!     3.    Apply B matrix (inverse). Result returned in SPA3JB and SPA2JB.  !           -----------------------------------------------------------

! Initial condition
IF (YLVAZX%LINITCV) THEN
  CALL SQRTBIN(YLVAZX)
ELSE
  SPA3JB(:,:,:)=0.0_JPRB
  SPA2JB(:,:)  =0.0_JPRB
  IF (LELAM) SPA1JB(:,:)=0.0_JPRB
ENDIF

! Model Error
IF (YLVAZX%nmoderr>0) THEN
  IF (LQEQB) THEN
    CALL ABOR1('CVAR2IN: SQRTBIN cannot be called twice anymore...')
    IF (SIZE(YLVAZX%moderr)/=SIZE(YLVAZX%initcv)) &
      & CALL ABOR1('CVAR2IN: Q=B impossible')
    CALL SQRTBIN(YLVAZX)
    zz=1.0_JPRB/SQRT(ALPHAQ)
    YLVAZX%moderr(:)=zz*YLVAZX%moderr(:)
  ELSE
    CALL ALLOCATE_SPEC(YLSPERR,YDVAZX%nserr,0, &
                     & YDVAZX%ns3d,YDVAZX%ns2d,0,NGRBMERRCV)
    ii=0
    il=YLSPERR%nspsizel
    DO jj=1,NCOMP_MODERR
      YLSPERR=YLVAZX%MODERR(ii+1:ii+il)
      ii=ii+il
      CALL SQRTQIN(YLSPERR)
      CALL SPEC2SPGP(YLSPERR,SPMODERR(jj),GPMODERR(jj))
    ENDDO
    CALL DEALLOCATE_SPEC(YLSPERR)
    IF (ii/=SIZE(YLVAZX%MODERR)) CALL ABOR1('CVAR2IN: Error size model error')
  ENDIF
ENDIF

! TOVS control variable

IF (YLVAZX%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NVATOVLEN
      ii=ii+1
      IF (TOVSCVER(js,jf)/=RMDI) THEN
        TOVSCVX(js,jf)=YLVAZX%tovscv(ii) * TOVSCVER(js,jf)
      ELSE
        TOVSCVX(js,jf)=0.0_JPRB
      ENDIF
    ENDDO
  ENDDO
ENDIF


! TS control variable

 
IF (YLVAZX%ltscv) THEN
  ii=0
    DO js=1,NOBNTV
      ii=ii+1
      IF (TSCVER/=RMDI) THEN
        TSCVX(js)=YLVAZX%tscv(ii) * TSCVER
      ELSE
        TSCVX(js)=0.0_JPRB
      ENDIF
  ENDDO
ENDIF


! MEAN WIND (LAM)

LL2DIMO = (NCONF/100 /= 1) .AND. (NCONF /= 801)

IF (YLVAZX%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO js=1,NFLEVL
      il=MYLEVS(js)
      ii=ii+1
      SPA1JB(js,jf)=YLVAZX%lamcv(ii) * TMEANUVER(il,jf)
    ENDDO
  ENDDO
ELSEIF (LELAM .AND. LL2DIMO) THEN
  SPA1JB(:,:)=0.0_JPRB
ENDIF

! Parameters to be estimated

IF (LVARBC) THEN ! Obs bias parameters
  IF (NOBPARAM/=SIZE(YLVAZX%params)) &
   & CALL ABOR1('CVAR2IN: Parameter section of control variable wrong length')
  ibeg = 1
  DO jg = 1, NOBGROUP
    iend = ibeg + YVARBC(jg)%NPARAM - 1
    YVARBC(jg)%APARAMS = YLVAZX%params(ibeg:iend)
    ibeg = iend + 1
  ENDDO
  CALL CVARBCIN
ENDIF

CALL DEALLOCATE_CTLVEC(YLVAZX)

!     1.    Convert X into X+Xb : add background
!           -------------------------------------

CALL GSTATS(1844,0)
IF (LSUBBG) CALL ADDBGS(SPA3JB,SPA2JB,SPA1JB)
CALL GSTATS(1844,1)

IF (LHOOK) CALL DR_HOOK('CVAR2IN',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2IN
