SUBROUTINE CVAR2INAD (YDVAZG)

!     CVAR2INAD : Transformation of model fields, inverse adjoint

!     Purpose: Transform from Jb-normalized departures w.r.t. background
!     --------           to model variables

!     Externals:
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications:
!     --------------
!      Mike Fisher 2001-12-03   Omega-equation balance operator
!      Y.Tremolet  2002-08-05   Use control_vectors.
!      D. Dee      2003-12-12   Variational bias correction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher      17-Mar-2004 Wavelet Jb
!      Y.Tremolet    18-Mar-2004 Model error change of variable
!      Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!      Y.Tremolet    27-Jul-2004 Improve model error
!      P.Burton :  29-09-04 LVARBC cleanup
!      C. Fischer    21-May-2005 really loop on lam1d cv component and scale by 
!                    its mean wind std dev
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMCVA   , ONLY : YSCALPSQRT, YRSCALPSQRT, NVATOVV, NVA1D, NVA2D, NVA3D
USE YOMGEM   , ONLY : NGPTOT
USE YOMJG    , ONLY : JB_STRUCT ! TMEANUVER, SKFCONF%LSKF, SKFCONF%NSKFVECS
                                ! SKFDATA%YSKFROT, SKFDATA%YSKFMAT,
                                ! SKFDATA%SKFSUBMAT, JB_DATA%SPJB
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, LVARBC, LTSCV
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER,NVATOVLEN
USE YOMDIM   , ONLY : NFLEVL, NFLEVG, NPROMA
USE VARBC_SETUP, ONLY : YVARBC, NOBGROUP, NOBPARAM
USE YOMMODEL_ERROR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE YOMDIMO , ONLY  : NOBNTV
USE CONTROL_VECTORS_COMM_MOD, ONLY : ALLGATHER_CVSECTION, SET_CVSECTION
USE CONTROL_VECTORS
USE YOMTS,  ONLY: TSCVX, TSCVER
USE YOMMP,  ONLY: MYLEVS

IMPLICIT NONE

TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDVAZG 

TYPE(control_vector) :: YLVAZG
INTEGER(KIND=JPIM) :: ii,ji,jj,jf,js,il,jg,ibeg,iend,INGPBLKS
REAL(KIND=JPRB) :: ZWORK1(JB_STRUCT%SKFCONF%NSKFVECS)
REAL(KIND=JPRB) :: ZPS
REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:), ZGP2(:,:,:)
INTEGER(KIND=JPIM) :: ib(NOBGROUP),ie(NOBGROUP)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
#include "abor1.intfb.h"
#include "cvarbcinad.intfb.h"
#include "cvar3inad.intfb.h"
#include "sqrtqinad.intfb.h"
#include "spec2gridad.intfb.h"
#include "jbtomodelad.intfb.h"
#include "spec_concat.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2INAD',0,ZHOOK_HANDLE)
CALL ALLOCATE_CTLVEC(YLVAZG)
CALL GSTATS(1448,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jj)
DO JJ=1,SIZE(YLVAZG%data)
  YLVAZG%data(jj) = 0.0_JPRB
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1448,1)

! Parameters to be estimated

IF (LVARBC) THEN ! Obs bias parameters
  CALL CVARBCINAD
  IF (NOBPARAM/=SIZE(YLVAZG%params)) &
   & CALL ABOR1('CVAR2INAD: Parameter section of control variable wrong length')
  ibeg = 1
  DO jg = 1, NOBGROUP
    iend = ibeg + YVARBC(jg)%NPARAM - 1
    ib(jg)=ibeg
    ie(jg)=iend
    ibeg = iend + 1
  ENDDO
  CALL GSTATS(1448,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jg)
  DO jg = 1, NOBGROUP
    YLVAZG%params(ib(jg):ie(jg)) = YVARBC(jg)%APARAMS
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1448,1)
ENDIF

! MEAN WIND (LAM)

IF (YDVAZG%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO js=1,NFLEVL
      il=MYLEVS(js)
      ii=ii+1
      YLVAZG%lamcv(ii) = JB_STRUCT%JB_DATA%SPJB%SP1D(js,jf) &
                      & *JB_STRUCT%JB_DATA%TMEANUVER(il,jf)
    ENDDO
  ENDDO
ENDIF

! TOVS control variable

IF (YDVAZG%ltovscv) THEN
  DO jf=1,NVATOVV
    CALL GSTATS(1448,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(js,ii)
    DO js=1,NVATOVLEN
      ii=(jf-1)*NVATOVLEN+js
      IF (TOVSCVER(js,jf)/=RMDI) THEN
        YLVAZG%tovscv(ii) = TOVSCVX(js,jf) * TOVSCVER(js,jf)
      ENDIF
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1448,1)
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
  il=SPCTLMODERR%nspsizel
  DO jj=1,NDIM_MODERR
    SPGPMODERR=0.0_JPRB
    CALL SPEC2GRIDAD(SPGPMODERR,GPMODERR(jj))
    CALL SPEC_CONCAT(SPMODERR(jj),SPGPMODERR,SPCTLMODERR)
    ii=(jj-1)*il
    CALL SQRTQINAD(SPCTLMODERR)
    YLVAZG%MODERR(ii+1:ii+il)=SPCTLMODERR
  ENDDO
ENDIF

! Initial condition

IF (YLVAZG%LINITCV) THEN
  INGPBLKS = (NGPTOT+NPROMA-1)/NPROMA

  ALLOCATE (ZGP3(NPROMA,NFLEVG*NVA3D,INGPBLKS))
  ALLOCATE (ZGP2(NPROMA,NVA2D,INGPBLKS))
  CALL GSTATS(1448,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jf)
  DO jf=1,NFLEVG*NVA3D
    ZGP3(:,jf,:)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1448,1)
  ZGP2(:,:,:)=0.0_JPRB

  CALL JBTOMODELAD(JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)
  CALL CVAR3INAD(YLVAZG,JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)

  DEALLOCATE (ZGP3)
  DEALLOCATE (ZGP2)
ENDIF

!     4.    Simplified Kalman Filter
!           ------------------------

IF (JB_STRUCT%SKFCONF%LSKF) THEN
  YLVAZG%data = YLVAZG%data * YSCALPSQRT%data

  DO JJ=1,JB_STRUCT%SKFCONF%NSKFVECS
    ZPS = DOT_PRODUCT(YLVAZG,JB_STRUCT%SKFDATA%YSKFROT(JJ))
    YLVAZG%data = YLVAZG%data - ZPS*JB_STRUCT%SKFDATA%YSKFROT(JJ)%data
  ENDDO

  CALL ALLGATHER_CVSECTION(YLVAZG,ZWORK1,1,JB_STRUCT%SKFCONF%NSKFVECS)

  DO JJ=1,JB_STRUCT%SKFCONF%NSKFVECS
    ZWORK1(JJ) = ZWORK1(JJ) + DOT_PRODUCT(JB_STRUCT%SKFDATA%YSKFMAT(JJ),YLVAZG)
  ENDDO

  DO ji=1,JB_STRUCT%SKFCONF%NSKFVECS
    ZWORK1(ji) = ZWORK1(ji)/JB_STRUCT%SKFDATA%SKFSUBMAT(ji,ji)
    DO jj=ji+1,JB_STRUCT%SKFCONF%NSKFVECS
      ZWORK1(jj) = ZWORK1(jj) - ZWORK1(ji)*JB_STRUCT%SKFDATA%SKFSUBMAT(ji,jj)
    ENDDO
  ENDDO

  CALL SET_CVSECTION(ZWORK1,YLVAZG,1,JB_STRUCT%SKFCONF%NSKFVECS)

  DO JJ=JB_STRUCT%SKFCONF%NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(YLVAZG,JB_STRUCT%SKFDATA%YSKFROT(JJ))
    YLVAZG%data = YLVAZG%data - ZPS*JB_STRUCT%SKFDATA%YSKFROT(JJ)%data
  ENDDO

  YDVAZG%data = YDVAZG%data + YLVAZG%data * YRSCALPSQRT%data
ELSE
  CALL GSTATS(1448,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jj)
  DO jj=1,SIZE(YDVAZG%data)
    YDVAZG%data(jj) = YDVAZG%data(jj) + YLVAZG%data(jj)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1448,1)
ENDIF

CALL DEALLOCATE_CTLVEC(YLVAZG)

IF (LHOOK) CALL DR_HOOK('CVAR2INAD',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2INAD
