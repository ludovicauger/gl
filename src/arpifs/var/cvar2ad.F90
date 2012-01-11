SUBROUTINE CVAR2AD (YDVAZG)

!     CVAR2AD : Transformation of model fields, adjoint

!     Purpose: Transform from model variables
!     --------           to Jb-normalized departures w.r.t. background, adjoint

!     Externals:
!     ----------

!     Author.     W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!      Mike Fisher 2001-12-03   Omega-equation balance operator
!      Y.Tremolet  2002-08-05   Use control_vectors.
!      D. Dee      2003-12-12   Variational bias correction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher    17-Mar-2004  Wavelet Jb
!      Y.Tremolet    18-Mar-2004 Model error change of variable
!      Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!      Y.Tremolet    27-Jul-2004 Improve model error
!      P.Burton :  29-09-04 LVARBC cleanup
!      C. Fischer    21-May-2005 Really loop on lam1d cv component 
!                                  and scale by its mean wind std dev
!      Elias Holm    08-10-20  Interface cvar3ad includes gridpoint fields.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCVA   , ONLY : YSCALPSQRT, YRSCALPSQRT, NVATOVV, NVA1D, NVA2D, NVA3D
USE YOMGEM   , ONLY : NGPTOT
USE YOMJG    , ONLY : JB_STRUCT ! TMEANUVER, SKFCONF%LSKF, SKFCONF%NSKFVECS,
                                ! SKFDATA%YSKFROT   ,SKFDATA%YSKFMAT,
                                ! SKFDATA%SKFSUBMAT, JB_DATA%SPJB
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, LVARBC, LTSCV
USE YOMTVRAD , ONLY : TOVSCVX, TOVSCVER,NVATOVLEN
USE YOMDIMO  , ONLY : NOBNTV
USE YOMDIM   , ONLY : NFLEVL, NFLEVG, NPROMA
USE VARBC_SETUP, ONLY : YVARBC, NOBGROUP, NOBPARAM
USE YOMMODEL_ERROR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE CONTROL_VECTORS_COMM_MOD, ONLY : ALLGATHER_CVSECTION, SET_CVSECTION
USE CONTROL_VECTORS
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=)
USE YOMTS, ONLY: TSCVX, TSCVER
USE YOMMP,  ONLY: MYLEVS

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZG 

INTEGER(KIND=JPIM) :: ii,ji,jj,jf,js,il,jg,ibeg,iend,INGPBLKS
REAL(KIND=JPRB) :: ZWORK1(JB_STRUCT%SKFCONF%NSKFVECS)
REAL(KIND=JPRB) :: ZWORK2(JB_STRUCT%SKFCONF%NSKFVECS)
REAL(KIND=JPRB) :: ZPS
REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:), ZGP2(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cvarbcad.intfb.h"
#include "cvar3ad.intfb.h"
#include "sqrtqad.intfb.h"
#include "grid2specad.intfb.h"
#include "spec_split.intfb.h"

!     ------------------------------------------------------------------

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2AD',0,ZHOOK_HANDLE)
IF (JB_STRUCT%SKFCONF%LSKF) THEN
  YDVAZG%data = YDVAZG%data * YSCALPSQRT%data

!*     Apply the inverse transpose of the rotation matrix

  DO JJ=1,JB_STRUCT%SKFCONF%NSKFVECS
    ZPS = DOT_PRODUCT(YDVAZG,JB_STRUCT%SKFDATA%YSKFROT(JJ))
    YDVAZG%data = YDVAZG%data - ZPS*JB_STRUCT%SKFDATA%YSKFROT(JJ)%data
  ENDDO

!*     Apply the square root inverse covariance matrix

  CALL ALLGATHER_CVSECTION(YDVAZG,ZWORK2,1,JB_STRUCT%SKFCONF%NSKFVECS)

  ZWORK1=ZWORK2  ! Otherwise needs adding inside SET_CVSECTION

  DO ji=1,JB_STRUCT%SKFCONF%NSKFVECS
    DO jj=ji,JB_STRUCT%SKFCONF%NSKFVECS
      ZWORK1(jj) = ZWORK1(jj) + JB_STRUCT%SKFDATA%SKFSUBMAT(ji,jj)*ZWORK2(ji)
    ENDDO
  ENDDO

  DO jj=1,JB_STRUCT%SKFCONF%NSKFVECS
    ZWORK1(jj) = ZWORK1(jj) + DOT_PRODUCT(JB_STRUCT%SKFDATA%YSKFMAT(jj),YDVAZG)
  ENDDO

  CALL SET_CVSECTION(ZWORK1,YDVAZG,1,JB_STRUCT%SKFCONF%NSKFVECS)

!*     Apply the transpose of the rotation matrix

  DO JJ=JB_STRUCT%SKFCONF%NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(YDVAZG,JB_STRUCT%SKFDATA%YSKFROT(JJ))
    YDVAZG%data = YDVAZG%data - ZPS*JB_STRUCT%SKFDATA%YSKFROT(JJ)%data
  ENDDO

  YDVAZG%data = YDVAZG%data * YRSCALPSQRT%data
ENDIF

!     3.    Square root of correlation operator
!           -----------------------------------

! Initial condition

IF (YDVAZG%LINITCV) THEN
  INGPBLKS = (NGPTOT+NPROMA-1)/NPROMA
  ALLOCATE (ZGP3(NPROMA,NFLEVG*NVA3D,INGPBLKS))
  ALLOCATE (ZGP2(NPROMA,NVA2D,INGPBLKS))

  CALL CVAR3AD(JB_STRUCT%JB_DATA%SPJB,YDVAZG,ZGP3,ZGP2)

  DEALLOCATE (ZGP3)
  DEALLOCATE (ZGP2)
ELSE
  JB_STRUCT%JB_DATA%SPJB=0.0_JPRB
ENDIF

! Model Error
IF (YDVAZG%nmoderr>0) THEN
  il=SPCTLMODERR%nspsizel
  DO jj=1,NDIM_MODERR
    ii=(jj-1)*il
    SPCTLMODERR=YDVAZG%MODERR(ii+1:ii+il)
    CALL SQRTQAD(SPCTLMODERR)
    GPMODERR(jj)=0.0_JPRB
    CALL SPEC_SPLIT(SPCTLMODERR,SPMODERR(jj),SPGPMODERR)
    CALL GRID2SPECAD(GPMODERR(jj),SPGPMODERR)
  ENDDO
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
      IF (JB_STRUCT%JB_DATA%TMEANUVER(il,jf)/=0.) THEN
        JB_STRUCT%JB_DATA%SPJB%SP1D(js,jf)= &
                        & JB_STRUCT%JB_DATA%SPJB%SP1D(js,jf) + &
                        & YDVAZG%lamcv(ii)/JB_STRUCT%JB_DATA%TMEANUVER(il,jf)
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
