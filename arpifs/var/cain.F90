SUBROUTINE CAIN(YDVAZX)

!     Purpose.
!     --------
!       Canonical injection.

!     Explicit arguments :
!     --------------------
!       YDVAZX  : CONTROL VARIABLE (INPUT)

!     Author.
!     -------
!       Y.Tremolet (from Mike Fisher's CAIN_SCALE_HELPER)

!     Modifications.
!     --------------
!        Original : 2002-08-05
!     C.Fischer   03-04-02 Aladin spectral treatment added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher 17-Mar-2004 Abort if wavelet Jb
!        Y.Tremolet    18-Mar-2004 Fix 2D arrays
!        D.Dee    19-Mar-2003  Variational bias correction
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control variable
!        C.Soci   07-Oct-2004 set Im coef for n=0 to 0 moved in SPECIMZERO 
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMDIM  , ONLY: NS3D, NS2D, NFLEVL, NSPEC2
USE YOMCT0  , ONLY: NCONF, LELAM
USE YOMMP   , ONLY: NPSP
USE YOMSP   , ONLY: SPA3, SPA2, SPA1
USE YOMTVRAD, ONLY: TOVSCVX
USE YOMDIMO , ONLY: NOBTOV, NOBNTV
USE YOMCVA  , ONLY: NVA3D, NVA2D, NVA1D, NVATOVV, YSCALP
USE YOMVAR  , ONLY: LVARBC
USE YOMVARBC, ONLY: YVARBC, NOBGROUP, NOBPARAM
USE MODEL_ERROR, ONLY: SPMODERR, GPMODERR, NVE2D, NVE3D, NGRBMERRCV
USE YOMWAVELET, ONLY: LJBWAVELET
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE SPECTRAL_FIELDS, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), ALLOCATE_SPEC, DEALLOCATE_SPEC
USE YOMTS, ONLY : TSCVX


IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
INTEGER(KIND=JPIM) :: JL, JS, JF, II, JG, IBEG, IEND
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(SPECTRAL_FIELD) :: YLSPERR

#include "abor1.intfb.h"
#include "spec2spgp.intfb.h"
#include "specimzero.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAIN',0,ZHOOK_HANDLE)
CALL GSTATS(1838,0)

IF (LJBWAVELET) CALL ABOR1 ('CAIN CANNOT BE USED WITH WAVELET JB')

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------
IF (NCONF/100 /= 1.AND.NCONF /= 801) THEN
  WHERE (YSCALP%data==0.0_JPRB) YDVAZX%data=0.0_JPRB
ENDIF

! Initial condition
! -----------------
IF (YDVAZX%linitcv) THEN
  ii=0
  IF (NPSP==1) THEN
    DO jf=1,NVA2D
      DO js=1,NSPEC2
        ii=ii+1
        SPA2(js,jf)=YDVAZX%initcv(ii)
      ENDDO
    ENDDO
  ENDIF
  DO jf=1,NVA3D
    DO js=1,NSPEC2
      DO jl=1,NFLEVL
        ii=ii+1
        SPA3(jl,js,jf)=YDVAZX%initcv(ii)
      ENDDO
    ENDDO
  ENDDO
  IF (SIZE(YDVAZX%initcv)/=ii) CALL ABOR1('CAIN: initcv wrong length')
ELSE
  SPA2(:,:)  =0.0_JPRB
  SPA3(:,:,:)=0.0_JPRB
ENDIF

! Model error
! -----------
IF (YDVAZX%lmoderr) THEN
  CALL ALLOCATE_SPEC(YLSPERR,YDVAZX%NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)
  YLSPERR=YDVAZX%MODERR
  CALL SPEC2SPGP(YLSPERR,SPMODERR,GPMODERR)
  CALL DEALLOCATE_SPEC(YLSPERR)
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZX%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      TOVSCVX(js,jf)=YDVAZX%tovscv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZX%tovscv)) &
   & CALL ABOR1('CAIN: TOVS control variable wrong length')  
ENDIF

! TS control variable
! ---------------------

 IF (YDVAZX%ltscv) THEN
   ii=0
     DO js=1,NOBNTV
       ii=ii+1
       TSCVX(js)=YDVAZX%tscv(ii)
   ENDDO
   IF (ii/=SIZE(YDVAZX%tscv)) CALL ABOR1('CAIN: TS control variable wrong length')
 ENDIF


! MEAN WIND (LAM)
! ---------------
IF (YDVAZX%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO jl=1,NFLEVL
      ii=ii+1
      SPA1(jl,jf)=YDVAZX%lamcv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZX%lamcv)) &
   & CALL ABOR1('CAIN: LAM control variable wrong length')  
ENDIF

! Obs bias parameter estimation
! -----------------------------
IF (LVARBC) THEN
  IF (nobparam/=SIZE(YDVAZX%params)) &
   & CALL ABOR1('CAIN: Parameter section of control variable wrong length')  
  ibeg = 1
  DO jg = 1, nobgroup
    iend = ibeg + yvarbc(jg)%nparam - 1
    yvarbc(jg)%params = YDVAZX%params(ibeg:iend)
    ibeg = iend + 1
  ENDDO
ENDIF

! Set imaginary coef for m=0 to zero (+ for n=0 to 0 when LAM).
CALL SPECIMZERO

!     2.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
IF (NCONF/100 == 2.OR.NCONF/10 == 42.OR.NCONF/10 == 52) THEN
  IF (NPSP==1) THEN
    DO jf=NVA2D+1,NS2D
      SPA2(:,jf)=0.0_JPRB
    ENDDO
  ENDIF
  DO jf=NVA3D+1,NS3D
    SPA3(:,:,jf)=0.0_JPRB
  ENDDO
  IF (LELAM) THEN
    SPA1(:,:)=0.0_JPRB
  ENDIF
ENDIF

CALL GSTATS(1838,1)

IF (LHOOK) CALL DR_HOOK('CAIN',1,ZHOOK_HANDLE)
END SUBROUTINE CAIN
