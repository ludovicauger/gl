SUBROUTINE CAININAD(YDVAZG)

!     Purpose.
!     --------
!       Inverse adjoint canonical injection.

!     Explicit arguments :
!     --------------------
!       YDVAZG  : CONTROL VARIABLE (INPUT)

!     Author.
!     -------
!       Y.Tremolet (from CAININAD_SCALE_HELPER)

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
USE YOMDIM  , ONLY: NSMAX, NSPEC2, NS3D, NS2D, NFLEVL
USE YOMCT0  , ONLY: NCONF, LELAM
USE YOMMP   , ONLY: MYSETW, NPROCM, NPSP
USE YOMLAP  , ONLY: NASM0
USE YOMSP   , ONLY: SPA3, SPA2, SPA1
USE YOMTVRAD, ONLY: TOVSCVX
USE YOMDIMO , ONLY: NOBTOV,  NOBNTV
USE YOMCVA  , ONLY: NVA3D, NVA2D, NVA1D, NVATOVV, YSCALP
USE YOMVAR  , ONLY: LVARBC
USE YOMVARBC, ONLY: YVARBC, NOBGROUP, NOBPARAM
USE MODEL_ERROR, ONLY: SPMODERR, GPMODERR, NVE2D, NVE3D, NGRBMERRCV
USE YOMWAVELET, ONLY: LJBWAVELET
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE SPECTRAL_FIELDS, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), ALLOCATE_SPEC, DEALLOCATE_SPEC
USE YOMTS,  ONLY: TSCVX


IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDVAZG 
REAL(KIND=JPRB) :: ZMULM(NSPEC2)
INTEGER(KIND=JPIM) ::  JN, JS, JL, JF, II, JG, IBEG, IEND
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(SPECTRAL_FIELD) :: YLSPERR

#include "abor1.intfb.h"
#include "spec2spgp.intfb.h"
#include "specimzero.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAININAD',0,ZHOOK_HANDLE)

IF (LJBWAVELET) CALL ABOR1 ('CAININAD CANNOT BE USED WITH WAVELET JB')

!     1.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------


IF (LELAM) THEN
! LAM case - no filtering of coefficients
  zmulm(:) = 1.0_JPRB
ELSE
  zmulm(:) = 0.5_JPRB
  IF (MYSETW == NPROCM(0)) THEN
    DO jn=0,NSMAX
      zmulm(NASM0(0)+2*jn  ) = 1.0_JPRB  ! Real part
      zmulm(NASM0(0)+2*jn+1) = 0.0_JPRB  ! Imaginary part
    ENDDO
  ENDIF
ENDIF

! Initial condition
! -----------------
IF (YDVAZG%linitcv) THEN
  ii=0
  IF (NPSP==1) THEN
    DO jf=1,NVA2D
      DO js=1,NSPEC2
        ii=ii+1
        SPA2(js,jf) = YDVAZG%initcv(ii) * zmulm(js) * YSCALP%initcv(ii)  
      ENDDO
    ENDDO
  ENDIF
  DO jf=1,NVA3D
    DO js=1,NSPEC2
      DO jl=1,NFLEVL
        ii=ii+1
        SPA3(jl,js,jf) = YDVAZG%initcv(ii) * zmulm(js) * YSCALP%initcv(ii)  
      ENDDO
    ENDDO
  ENDDO
  IF (SIZE(YDVAZG%initcv)/=ii) CALL ABOR1('CAININAD: initcv wrong length')
ELSE
  SPA2(:,:)  =0.0_JPRB
  SPA3(:,:,:)=0.0_JPRB
ENDIF

! Model error
! -----------
IF (YDVAZG%lmoderr) THEN
  CALL ALLOCATE_SPEC(YLSPERR,YDVAZG%NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)
  YLSPERR=YDVAZG%MODERR
  CALL SPEC2SPGP(YLSPERR,SPMODERR,GPMODERR)
  CALL DEALLOCATE_SPEC(YLSPERR)
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZG%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      TOVSCVX(js,jf)=YDVAZG%tovscv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZG%tovscv)) &
   & CALL ABOR1('CAININAD: TOVS control variable wrong length')  
ENDIF
                                                                                                                                                                            
 ! TS control variable
 ! ---------------------
 IF (YDVAZG%ltscv) THEN
   ii=0
     DO js=1,NOBNTV
       ii=ii+1
       TSCVX(js)=YDVAZG%tscv(ii)
     ENDDO
   IF (ii/=SIZE(YDVAZG%tscv)) &
    & CALL ABOR1('CAININAD: TS control variable wrong length')
 ENDIF


! MEAN WIND (LAM)
! ---------------
IF (YDVAZG%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO jl=1,NFLEVL
      ii=ii+1
      SPA1(jl,jf) = YDVAZG%lamcv(ii) * YSCALP%lamcv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZG%lamcv)) &
   & CALL ABOR1('CAININAD: LAM control variable wrong length')  
ENDIF

! Obs bias parameter estimation
! -----------------------------
IF (LVARBC) THEN
  IF (nobparam/=SIZE(YDVAZG%params)) &
   & CALL ABOR1('CAININAD: Parameter section of control variable wrong length')  
  ibeg = 1
  DO jg = 1, nobgroup
    iend = ibeg + yvarbc(jg)%nparam - 1
    yvarbc(jg)%params = YDVAZG%params(ibeg:iend)
    ibeg = iend + 1
  ENDDO
ENDIF

! Set imaginary coef for m=0 to zero (+ for n=0 to 0 when LAM).
CALL SPECIMZERO

!     1.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
IF(NCONF/100 == 2.OR.NCONF/10 == 42.OR.NCONF/10 == 52)THEN
  IF (NPSP==1) THEN
    DO jf=NVA2D+1,NS2D
      SPA2(:,jf) = 0.0_JPRB
    ENDDO
  ENDIF
  DO jf=NVA3D+1,NS3D
    SPA3(:,:,jf) = 0.0_JPRB
  ENDDO
  IF (LELAM) THEN
    SPA1(:,:) = 0.0_JPRB
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('CAININAD',1,ZHOOK_HANDLE)
END SUBROUTINE CAININAD
