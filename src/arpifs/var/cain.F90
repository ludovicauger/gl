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
!        M.Fisher      17-Mar-2004 Abort if wavelet Jb
!        Y.Tremolet    18-Mar-2004 Fix 2D arrays
!        D.Dee         19-Mar-2003  Variational bias correction
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!        Y.Tremolet    27-Jul-2004 Improve model error
!        C.Soci        07-Oct-2004 set Im coef for n=0 to 0 moved in SPECIMZERO 
!        P.Burton :  29-09-04 LVARBC cleanup
!        L.Isaksen     05-Sep-2005 Adapt for grid point q
!        A.Dethof      23-Jan-2007 Add GEMS GRG fields    
!        M.Fisher      15-Feb-2013 SCALP_STRUCT and CVA_DATA
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN,    ONLY : NULOUT
USE YOMDIM   , ONLY : NSPEC2, NPROMA
USE YOMDIMV  , ONLY : NFLEVL
USE YOMDIMF  , ONLY : NS3D, NS2D
USE YOMCT0   , ONLY : LR2D, NCONF, LELAM
USE YOMMP    , ONLY : NPSP, NBSETLEV
USE YOMSP    , ONLY : SPA3, SPA2, SPA1
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YQ, YO3, YGHG, NGHG, YGRG, NGRG
USE YOMSATS  , ONLY : TOVSCVX, NVATOVLEN
USE YOMDIMO  , ONLY : NOBNTV
USE YOMCVA   , ONLY : CVA_DATA, SCALP_STRUCT
USE YOMVAR   , ONLY : LVARBC
USE YOMTS    , ONLY : TSCVX
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE YOMJG    , ONLY : JB_STRUCT
USE VARBC_SETUP, ONLY : YVARBC, NOBGROUP, NOBPARAM
USE YOMALPHA, ONLY    : ALPHA_CV 
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: jl, js, jf, ii, jg, ibeg, iend, il, jj, jghg, jgrg
INTEGER(KIND=JPIM) :: jjs,jscale
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:,:)

!     ------------------------------------------------------------------

#include "inv_trans.h"
#include "einv_trans.h"

#include "abor1.intfb.h"
#include "spec2grid.intfb.h"
#include "specimzero.intfb.h"
#include "spec_split.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAIN',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL GSTATS(1838,0)

WRITE(NULOUT,*) 'debug:CAIN:we are in CAIN'

IF (JB_STRUCT%WJBCONF%LJBWAVELET) CALL ABOR1 ('CAIN CANNOT BE USED WITH WAVELET JB')

!     2.1   ADJOINT OF CAINAD IF SCALP_STRUCT%SCALP=0.
!           -----------------------------
IF (NCONF/100 /= 1.AND.NCONF /= 801) THEN
  WHERE (SCALP_STRUCT%YSCALP%data==0.0_JPRB) YDVAZX%data=0.0_JPRB
ENDIF

! Initial condition
! -----------------
IF (YDVAZX%linitcv) THEN
  ii=0
  IF (NPSP==1) THEN
    DO jf=1,CVA_DATA%NVA2D
      DO js=1,NSPEC2
        ii=ii+1
        SPA2(js,jf)=YDVAZX%initcv%data(ii)
      ENDDO
    ENDDO
  ENDIF
  IF (NS3D > CVA_DATA%NVA3D) THEN
    CALL ABOR1('CAIN: UNEXPECTED INCONSITENCY NS3D > CVA_DATA%NVA3D ')
  ENDIF
  DO jf=1,NS3D
    DO js=1,NSPEC2
      DO jl=1,NFLEVL
        ii=ii+1
        SPA3(jl,js,jf)=YDVAZX%initcv%data(ii)
      ENDDO
    ENDDO
  ENDDO
! Transform spectral control vector fields to grid point model state fields where required
  IF (NS3D < CVA_DATA%NVA3D) THEN
    ALLOCATE(ZSP(NFLEVL,NSPEC2))
    IF (YQ%LGP) THEN
      DO js=1,NSPEC2
        DO jl=1,NFLEVL
          ii=ii+1
          ZSP(jl,js)=YDVAZX%initcv%data(ii)
        ENDDO
      ENDDO
      IF (LELAM) THEN
      CALL EINV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YQ%MP,:)) 
      ELSE
      CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YQ%MP,:))
      ENDIF
    ENDIF
    IF (YO3%LGP) THEN
      DO js=1,NSPEC2
        DO jl=1,NFLEVL
          ii=ii+1
          ZSP(jl,js)=YDVAZX%initcv%data(ii)
        ENDDO
      ENDDO
      IF (LELAM) THEN
      CALL EINV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YO3%MP,:))

      ELSE 
      CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YO3%MP,:))
      ENDIF
    ENDIF
    DO JGHG=1,NGHG
      IF (YGHG(JGHG)%LGP) THEN
        DO js=1,NSPEC2
          DO jl=1,NFLEVL
            ii=ii+1
            ZSP(jl,js)=YDVAZX%initcv%data(ii)
          ENDDO
        ENDDO
        IF (LELAM) THEN
        CALL EINV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YGHG(JGHG)%MP,:)) 
        ELSE   
        CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YGHG(JGHG)%MP,:))
        ENDIF
      ENDIF
    ENDDO
    DO JGRG=1,NGRG
      IF (YGRG(JGRG)%LGP) THEN
        DO js=1,NSPEC2
          DO jl=1,NFLEVL
            ii=ii+1
            ZSP(jl,js)=YDVAZX%initcv%data(ii)
          ENDDO
        ENDDO
        IF (LELAM) THEN
        CALL EINV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YGRG(JGRG)%MP,:))

        ELSE 
        CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YGRG(JGRG)%MP,:))
        ENDIF
      ENDIF
    ENDDO
    DEALLOCATE(ZSP)
  ENDIF
  IF (SIZE(YDVAZX%initcv%data)/=ii) CALL ABOR1('CAIN: initcv wrong length')
ELSE
  SPA2(:,:)  =0.0_JPRB
  SPA3(:,:,:)=0.0_JPRB
ENDIF

! Model error
! -----------
IF (YDVAZX%nmoderr>0) THEN
  ii=0
  il=SPCTLMODERR%nspsizel
  DO jj=1,NDIM_MODERR
    SPCTLMODERR=YDVAZX%MODERR(ii+1:ii+il)
    CALL SPEC_SPLIT(SPCTLMODERR,SPMODERR(jj),SPGPMODERR)
    CALL SPEC2GRID(SPGPMODERR,GPMODERR(jj))
    ii=ii+il
  ENDDO
  IF (ii/=SIZE(YDVAZX%MODERR)) CALL ABOR1('CAIN: moderr wrong length')
ENDIF

! ALPHA control variable 
!--------------------------------------------------------------
!WRITE(NULOUT,*) 'debug:CAIN:NALPHA', YDVAZX%nalpha
IF (YDVAZX%nalpha>0) THEN
 il = ALPHA_CV%nspsizel
 ALPHA_CV = YDVAZX%ALPHA(1:il)
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZX%ltovscv) THEN
  ii=0
  DO jf=1,CVA_DATA%NVATOVV
    DO js=1,NVATOVLEN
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
  DO jf=1,CVA_DATA%NVA1D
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
  IF (NOBPARAM/=SIZE(YDVAZX%params)) &
   & CALL ABOR1('CAIN: Parameter section of control variable wrong length')  
  ibeg = 1
  DO jg = 1, NOBGROUP
    iend = ibeg + YVARBC(jg)%NPARAM - 1
    YVARBC(jg)%APARAMS = YDVAZX%params(ibeg:iend)
    ibeg = iend + 1
  ENDDO
ENDIF

! Set imaginary coef for m=0 to zero (+ for n=0 to 0 when LAM).
CALL SPECIMZERO

!     2.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
IF (LR2D) THEN
  IF (NPSP==1) THEN
    DO jf=CVA_DATA%NVA2D+1,NS2D
      SPA2(:,jf)=0.0_JPRB
    ENDDO
  ENDIF
  DO jf=CVA_DATA%NVA3D+1,NS3D
    SPA3(:,:,jf)=0.0_JPRB
  ENDDO
  IF (LELAM) THEN
    SPA1(:,:)=0.0_JPRB
  ENDIF
ENDIF

CALL GSTATS(1838,1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAIN',1,ZHOOK_HANDLE)
END SUBROUTINE CAIN
