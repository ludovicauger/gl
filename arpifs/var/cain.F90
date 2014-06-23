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
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LR2D, NCONF, LELAM
USE YOMMP    , ONLY : YRMP
USE YOMSP    , ONLY : SPA3
USE YOMGFL   , ONLY : YRGFL
USE YOM_YGFL , ONLY : YGFL
USE YOMSATS  , ONLY : TOVSCVX, NVATOVLEN
USE YOMDIMO  , ONLY : NOBNTV
USE YOMCVA   , ONLY : CVA_DATA, SCALP_STRUCT
USE YOMVAR   , ONLY : LVARBC
USE YOMTS    , ONLY : TSCVX
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE YOMJG    , ONLY : JB_STRUCT
USE VARBC_SETUP, ONLY : YVARBC, NOBGROUP, NOBPARAM
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: jl, js, jf, ii, jg, ibeg, iend, il, jj, jghg, jgrg
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:,:)

!     ------------------------------------------------------------------

#include "inv_trans.h"

#include "abor1.intfb.h"
#include "spec2grid.intfb.h"
#include "specimzero.intfb.h"
#include "spec_split.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(YGRG=>YGFL%YGRG, YGHG=>YGFL%YGHG, YO3=>YGFL%YO3, NGHG=>YGFL%NGHG, &
 & YQ=>YGFL%YQ, NGRG=>YGFL%NGRG)
IF (LHOOK) CALL DR_HOOK('CAIN',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL GSTATS(1838,0)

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
  IF (YRMP%NPSP==1) THEN
    DO jf=1,CVA_DATA%NVA2D
      DO js=1,YRDIM%NSPEC2
        ii=ii+1
        SPA3%SP2D(js,jf)=YDVAZX%initcv%data(ii)
      ENDDO
    ENDDO
  ENDIF
  IF (YRDIMF%NS3D > CVA_DATA%NVA3D) THEN
    CALL ABOR1('CAIN: UNEXPECTED INCONSITENCY NS3D > CVA_DATA%NVA3D ')
  ENDIF
  DO jf=1,YRDIMF%NS3D
    DO js=1,YRDIM%NSPEC2
      DO jl=1,YRDIMV%NFLEVL
        ii=ii+1
        SPA3%SP3D(jl,js,jf)=YDVAZX%initcv%data(ii)
      ENDDO
    ENDDO
  ENDDO
! Transform spectral control vector fields to grid point model state fields where required
  IF (YRDIMF%NS3D < CVA_DATA%NVA3D) THEN
    ALLOCATE(ZSP(YRDIMV%NFLEVL,YRDIM%NSPEC2))
    IF (YQ%LGP) THEN
      DO js=1,YRDIM%NSPEC2
        DO jl=1,YRDIMV%NFLEVL
          ii=ii+1
          ZSP(jl,js)=YDVAZX%initcv%data(ii)
        ENDDO
      ENDDO
      CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=YRMP%NBSETLEV,KPROMA=YRDIM%NPROMA,&
       & PGP=YRGFL%GFL(:,:,YQ%MP,:))
    ENDIF
    IF (YO3%LGP) THEN
      DO js=1,YRDIM%NSPEC2
        DO jl=1,YRDIMV%NFLEVL
          ii=ii+1
          ZSP(jl,js)=YDVAZX%initcv%data(ii)
        ENDDO
      ENDDO
      CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=YRMP%NBSETLEV,KPROMA=YRDIM%NPROMA,&
       & PGP=YRGFL%GFL(:,:,YO3%MP,:))
    ENDIF
    DO JGHG=1,NGHG
      IF (YGHG(JGHG)%LGP) THEN
        DO js=1,YRDIM%NSPEC2
          DO jl=1,YRDIMV%NFLEVL
            ii=ii+1
            ZSP(jl,js)=YDVAZX%initcv%data(ii)
          ENDDO
        ENDDO
        CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=YRMP%NBSETLEV,KPROMA=YRDIM%NPROMA,&
         & PGP=YRGFL%GFL(:,:,YGHG(JGHG)%MP,:))
      ENDIF
    ENDDO
    DO JGRG=1,NGRG
      IF (YGRG(JGRG)%LGP) THEN
        DO js=1,YRDIM%NSPEC2
          DO jl=1,YRDIMV%NFLEVL
            ii=ii+1
            ZSP(jl,js)=YDVAZX%initcv%data(ii)
          ENDDO
        ENDDO
        CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=YRMP%NBSETLEV,KPROMA=YRDIM%NPROMA,&
         & PGP=YRGFL%GFL(:,:,YGRG(JGRG)%MP,:))
      ENDIF
    ENDDO
    DEALLOCATE(ZSP)
  ENDIF
  IF (SIZE(YDVAZX%initcv%data)/=ii) CALL ABOR1('CAIN: initcv wrong length')
ELSE
  SPA3%SP2D(:,:)  =0.0_JPRB
  SPA3%SP3D(:,:,:)=0.0_JPRB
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
    DO jl=1,YRDIMV%NFLEVL
      ii=ii+1
      SPA3%SP1D(jl,jf)=YDVAZX%lamcv(ii)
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
  IF (YRMP%NPSP==1) THEN
    DO jf=CVA_DATA%NVA2D+1,YRDIMF%NS2D
      SPA3%SP2D(:,jf)=0.0_JPRB
    ENDDO
  ENDIF
  DO jf=CVA_DATA%NVA3D+1,YRDIMF%NS3D
    SPA3%SP3D(:,:,jf)=0.0_JPRB
  ENDDO
  IF (LELAM) THEN
    SPA3%SP1D(:,:)=0.0_JPRB
  ENDIF
ENDIF

CALL GSTATS(1838,1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAIN',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE CAIN
