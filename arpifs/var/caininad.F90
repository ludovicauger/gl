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
!        M.Fisher      17-Mar-2004 Abort if wavelet Jb
!        Y.Tremolet    18-Mar-2004 Fix 2D arrays
!        D.Dee         19-Mar-2003  Variational bias correction
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!        Y.Tremolet    27-Jul-2004 Improve model error
!        C.Soci        07-Oct-2004 set Im coef for n=0 to 0 moved in SPECIMZERO
!        P.Burton :  29-09-04 LVARBC cleanup
!        L.Isaksen     05-Sep-2005 Adapt for grid point q
!        A.Dethof      23-Jan-2007 Add GEMS GRG fields
!        M.Fisher  15-Feb-2013 CVA_DATA and SCALP_STRUCT
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LR2D, LELAM
USE YOMMP0   , ONLY : MYSETW
USE YOMMP    , ONLY : YRMP
USE YOMLAP   , ONLY : YRLAP
USE YOMSP    , ONLY : SPA3
USE YOMGFL   , ONLY : YRGFL
USE YOM_YGFL , ONLY : YGFL
USE YOMSATS  , ONLY : TOVSCVX, NVATOVLEN
USE YOMDIMO  , ONLY : NOBNTV
USE YOMCVA   , ONLY : CVA_DATA, SCALP_STRUCT
USE YOMVAR   , ONLY : LVARBC
USE YOMJG    , ONLY : JB_STRUCT
USE YOMTS    , ONLY : TSCVX
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE VARBC_SETUP,ONLY: YVARBC, NOBGROUP, NOBPARAM
USE CONTROL_VECTORS
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDVAZG 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZMULM(YRDIM%NSPEC2)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:,:)
INTEGER(KIND=JPIM) ::  jn, js, jl, jf, ii, jg, ibeg, iend, il, jj, jghg, jgrg
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "dir_transad.h"

#include "abor1.intfb.h"
#include "grid2specad.intfb.h"
#include "specimzero.intfb.h"
#include "spec_split.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NS3D=>YRDIMF%NS3D, NS2D=>YRDIMF%NS2D, &
 & NSPEC2=>YRDIM%NSPEC2, NPROMA=>YRDIM%NPROMA, NSMAX=>YRDIM%NSMAX, &
 & NPSP=>YRMP%NPSP, NPROCM=>YRMP%NPROCM, NBSETLEV=>YRMP%NBSETLEV, &
 & YGRG=>YGFL%YGRG, YGHG=>YGFL%YGHG, YO3=>YGFL%YO3, NGHG=>YGFL%NGHG, &
 & YQ=>YGFL%YQ, NGRG=>YGFL%NGRG, &
 & GFL=>YRGFL%GFL, &
 & NFLEVL=>YRDIMV%NFLEVL)
IF (LHOOK) CALL DR_HOOK('CAININAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (JB_STRUCT%WJBCONF%LJBWAVELET) CALL ABOR1 ('CAININAD CANNOT BE USED WITH WAVELET JB')

!     1.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------

IF (LELAM) THEN
! LAM case - no filtering of coefficients
  zmulm(:) = 1.0_JPRB
ELSE
  zmulm(:) = 0.5_JPRB
  IF (MYSETW == NPROCM(0)) THEN
    DO jn=0,NSMAX
      zmulm(YRLAP%NASM0(0)+2*jn  ) = 1.0_JPRB  ! Real part
      zmulm(YRLAP%NASM0(0)+2*jn+1) = 0.0_JPRB  ! Imaginary part
    ENDDO
  ENDIF
ENDIF

! Initial condition
! -----------------
IF (YDVAZG%linitcv) THEN
  ii=0
  IF (NPSP==1) THEN
    DO jf=1,CVA_DATA%NVA2D
      DO js=1,NSPEC2
        ii=ii+1
        SPA3%SP2D(js,jf) = YDVAZG%initcv%data(ii) * zmulm(js) * SCALP_STRUCT%YSCALP%initcv%data(ii)  
      ENDDO
    ENDDO
  ENDIF
  IF (NS3D > CVA_DATA%NVA3D) THEN
    CALL ABOR1('CAININ: UNEXPECTED INCONSITENCY NS3D > CVA_DATA%NVA3D ')
  ENDIF
  DO jf=1,NS3D
    DO js=1,NSPEC2
      DO jl=1,NFLEVL
        ii=ii+1
        SPA3%SP3D(jl,js,jf) = YDVAZG%initcv%data(ii) * zmulm(js) * SCALP_STRUCT%YSCALP%initcv%data(ii)  
      ENDDO
    ENDDO
  ENDDO
! Transform grid point model state fields to spectral control vector fields where required
  IF (NS3D < CVA_DATA%NVA3D) THEN
    ALLOCATE(ZSP(NFLEVL,NSPEC2))
    IF (YQ%LGP) THEN
      DO js=1,NSPEC2
        DO jl=1,NFLEVL
          ii=ii+1
          ZSP(jl,js) = YDVAZG%initcv%data(ii) * zmulm(js) * SCALP_STRUCT%YSCALP%initcv%data(ii)
        ENDDO
      ENDDO
      CALL DIR_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YQ%MP,:))
    ENDIF
    IF (YO3%LGP) THEN
      DO js=1,NSPEC2
        DO jl=1,NFLEVL
          ii=ii+1
          ZSP(jl,js) = YDVAZG%initcv%data(ii) * zmulm(js) * SCALP_STRUCT%YSCALP%initcv%data(ii)
        ENDDO
      ENDDO
      CALL DIR_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YO3%MP,:))
    ENDIF
    DO JGHG=1,NGHG
      IF (YGHG(JGHG)%LGP) THEN
        DO js=1,NSPEC2
          DO jl=1,NFLEVL
            ii=ii+1
            ZSP(jl,js) = YDVAZG%initcv%data(ii) * zmulm(js) * SCALP_STRUCT%YSCALP%initcv%data(ii)
          ENDDO
        ENDDO
        CALL DIR_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YGHG(JGHG)%MP,:))
      ENDIF
    ENDDO
    DO JGRG=1,NGRG
      IF (YGRG(JGRG)%LGP) THEN
        DO js=1,NSPEC2
          DO jl=1,NFLEVL
            ii=ii+1
            ZSP(jl,js) = YDVAZG%initcv%data(ii) * zmulm(js) * SCALP_STRUCT%YSCALP%initcv%data(ii)
          ENDDO
        ENDDO
        CALL DIR_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YGRG(JGRG)%MP,:))
      ENDIF
    ENDDO
    DEALLOCATE(ZSP)
  ENDIF
  IF (SIZE(YDVAZG%initcv%data)/=ii) CALL ABOR1('CAININAD: initcv wrong length')
ELSE
  SPA3%SP2D(:,:)  =0.0_JPRB
  SPA3%SP3D(:,:,:)=0.0_JPRB
ENDIF

! Model error
! -----------
IF (YDVAZG%nmoderr>0) THEN
  ii=0
  il=SPCTLMODERR%nspsizel
  DO jj=1,NDIM_MODERR
    SPCTLMODERR=YDVAZG%MODERR(ii+1:ii+il)
    GPMODERR(jj)=0.0_JPRB
    CALL SPEC_SPLIT(SPCTLMODERR,SPMODERR(jj),SPGPMODERR)
    CALL GRID2SPECAD(GPMODERR(jj),SPGPMODERR)
    ii=ii+il
  ENDDO
  IF (ii/=SIZE(YDVAZG%MODERR)) CALL ABOR1('CAININAD: moderr wrong length')
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZG%ltovscv) THEN
  ii=0
  DO jf=1,CVA_DATA%NVATOVV
    DO js=1,NVATOVLEN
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
  DO jf=1,CVA_DATA%NVA1D
    DO jl=1,NFLEVL
      ii=ii+1
      SPA3%SP1D(jl,jf) = YDVAZG%lamcv(ii) * SCALP_STRUCT%YSCALP%lamcv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZG%lamcv)) &
   & CALL ABOR1('CAININAD: LAM control variable wrong length')  
ENDIF

! Obs bias parameter estimation
! -----------------------------
IF (LVARBC) THEN
  IF (NOBPARAM/=SIZE(YDVAZG%params)) &
   & CALL ABOR1('CAININAD: Parameter section of control variable wrong length')  
  ibeg = 1
  DO jg = 1, NOBGROUP
    iend = ibeg + YVARBC(jg)%NPARAM - 1
    YVARBC(jg)%APARAMS = YDVAZG%params(ibeg:iend)
    ibeg = iend + 1
  ENDDO
ENDIF

! Set imaginary coef for m=0 to zero (+ for n=0 to 0 when LAM).
CALL SPECIMZERO

!     1.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
IF (LR2D) THEN
  IF (NPSP==1) THEN
    DO jf=CVA_DATA%NVA2D+1,NS2D
      SPA3%SP2D(:,jf) = 0.0_JPRB
    ENDDO
  ENDIF
  DO jf=CVA_DATA%NVA3D+1,NS3D
    SPA3%SP3D(:,:,jf) = 0.0_JPRB
  ENDDO
  IF (LELAM) THEN
    SPA3%SP1D(:,:) = 0.0_JPRB
  ENDIF
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAININAD',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE CAININAD
