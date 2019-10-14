SUBROUTINE CAININAD(YDGEOMETRY,YDFIELDS,YDML_GCONF,YDVAZG,YDVARBC,YDTCV)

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
!        M.Fisher  15-Feb-2013 CVA_DATA and SCALP_STRUCT
!        A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!        O. Marsden    August 2016 Removed use of SPA3

!     ------------------------------------------------------------------

<<<<<<< HEAD
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LR2D, LELAM
USE YOMMP0   , ONLY : MYSETW
USE YOMSP    , ONLY : SPA3
USE YOM_YGFL , ONLY : YGFL
USE YOMSATS  , ONLY : TOVSCVX, NVATOVLEN
USE YOMDIMO  , ONLY : NOBNTV
USE YOMCVA   , ONLY : CVA_DATA, SCALP_STRUCT
USE YOMVAR   , ONLY : LVARBC
USE YOMJG    , ONLY : JB_STRUCT
USE YOMTS    , ONLY : TSCVX
USE YOMALPHA , ONLY : ALPHA_CV
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE CONTROL_VECTORS
=======
USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD        , ONLY : GEOMETRY
USE FIELDS_MOD          , ONLY : FIELDS
USE PARKIND1            , ONLY : JPIM, JPRB
USE YOMHOOK             , ONLY : LHOOK, DR_HOOK
USE YOMCT0              , ONLY : LR2D, LELAM
USE YOMMP0              , ONLY : MYSETW
USE YOMDIMO             , ONLY : NOBNTV
USE YOMCVA              , ONLY : CVA_DATA, SCALP_STRUCT
USE YOMVAR              , ONLY : LVARBC
USE YOMJG               , ONLY : JB_STRUCT
USE YOMMODERR           , ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE CONTROL_VECTORS_MOD
>>>>>>> mf-CY46T1_bf.02
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD , ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE TOVSCV_MOD          , ONLY : TOVSCV
USE VARBC_CLASS         , ONLY : CLASS_VARBC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDVAZG
TYPE(CLASS_VARBC),OPTIONAL   ,INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)     ,OPTIONAL   ,INTENT(INOUT) :: YDTCV

!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZMULM(YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:,:)
INTEGER(KIND=JPIM) ::  JN, JS, JL, JF, II, IL, JJ, JGHG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "dir_transad.h"
#include "edir_transad.h"

#include "abor1.intfb.h"
#include "grid2specad.intfb.h"
#include "specimzero.intfb.h"
#include "spec_split.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAININAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, &
 & YDGFL=>YDFIELDS%YRGFL, YDSPEC=>YDFIELDS%YRSPEC, &
 & YGFL=>YDML_GCONF%YGFL,YDDIMF=>YDML_GCONF%YRDIMF)

ASSOCIATE(NGHG=>YGFL%NGHG, YGHG=>YGFL%YGHG, YO3=>YGFL%YO3, YQ=>YGFL%YQ, &
 & NPROMA=>YDDIM%NPROMA, NRESOL=>YDDIM%NRESOL, NSMAX=>YDDIM%NSMAX, &
 & NSPEC2=>YDDIM%NSPEC2, &
 & NS2D=>YDDIMF%NS2D, NS3D=>YDDIMF%NS3D, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & GFL=>YDGFL%GFL, &
 & NASM0=>YDLAP%NASM0, &
 & NBSETLEV=>YDMP%NBSETLEV, NPROCM=>YDMP%NPROCM, NPSP=>YDMP%NPSP)
!     ------------------------------------------------------------------

IF (JB_STRUCT%WJBCONF%LJBWAVELET) CALL ABOR1 ('CAININAD CANNOT BE USED WITH WAVELET JB')

!     1.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------

IF (LELAM) THEN
! LAM case - no filtering of coefficients
  ZMULM(:) = 1.0_JPRB
ELSE
  ZMULM(:) = 0.5_JPRB
  IF (MYSETW == NPROCM(0)) THEN
    DO JN=0,NSMAX
      ZMULM(NASM0(0)+2*JN  ) = 1.0_JPRB  ! Real part
      ZMULM(NASM0(0)+2*JN+1) = 0.0_JPRB  ! Imaginary part
    ENDDO
  ENDIF
ENDIF

! Initial condition
! -----------------
IF (YDVAZG%LINITCV) THEN
  II=0
  IF (NPSP==1) THEN
    DO JF=1,CVA_DATA%NVA2D
      DO JS=1,NSPEC2
        II=II+1
        YDSPEC%SP2D(JS,JF) = YDVAZG%INITCV%DATA(II) * ZMULM(JS) * SCALP_STRUCT%YSCALP%INITCV%DATA(II) !! was SPA3 
      ENDDO
    ENDDO
  ENDIF
  IF (NS3D > CVA_DATA%NVA3D) THEN
    CALL ABOR1('CAININ: UNEXPECTED INCONSITENCY NS3D > CVA_DATA%NVA3D ')
  ENDIF
  DO JF=1,NS3D
    DO JS=1,NSPEC2
      DO JL=1,NFLEVL
        II=II+1
        YDSPEC%SP3D(JL,JS,JF) = YDVAZG%INITCV%DATA(II) * ZMULM(JS) * SCALP_STRUCT%YSCALP%INITCV%DATA(II)  !! was SPA3
      ENDDO
    ENDDO
  ENDDO
! Transform grid point model state fields to spectral control vector fields where required
  IF (NS3D < CVA_DATA%NVA3D) THEN
    ALLOCATE(ZSP(NFLEVL,NSPEC2))
    IF (YQ%LGP) THEN
      DO JS=1,NSPEC2
        DO JL=1,NFLEVL
          II=II+1
          ZSP(JL,JS) = YDVAZG%INITCV%DATA(II) * ZMULM(JS) * SCALP_STRUCT%YSCALP%INITCV%DATA(II)
        ENDDO
      ENDDO
      IF(.NOT.LELAM) THEN
        CALL DIR_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YQ%MP,:))
      ELSE
        CALL EDIR_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YQ%MP,:))
      ENDIF
    ENDIF
    IF (YO3%LGP) THEN
      DO JS=1,NSPEC2
        DO JL=1,NFLEVL
          II=II+1
          ZSP(JL,JS) = YDVAZG%INITCV%DATA(II) * ZMULM(JS) * SCALP_STRUCT%YSCALP%INITCV%DATA(II)
        ENDDO
      ENDDO
      CALL DIR_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YO3%MP,:))
    ENDIF
    DO JGHG=1,NGHG
      IF (YGHG(JGHG)%LGP) THEN
        DO JS=1,NSPEC2
          DO JL=1,NFLEVL
            II=II+1
            ZSP(JL,JS) = YDVAZG%INITCV%DATA(II) * ZMULM(JS) * SCALP_STRUCT%YSCALP%INITCV%DATA(II)
          ENDDO
        ENDDO
        CALL DIR_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YGHG(JGHG)%MP,:))
      ENDIF
    ENDDO
    DEALLOCATE(ZSP)
  ENDIF
  IF (SIZE(YDVAZG%INITCV%DATA)/=II) CALL ABOR1('CAININAD: initcv wrong length')
ELSE
  YDSPEC%SP2D(:,:)  =0.0_JPRB  !! was SPA3
  YDSPEC%SP3D(:,:,:)=0.0_JPRB
ENDIF

IF (CVA_DATA%nalpha>0) THEN
  ii = 0
  IF (NPSP==1) THEN
   DO jf=1,CVA_DATA%NCA2D
      DO js=1,NSPEC2
        ii=ii+1
        ALPHA_CV%SP2D(js,jf) = YDVAZG%ALPHA(ii) * zmulm(js) *&
    &  SCALP_STRUCT%YSCALP%ALPHA(ii)
      ENDDO
    ENDDO

  ENDIF
 
ENDIF


! Model error
! -----------
IF (YDVAZG%NMODERR>0) THEN
  II=0
  IL=SPCTLMODERR%NSPSIZEL
  DO JJ=1,NDIM_MODERR
    SPCTLMODERR=YDVAZG%MODERR(II+1:II+IL)
    GPMODERR(JJ)=0.0_JPRB
    CALL SPEC_SPLIT(SPCTLMODERR,SPMODERR(JJ),SPGPMODERR)
    CALL GRID2SPECAD(YDGEOMETRY,GPMODERR(JJ),SPGPMODERR)
    II=II+IL
  ENDDO
  IF (II/=SIZE(YDVAZG%MODERR)) CALL ABOR1('CAININAD: moderr wrong length')
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZG%LTOVSCV) THEN
  IF(.NOT.PRESENT(YDTCV)) CALL ABOR1('CAININAD - YDTCV NOT PRESENT')
  II=0
  DO JF=1,CVA_DATA%NVATOVV
    DO JS=1,YDTCV%NVATOVLEN
      II=II+1
      YDTCV%TOVSCVX(JS,JF)=YDVAZG%TOVSCV(II)
    ENDDO
  ENDDO
  IF (II/=SIZE(YDVAZG%TOVSCV))&
   & CALL ABOR1('CAININAD: TOVS control variable wrong length')  
ENDIF


! MEAN WIND (LAM)
! ---------------
IF (YDVAZG%LAM1D) THEN
  II=0
  DO JF=1,CVA_DATA%NVA1D
    DO JL=1,NFLEVL
      II=II+1
      YDSPEC%SP1D(JL,JF) = YDVAZG%LAMCV(II) * SCALP_STRUCT%YSCALP%LAMCV(II)  !! was SPA3
    ENDDO
  ENDDO
  IF (II/=SIZE(YDVAZG%LAMCV))&
   & CALL ABOR1('CAININAD: LAM control variable wrong length')  
ENDIF

! Obs bias parameter estimation
! -----------------------------
IF (LVARBC) THEN
  IF(.NOT.PRESENT(YDVARBC)) CALL ABOR1('CAININAD - YDVARBC NOT PRESENT')
  CALL YDVARBC%PARAM_SET(YDVAZG%PARAMS)
ENDIF
! Set imaginary coef for m=0 to zero (+ for n=0 to 0 when LAM).
CALL SPECIMZERO(YDGEOMETRY,YDSPEC)

!     1.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
IF (LR2D) THEN
  IF (NPSP==1) THEN
    DO JF=CVA_DATA%NVA2D+1,NS2D
      YDSPEC%SP2D(:,JF) = 0.0_JPRB  !! was SPA3
    ENDDO
  ENDIF
  DO JF=CVA_DATA%NVA3D+1,NS3D
    YDSPEC%SP3D(:,:,JF) = 0.0_JPRB
  ENDDO
  IF (LELAM) THEN
    YDSPEC%SP1D(:,:) = 0.0_JPRB
  ENDIF
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CAININAD',1,ZHOOK_HANDLE)
END SUBROUTINE CAININAD
