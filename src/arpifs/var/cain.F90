SUBROUTINE CAIN(YDGEOMETRY,YDFIELDS,YDML_GCONF,YDVAZX,YDVARBC,YDTCV)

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
!        C.Fischer     03-Apr-2002 Aladin spectral treatment added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher      17-Mar-2004 Abort if wavelet Jb
!        Y.Tremolet    18-Mar-2004 Fix 2D arrays
!        D.Dee         19-Mar-2003  Variational bias correction
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!        Y.Tremolet    27-Jul-2004 Improve model error
!        C.Soci        07-Oct-2004 set Im coef for n=0 to 0 moved in SPECIMZERO 
!        P.Burton      29-Sep-2004 LVARBC cleanup
!        L.Isaksen     05-Sep-2005 Adapt for grid point q
!        M.Fisher      15-Feb-2013 SCALP_STRUCT and CVA_DATA
!        A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!        M. Janiskova  11-Apr_2016 No transform of spectral q when LTL4DREP
!        O. Marsden    August 2016 Removed use of SPA3

!     ------------------------------------------------------------------

<<<<<<< HEAD
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LR2D, NCONF, LELAM
USE YOMSP    , ONLY : SPA3
USE YOM_YGFL , ONLY : YGFL
USE YOMSATS  , ONLY : TOVSCVX, NVATOVLEN
USE YOMDIMO  , ONLY : NOBNTV
USE YOMCVA   , ONLY : CVA_DATA, SCALP_STRUCT
USE YOMVAR   , ONLY : LVARBC
USE YOMTS    , ONLY : TSCVX
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE YOMJG    , ONLY : JB_STRUCT
USE YOMALPHA, ONLY    : ALPHA_CV 
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE VARBC_CLASS,ONLY: CLASS_VARBC
=======
USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD   , ONLY : GEOMETRY
USE FIELDS_MOD     , ONLY : FIELDS
USE PARKIND1       , ONLY : JPIM, JPRB
USE YOMHOOK        , ONLY : LHOOK, DR_HOOK
USE YOMCT0         , ONLY : LR2D, NCONF, LELAM
USE YOMDIMO        , ONLY : NOBNTV
USE YOMCVA         , ONLY : CVA_DATA, SCALP_STRUCT
USE YOMVAR         , ONLY : LVARBC
USE YOMMODERR      , ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE YOMJG          , ONLY : JB_STRUCT
USE YOETLDIAG      , ONLY : LTL4DREP
USE CONTROL_VECTORS_MOD, ONLY : CONTROL_VECTOR
USE VARBC_CLASS    , ONLY : CLASS_VARBC
USE TOVSCV_MOD     , ONLY : TOVSCV
>>>>>>> mf-CY46T1_bf.02
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
TYPE(CLASS_VARBC),OPTIONAL ,INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)     ,OPTIONAL ,INTENT(INOUT) :: YDTCV

!     ------------------------------------------------------------------
<<<<<<< HEAD
INTEGER(KIND=JPIM) :: JL, JS, JF, II, JG, IBEG, IEND, IL, JJ, JGHG
INTEGER(KIND=JPIM) :: JJS,JSCALE
=======
INTEGER(KIND=JPIM) :: JL, JS, JF, II, IL, JJ, JGHG
>>>>>>> mf-CY46T1_bf.02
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
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDGFL=>YDFIELDS%YRGFL, YDSPEC=>YDFIELDS%YRSPEC, &
 & YGFL=>YDML_GCONF%YGFL,YDDIMF=>YDML_GCONF%YRDIMF)

ASSOCIATE(NGHG=>YGFL%NGHG, YGHG=>YGFL%YGHG, YO3=>YGFL%YO3, YQ=>YGFL%YQ, &
 & NPROMA=>YDDIM%NPROMA, NRESOL=>YDDIM%NRESOL, NSMAX=>YDDIM%NSMAX, &
 & NSPEC2=>YDDIM%NSPEC2, &
 & NS2D=>YDDIMF%NS2D, NS3D=>YDDIMF%NS3D, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & GFL=>YDGFL%GFL, &
 & NBSETLEV=>YDMP%NBSETLEV, NPROCM=>YDMP%NPROCM, NPSP=>YDMP%NPSP)
!     ------------------------------------------------------------------

CALL GSTATS(1838,0)

IF (JB_STRUCT%WJBCONF%LJBWAVELET) CALL ABOR1 ('CAIN CANNOT BE USED WITH WAVELET JB')

!     2.1   ADJOINT OF CAINAD IF SCALP_STRUCT%SCALP=0.
!           -----------------------------
IF (NCONF/100 /= 1.AND.NCONF /= 801) THEN
  WHERE (SCALP_STRUCT%YSCALP%DATA==0.0_JPRB) YDVAZX%DATA=0.0_JPRB
ENDIF

! Initial condition
! -----------------
IF (YDVAZX%LINITCV) THEN
  II=0
  IF (NPSP==1) THEN
    DO JF=1,CVA_DATA%NVA2D
      DO JS=1,NSPEC2
        II=II+1
        YDSPEC%SP2D(JS,JF)=YDVAZX%INITCV%DATA(II)  !! was SPA3
      ENDDO
    ENDDO
  ENDIF
  IF (NS3D > CVA_DATA%NVA3D) THEN
    CALL ABOR1('CAIN: UNEXPECTED INCONSITENCY NS3D > CVA_DATA%NVA3D ')
  ENDIF
  DO JF=1,NS3D
    DO JS=1,NSPEC2
      DO JL=1,NFLEVL
        II=II+1
        YDSPEC%SP3D(JL,JS,JF)=YDVAZX%INITCV%DATA(II)  !! was SPA3
      ENDDO
    ENDDO
  ENDDO
! Transform spectral control vector fields to grid point model state fields where required
  IF (NS3D < CVA_DATA%NVA3D) THEN
    ALLOCATE(ZSP(NFLEVL,NSPEC2))
    IF (YQ%LGP) THEN
      DO JS=1,NSPEC2
        DO JL=1,NFLEVL
          II=II+1
          ZSP(JL,JS)=YDVAZX%INITCV%DATA(II)
        ENDDO
      ENDDO
<<<<<<< HEAD
      IF(.NOT.LELAM) THEN
        CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YQ%MP,:))
      ELSE
        CALL EINV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YQ%MP,:))
=======
      IF (.NOT. LTL4DREP) THEN
        CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YQ%MP,:))
>>>>>>> mf-CY46T1_bf.02
      ENDIF
    ENDIF
    IF (YO3%LGP) THEN
      DO JS=1,NSPEC2
        DO JL=1,NFLEVL
          II=II+1
          ZSP(JL,JS)=YDVAZX%INITCV%DATA(II)
        ENDDO
      ENDDO
      IF(.NOT.LELAM) THEN
        CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YO3%MP,:))
      ELSE 
        CALL EINV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YO3%MP,:))
      ENDIF
    ENDIF
    DO JGHG=1,NGHG
      IF (YGHG(JGHG)%LGP) THEN
        DO JS=1,NSPEC2
          DO JL=1,NFLEVL
            II=II+1
            ZSP(JL,JS)=YDVAZX%INITCV%DATA(II)
          ENDDO
        ENDDO
        IF(.NOT.LELAM) THEN
          CALL INV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
           & PGP=GFL(:,:,YGHG(JGHG)%MP,:))
        ELSE 
          CALL EINV_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
           & PGP=GFL(:,:,YGHG(JGHG)%MP,:)) 
        ENDIF
      ENDIF
    ENDDO
    DEALLOCATE(ZSP)
  ENDIF
  IF (SIZE(YDVAZX%INITCV%DATA)/=II) CALL ABOR1('CAIN: initcv wrong length')
ELSE
  YDSPEC%SP2D(:,:)  =0.0_JPRB !! was SPA3
  YDSPEC%SP3D(:,:,:)=0.0_JPRB
ENDIF

! Model error
! -----------
IF (YDVAZX%NMODERR>0) THEN
  II=0
  IL=SPCTLMODERR%NSPSIZEL
  DO JJ=1,NDIM_MODERR
    SPCTLMODERR=YDVAZX%MODERR(II+1:II+IL)
    CALL SPEC_SPLIT(SPCTLMODERR,SPMODERR(JJ),SPGPMODERR)
    CALL SPEC2GRID(YDGEOMETRY,SPGPMODERR,GPMODERR(JJ))
    II=II+IL
  ENDDO
  IF (II/=SIZE(YDVAZX%MODERR)) CALL ABOR1('CAIN: moderr wrong length')
ENDIF

! ALPHA control variable 
!--------------------------------------------------------------
IF (CVA_DATA%nalpha>0) THEN
 il = ALPHA_CV%nspsizel
 ALPHA_CV = YDVAZX%ALPHA(1:il)
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZX%LTOVSCV) THEN
  IF(.NOT.PRESENT(YDTCV)) CALL ABOR1('CAIN - YDTCV NOT PRESENT')
  II=0
  DO JF=1,CVA_DATA%NVATOVV
    DO JS=1,YDTCV%NVATOVLEN
      II=II+1
      YDTCV%TOVSCVX(JS,JF)=YDVAZX%TOVSCV(II)
    ENDDO
  ENDDO
  IF (II/=SIZE(YDVAZX%TOVSCV))&
   & CALL ABOR1('CAIN: TOVS control variable wrong length')  
ENDIF


! MEAN WIND (LAM)
! ---------------
IF (YDVAZX%LAM1D) THEN
  II=0
  DO JF=1,CVA_DATA%NVA1D
    DO JL=1,NFLEVL
      II=II+1
      YDSPEC%SP1D(JL,JF)=YDVAZX%LAMCV(II)  !! was SPA3
    ENDDO
  ENDDO
  IF (II/=SIZE(YDVAZX%LAMCV))&
   & CALL ABOR1('CAIN: LAM control variable wrong length')  
ENDIF

! Obs bias parameter estimation
! -----------------------------
IF (LVARBC) THEN 
  IF(.NOT.PRESENT(YDVARBC)) CALL ABOR1('CAIN - YDVARBC NOT PRESENT')
  CALL YDVARBC%PARAM_SET(YDVAZX%PARAMS)
ENDIF
! Set imaginary coef for m=0 to zero (+ for n=0 to 0 when LAM).
CALL SPECIMZERO(YDGEOMETRY,YDSPEC)

!     2.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
IF (LR2D) THEN
  IF (NPSP==1) THEN
    DO JF=CVA_DATA%NVA2D+1,NS2D
      YDSPEC%SP2D(:,JF)=0.0_JPRB  !! was SPA3
    ENDDO
  ENDIF
  DO JF=CVA_DATA%NVA3D+1,NS3D
    YDSPEC%SP3D(:,:,JF)=0.0_JPRB !! was SPA3
  ENDDO
  IF (LELAM) THEN
    YDSPEC%SP1D(:,:)=0.0_JPRB
  ENDIF
ENDIF

CALL GSTATS(1838,1)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CAIN',1,ZHOOK_HANDLE)
END SUBROUTINE CAIN
