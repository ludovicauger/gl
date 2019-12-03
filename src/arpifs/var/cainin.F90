SUBROUTINE CAININ(YDGEOMETRY,YDFIELDS,YDML_GCONF,YDVAZX,YDVARBC,YDTCV)

!     Purpose.
!     --------
!       Inverse canonical injection.

!     Explicit arguments :
!     --------------------
!       YDVAZX  : CONTROL VARIABLE (OUTPUT)

!     Author.
!     -------
!       Y.Tremolet (from CAININ_SCALE_HELPER)

!     Modifications.
!     --------------
!        Original : 02-08-05
!     C.Fischer   03-04-02 Aladin spectral treatment added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher 17-Mar-2004 Abort if wavelet Jb
!        Y.Tremolet    18-Mar-2004 Fix 2D arrays
!        D.Dee    19-Mar-2003  Variational bias correction
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!        Y.Tremolet    27-Jul-2004 Improve model error
!        P.Burton :  29-09-04 LVARBC cleanup
!        L.Isaksen     05-Sep-2005 Adapt for grid point q
!        M.Fisher      15-Feb-2013 CVA_DATA
!        A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!        O. Marsden    August 2016 Removed use of SPA3, replaced YDGFL argument by YDFIELDS

!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMDIMO            , ONLY : NOBNTV
USE YOMCVA             , ONLY : CVA_DATA
USE YOMVAR             , ONLY : LVARBC
USE YOMMODERR          , ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE YOMALPHA           , ONLY : ALPHA_CV
USE YOMJG              , ONLY : JB_STRUCT
USE YOMCT0             , ONLY : LELAM
USE CONTROL_VECTORS_MOD    , ONLY : CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD
USE VARBC_CLASS        , ONLY : CLASS_VARBC
USE TOVSCV_MOD         , ONLY : TOVSCV

IMPLICIT NONE
TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
TYPE(CLASS_VARBC),OPTIONAL   ,INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)     ,OPTIONAL   ,INTENT(IN)    :: YDTCV


INTEGER(KIND=JPIM) :: JL, JS, JF, II, IL, JJ, JGHG
REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "dir_trans.h"
#include "edir_trans.h"

#include "abor1.intfb.h"
#include "grid2spec.intfb.h"
#include "spec_concat.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAININ',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDGFL=>YDFIELDS%YRGFL, YDSPEC=>YDFIELDS%YRSPEC, &
 & YGFL=>YDML_GCONF%YGFL,YDDIMF=>YDML_GCONF%YRDIMF)

ASSOCIATE(NGHG=>YGFL%NGHG, YGHG=>YGFL%YGHG, YO3=>YGFL%YO3, YQ=>YGFL%YQ, &
 & NPROMA=>YDDIM%NPROMA, NRESOL=>YDDIM%NRESOL, NSPEC2=>YDDIM%NSPEC2, &
 & NS3D=>YDDIMF%NS3D, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & GFL=>YDGFL%GFL, &
 & NBSETLEV=>YDMP%NBSETLEV, NPSP=>YDMP%NPSP)
IF (JB_STRUCT%WJBCONF%LJBWAVELET) CALL ABOR1 ('CAININ CANNOT BE USED WITH WAVELET JB')

! Initial condition
! -----------------
IF (YDVAZX%LINITCV) THEN
  II=0
  IF (NPSP==1) THEN
    DO JF=1,CVA_DATA%NVA2D
      DO JS=1,NSPEC2
        II=II+1
        YDVAZX%INITCV%DATA(II)=YDSPEC%SP2D(JS,JF)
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
        YDVAZX%INITCV%DATA(II)=YDSPEC%SP3D(JL,JS,JF)
      ENDDO
    ENDDO
  ENDDO
! Transform grid point model state fields to spectral control vector fields where required
  IF (NS3D < CVA_DATA%NVA3D) THEN
    ALLOCATE(ZSP(NFLEVL,NSPEC2))
    IF (YQ%LGP) THEN
      IF (.NOT.LELAM) then
        CALL DIR_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YQ%MP,:))
      ELSE                                                                                                      
        CALL EDIR_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YQ%MP,:)) 
      ENDIF
      DO JS=1,NSPEC2
        DO JL=1,NFLEVL
          II=II+1
          YDVAZX%INITCV%DATA(II)=ZSP(JL,JS)
        ENDDO
      ENDDO
    ENDIF
    IF (YO3%LGP) THEN
      CALL DIR_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YO3%MP,:))
      DO JS=1,NSPEC2
        DO JL=1,NFLEVL
          II=II+1
          YDVAZX%INITCV%DATA(II)=ZSP(JL,JS)
        ENDDO
      ENDDO
    ENDIF
    DO JGHG=1,NGHG
      IF (YGHG(JGHG)%LGP) THEN
        CALL DIR_TRANS(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YGHG(JGHG)%MP,:))
        DO JS=1,NSPEC2
          DO JL=1,NFLEVL
            II=II+1
            YDVAZX%INITCV%DATA(II)=ZSP(JL,JS)
          ENDDO
        ENDDO
      ENDIF
    ENDDO
    DEALLOCATE(ZSP)
  ENDIF
  IF (SIZE(YDVAZX%INITCV%DATA)/=II) CALL ABOR1('CAININ: initcv wrong length')
ENDIF

! Model error
! -----------
IF (YDVAZX%NMODERR>0) THEN
  II=0
  IL=SPCTLMODERR%NSPSIZEL
  DO JJ=1,NDIM_MODERR
    CALL GRID2SPEC(YDGEOMETRY,GPMODERR(JJ),SPGPMODERR)
    CALL SPEC_CONCAT(SPMODERR(JJ),SPGPMODERR,SPCTLMODERR)
    YDVAZX%MODERR(II+1:II+IL)=SPCTLMODERR
    II=II+IL
  ENDDO
  IF (II/=SIZE(YDVAZX%MODERR)) CALL ABOR1('CAININ: moderr wrong length')
ENDIF

IF (CVA_DATA%nalpha>0) THEN
  il = ALPHA_CV%nspsizel
  YDVAZX%ALPHA(1:il)=ALPHA_CV 
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZX%LTOVSCV) THEN
  IF(.NOT.PRESENT(YDTCV)) CALL ABOR1('CAININ - YDTCV NOT PRESENT')
  II=0
  DO JF=1,CVA_DATA%NVATOVV
    DO JS=1,YDTCV%NVATOVLEN
      II=II+1
      YDVAZX%TOVSCV(II)=YDTCV%TOVSCVX(JS,JF)
    ENDDO
  ENDDO
  IF (II/=SIZE(YDVAZX%TOVSCV))&
   & CALL ABOR1('CAININ: TOVS control variable wrong length')  
ENDIF


! MEAN WIND (LAM)
! ---------------
IF (YDVAZX%LAM1D) THEN
  II=0
  DO JF=1,CVA_DATA%NVA1D
    DO JL=1,NFLEVL
      II=II+1
      YDVAZX%LAMCV(II)=YDSPEC%SP1D(JL,JF)
    ENDDO
  ENDDO
  IF (II/=SIZE(YDVAZX%LAMCV))&
   & CALL ABOR1('CAININ: LAM control variable wrong length')  
ENDIF

! Obs bias parameter estimation
! -----------------------------
IF (LVARBC) THEN
  IF(.NOT.PRESENT(YDVARBC)) CALL ABOR1('CAININ - YDVARBC NOT PRESENT')
  CALL YDVARBC%PARAM_GET(YDVAZX%PARAMS)
ENDIF
!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CAININ',1,ZHOOK_HANDLE)
END SUBROUTINE CAININ
