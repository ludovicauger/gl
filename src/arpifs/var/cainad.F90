SUBROUTINE CAINAD(YDGEOMETRY,YDGFL,YDVAZG,YDVARBC)

!     Purpose.
!     --------
!       Adjoint canonical injection.

!     Explicit arguments :
!     --------------------
!       YDVAZG  : PART OF CONTROL VARIABLE (INPUT)

!     Author.
!     -------
!       Y.Tremolet (from CAINAD_SCALE_HELPER)

!     Modifications.
!     --------------
!        Original : 02-08-05
!     C.Fischer   03-04-02 Aladin spectral treatment added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher 17-03-2004 Abort if wavelet Jb
!        Y.Tremolet    18-Mar-2004 Fix 2D arrays
!        D.Dee    19-Mar-2003  Variational bias correction
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!        Y.Tremolet    27-Jul-2004 Improve model error
!        P.Burton :  29-09-04 LVARBC cleanup
!        L.Isaksen     05-Sep-2005 Adapt for grid point q
!        M.Fisher   15-Feb-2013 CVA_DATA and SCALP_STRUCT
!        A. Geer    27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMMP0   , ONLY : MYSETW
USE YOMCT0   , ONLY : LELAM
USE YOMSP    , ONLY : SPA3
USE YOM_YGFL , ONLY : YGFL
USE YOMSATS  , ONLY : TOVSCVX, NVATOVLEN
USE YOMDIMO  , ONLY : NOBNTV
USE YOMCVA   , ONLY : CVA_DATA, SCALP_STRUCT
USE YOMVAR   , ONLY : LVARBC
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE YOMJG    , ONLY : JB_STRUCT
USE YOMTS    , ONLY : TSCVX
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD
USE VARBC_CLASS,ONLY: CLASS_VARBC

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZG
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

INTEGER(KIND=JPIM) :: JL, JF, JS, II, JG, IBEG, IEND, IL, JJ, JN
INTEGER(KIND=JPIM) :: JGHG
REAL(KIND=JPRB) :: ZMULM(YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB), ALLOCATABLE :: ZTMP(:), ZSP(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "inv_transad.h"
#include "einv_transad.h"

#include "abor1.intfb.h"
#include "spec2gridad.intfb.h"
#include "spec_concat.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAINAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP)
ASSOCIATE(NGHG=>YGFL%NGHG, YGHG=>YGFL%YGHG, YO3=>YGFL%YO3, YQ=>YGFL%YQ, &
 & NPROMA=>YDDIM%NPROMA, NRESOL=>YDDIM%NRESOL, NSMAX=>YDDIM%NSMAX, &
 & NSPEC2=>YDDIM%NSPEC2, &
 & NS3D=>YRDIMF%NS3D, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & GFL=>YDGFL%GFL, &
 & NASM0=>YDLAP%NASM0, &
 & NBSETLEV=>YDMP%NBSETLEV, NPROCM=>YDMP%NPROCM, NPSP=>YDMP%NPSP)
IF (JB_STRUCT%WJBCONF%LJBWAVELET) CALL ABOR1 ('CAINAD CANNOT BE USED WITH WAVELET JB')
IF (LELAM) THEN
! LAM case - no filtering of coefficients
  ZMULM(:) = 1.0_JPRB
ELSE
  ZMULM(:) = 2.0_JPRB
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
        YDVAZG%INITCV%DATA(II) = YDVAZG%INITCV%DATA(II)&
         & + SPA3%SP2D(JS,JF) * ZMULM(JS) * SCALP_STRUCT%YRSCALP%INITCV%DATA(II)  
      ENDDO
    ENDDO
  ENDIF
  IF (NS3D > CVA_DATA%NVA3D) THEN
    CALL ABOR1('CAINAD: UNEXPECTED INCONSITENCY NS3D > CVA_DATA%NVA3D ')
  ENDIF
  DO JF=1,NS3D
    DO JS=1,NSPEC2 
      DO JL=1,NFLEVL
        II=II+1
        YDVAZG%INITCV%DATA(II) = YDVAZG%INITCV%DATA(II)&
         & + SPA3%SP3D(JL,JS,JF) * ZMULM(JS) * SCALP_STRUCT%YRSCALP%INITCV%DATA(II)  
      ENDDO
    ENDDO
  ENDDO
! Transform spectral control vector fields to grid point model state fields where required
  IF (NS3D < CVA_DATA%NVA3D) THEN
    ALLOCATE(ZSP(NFLEVL,NSPEC2))
    ZSP(:,:)=0.0_JPRB
    IF (YQ%LGP) THEN
      IF(.NOT.LELAM) THEN
        CALL INV_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YQ%MP,:))
      ELSE                                                                                                      
        CALL EINV_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YQ%MP,:))
      ENDIF
      DO JS=1,NSPEC2
        DO JL=1,NFLEVL
          II=II+1
          YDVAZG%INITCV%DATA(II) = YDVAZG%INITCV%DATA(II)&
           & + ZSP(JL,JS) * ZMULM(JS) * SCALP_STRUCT%YRSCALP%INITCV%DATA(II)
        ENDDO
      ENDDO
    ENDIF
    IF (YO3%LGP) THEN
      ZSP(:,:)=0.0_JPRB
#ifdef HYBRID_MERGE
      IF(.NOT.LELAM) THEN
        CALL INV_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YO3%MP,:))
      ELSE                                                                                                      
        CALL EINV_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YO3%MP,:))
      ENDIF
#else
      CALL INV_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
       & PGP=GFL(:,:,YO3%MP,:))
#endif
      DO JS=1,NSPEC2
        DO JL=1,NFLEVL
          II=II+1
          YDVAZG%INITCV%DATA(II) = YDVAZG%INITCV%DATA(II)&
           & + ZSP(JL,JS) * ZMULM(JS) * SCALP_STRUCT%YRSCALP%INITCV%DATA(II)
        ENDDO
      ENDDO
    ENDIF
    DO JGHG=1,NGHG
      IF (YGHG(JGHG)%LGP) THEN
#ifdef HYBRID_MERGE
      IF(.NOT.LELAM) THEN
        CALL INV_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YGHG(JGHG)%MP,:))
      ELSE                                                                                                      
        CALL EINV_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YGHG(JGHG)%MP,:))
      ENDIF
#else
        CALL INV_TRANSAD(PSPSCALAR=ZSP,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YGHG(JGHG)%MP,:))
#endif
        DO JS=1,NSPEC2
          DO JL=1,NFLEVL
            II=II+1
            YDVAZG%INITCV%DATA(II) = YDVAZG%INITCV%DATA(II)&
             & + ZSP(JL,JS) * ZMULM(JS) * SCALP_STRUCT%YRSCALP%INITCV%DATA(II)
          ENDDO
        ENDDO
      ENDIF
    ENDDO
    DEALLOCATE(ZSP)
  ENDIF
  IF (SIZE(YDVAZG%INITCV%DATA)/=II) CALL ABOR1('CAINAD: initcv wrong length')
ENDIF

! Model error
! -----------
IF (YDVAZG%NMODERR>0) THEN
  II=0
  IL=SPCTLMODERR%NSPSIZEL
  ALLOCATE(ZTMP(IL))
  DO JJ=1,NDIM_MODERR
    SPGPMODERR=0.0_JPRB
    CALL SPEC2GRIDAD(YDGEOMETRY,SPGPMODERR,GPMODERR(JJ))
    CALL SPEC_CONCAT(SPMODERR(JJ),SPGPMODERR,SPCTLMODERR)
    ZTMP=SPCTLMODERR
    YDVAZG%MODERR(II+1:II+IL)=YDVAZG%MODERR(II+1:II+IL)+ZTMP(1:IL)
    II=II+IL
  ENDDO
  DEALLOCATE(ZTMP)
  IF (II/=SIZE(YDVAZG%MODERR)) CALL ABOR1('CAINAD: moderr wrong length')
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZG%LTOVSCV) THEN
  II=0
  DO JF=1,CVA_DATA%NVATOVV
    DO JS=1,NVATOVLEN
      II=II+1
      YDVAZG%TOVSCV(II) = YDVAZG%TOVSCV(II) + TOVSCVX(JS,JF)
    ENDDO
  ENDDO
  IF (II/=SIZE(YDVAZG%TOVSCV))&
   & CALL ABOR1('CAINAD: TOVS control variable wrong length')  
ENDIF

! TS control variable
! ---------------------
 IF (YDVAZG%LTSCV) THEN
   II=0
     DO JS=1,NOBNTV
       II=II+1
       YDVAZG%TSCV(II) = YDVAZG%TSCV(II) + TSCVX(JS)
   ENDDO
   IF (II/=SIZE(YDVAZG%TSCV)) CALL ABOR1('CAIN: TS control variable wrong length')
 ENDIF


! MEAN WIND (LAM)
! ---------------
IF (YDVAZG%LAM1D) THEN
  II=0
  DO JF=1,CVA_DATA%NVA1D
    DO JL=1,NFLEVL
      II=II+1
      YDVAZG%LAMCV(II) = YDVAZG%LAMCV(II) + SPA3%SP1D(JL,JF) * SCALP_STRUCT%YRSCALP%LAMCV(II)
    ENDDO
  ENDDO
  IF (II/=SIZE(YDVAZG%LAMCV))&
   & CALL ABOR1('CAINAD: LAM control variable wrong length')  
ENDIF

! Variational bias parameters
! ---------------------------
IF (LVARBC) CALL YDVARBC%PARAM_GET(.FALSE.,YDVAZG%PARAMS,LDADSUM=.TRUE.)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CAINAD',1,ZHOOK_HANDLE)
END SUBROUTINE CAINAD
