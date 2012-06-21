SUBROUTINE CAININ(YDVAZX)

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
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMDIM  , ONLY: NSPEC2, NFLEVL
USE YOMSP   , ONLY: SPA3, SPA2, SPA1
USE YOMMP   , ONLY: NPSP
USE YOMTVRAD, ONLY: TOVSCVX,NVATOVLEN
USE YOMDIMO , ONLY: NOBNTV
USE YOMCVA  , ONLY: NVA3D, NVA2D, NVA1D, NVATOVV
USE YOMVAR  , ONLY: LVARBC
USE YOMVARBC, ONLY: YVARBC, NOBGROUP, NOBPARAM
USE MODEL_ERROR, ONLY: NCOMP_MODERR, SPMODERR, GPMODERR, &
                     & NVE2D, NVE3D, NGRBMERRCV
USE YOMWAVELET, ONLY: LJBWAVELET
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE SPECTRAL_FIELDS, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), ALLOCATE_SPEC, DEALLOCATE_SPEC
USE YOMTS, ONLY: TSCVX


IMPLICIT NONE
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
INTEGER(KIND=JPIM) :: jl, js, jf, ii, jg, ibeg, iend, il, jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(SPECTRAL_FIELD) :: YLSPERR

#include "abor1.intfb.h"
#include "spgp2spec.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAININ',0,ZHOOK_HANDLE)

IF (LJBWAVELET) CALL ABOR1 ('CAININ CANNOT BE USED WITH WAVELET JB')

! Initial condition
! -----------------
IF (YDVAZX%linitcv) THEN
  ii=0
  IF (NPSP==1) THEN
    DO jf=1,NVA2D
      DO js=1,NSPEC2
        ii=ii+1
        YDVAZX%initcv(ii)=SPA2(js,jf)
      ENDDO
    ENDDO
  ENDIF
  DO jf=1,NVA3D
    DO js=1,NSPEC2
      DO jl=1,NFLEVL
        ii=ii+1
        YDVAZX%initcv(ii)=SPA3(jl,js,jf)
      ENDDO
    ENDDO
  ENDDO
  IF (SIZE(YDVAZX%initcv)/=ii) CALL ABOR1('CAININ: initcv wrong length')
ENDIF

! Model error
! -----------
IF (YDVAZX%nmoderr>0) THEN
  CALL ALLOCATE_SPEC(YLSPERR,YDVAZX%NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)
  ii=0
  il=YLSPERR%nspsizel
  DO jj=1,NCOMP_MODERR
    CALL SPGP2SPEC(SPMODERR(jj),GPMODERR(jj),YLSPERR)
    YDVAZX%MODERR(ii+1:ii+il)=YLSPERR
    ii=ii+il
  ENDDO
  CALL DEALLOCATE_SPEC(YLSPERR)
  IF (ii/=SIZE(YDVAZX%MODERR)) CALL ABOR1('CAININ: moderr wrong length')
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZX%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NVATOVLEN
      ii=ii+1
      YDVAZX%tovscv(ii)=TOVSCVX(js,jf)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZX%tovscv)) &
   & CALL ABOR1('CAININ: TOVS control variable wrong length')  
ENDIF

! TS control variable
! ---------------------
 IF (YDVAZX%ltscv) THEN
   ii=0
     DO js=1,NOBNTV
       ii=ii+1
       YDVAZX%tscv(ii)=TSCVX(js)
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
      YDVAZX%lamcv(ii)=SPA1(jl,jf)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZX%lamcv)) &
   & CALL ABOR1('CAININ: LAM control variable wrong length')  
ENDIF

! Obs bias parameter estimation
! -----------------------------
IF (LVARBC) THEN
  IF (NOBPARAM/=SIZE(YDVAZX%params)) &
   & CALL ABOR1('CAININ: Parameter section of control variable wrong length')  
  ibeg = 1
  DO jg = 1, NOBGROUP
    iend = ibeg + YVARBC(jg)%NPARAM - 1
    YDVAZX%params(ibeg:iend) = YVARBC(jg)%APARAMS
    ibeg = iend + 1
  ENDDO
ENDIF


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CAININ',1,ZHOOK_HANDLE)
END SUBROUTINE CAININ
