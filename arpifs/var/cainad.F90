SUBROUTINE CAINAD(YDVAZG)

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
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMDIM  , ONLY: NSMAX, NSPEC2, NFLEVL, NUMP
USE YOMMP   , ONLY: NPSP
USE YOMCT0  , ONLY: LELAM
USE YOMLAP  , ONLY: MYMS, NASM0
USE YOMSP   , ONLY: SPA3, SPA2, SPA1
USE YOMTVRAD, ONLY: TOVSCVX,NVATOVLEN
USE YOMDIMO , ONLY: NOBNTV
USE YOMCVA  , ONLY: NVA3D, NVA2D, NVA1D, NVATOVV, YRSCALP
USE YOMVAR  , ONLY: LVARBC
USE YOMVARBC, ONLY: YVARBC, NOBGROUP, NOBPARAM
USE MODEL_ERROR, ONLY: NCOMP_MODERR, SPMODERR, GPMODERR, &
                     & NVE2D, NVE3D, NGRBMERRCV
USE YOMWAVELET, ONLY: LJBWAVELET
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE SPECTRAL_FIELDS, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), ALLOCATE_SPEC, DEALLOCATE_SPEC
USE YOMTS   , ONLY:TSCVX


IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZG 
INTEGER(KIND=JPIM) :: jl, jm, im, jf, js, ii, jg, ibeg, iend, il, jj
REAL(KIND=JPRB) :: zmulm(NSPEC2)
REAL(KIND=JPRB), ALLOCATABLE :: ZTMP(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(SPECTRAL_FIELD) :: YLSPERR

#include "abor1.intfb.h"
#include "spgp2spec.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAINAD',0,ZHOOK_HANDLE)
IF (LJBWAVELET) CALL ABOR1 ('CAINAD CANNOT BE USED WITH WAVELET JB')

IF (LELAM) THEN
! LAM case - no filtering of coefficients
  zmulm(:) = 1.0_JPRB
ELSE
  zmulm(:) = 2.0_JPRB
  DO jm=1,NUMP
    im=MYMS(jm)
    IF (im==0) THEN
      ii=2*(NSMAX+1)
      js=NASM0(im)
      zmulm(js:js+ii-1) = 1.0_JPRB
    ENDIF
  ENDDO
ENDIF

! Initial condition
! -----------------
IF (YDVAZG%linitcv) THEN
  ii=0
  IF (NPSP==1) THEN
    DO jf=1,NVA2D
      DO js=1,NSPEC2
        ii=ii+1
        YDVAZG%initcv(ii) = YDVAZG%initcv(ii) &
         & + SPA2(js,jf) * zmulm(js) * YRSCALP%initcv(ii)  
      ENDDO
    ENDDO
  ENDIF
  DO jf=1,NVA3D
    DO js=1,NSPEC2 
      DO jl=1,NFLEVL
        ii=ii+1
        YDVAZG%initcv(ii) = YDVAZG%initcv(ii) &
         & + SPA3(jl,js,jf) * zmulm(js) * YRSCALP%initcv(ii)  
      ENDDO
    ENDDO
  ENDDO
  IF (SIZE(YDVAZG%initcv)/=ii) CALL ABOR1('CAINAD: initcv wrong length')
ENDIF

! Model error
! -----------
IF (YDVAZG%nmoderr>0) THEN
  CALL ALLOCATE_SPEC(YLSPERR,YDVAZG%NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)
  ii=0
  il=YLSPERR%nspsizel
  ALLOCATE(ZTMP(il))
  DO jj=1,NCOMP_MODERR
    CALL SPGP2SPEC(SPMODERR(jj),GPMODERR(jj),YLSPERR)
    ZTMP=YLSPERR
    YDVAZG%moderr(ii+1:ii+il)=YDVAZG%moderr(ii+1:ii+il)+ZTMP(:)
    ii=ii+il
  ENDDO
  DEALLOCATE(ZTMP)
  CALL DEALLOCATE_SPEC(YLSPERR)
  IF (ii/=SIZE(YDVAZG%MODERR)) CALL ABOR1('CAINAD: moderr wrong length')
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZG%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NVATOVLEN
      ii=ii+1
      YDVAZG%tovscv(ii) = YDVAZG%tovscv(ii) + TOVSCVX(js,jf)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZG%tovscv)) &
   & CALL ABOR1('CAINAD: TOVS control variable wrong length')  
ENDIF

! TS control variable
! ---------------------
 IF (YDVAZG%ltscv) THEN
   ii=0
     DO js=1,NOBNTV
       ii=ii+1
       YDVAZG%tscv(ii) = YDVAZG%tscv(ii) + TSCVX(js)
   ENDDO
   IF (ii/=SIZE(YDVAZG%tscv)) CALL ABOR1('CAIN: TS control variable wrong length')
 ENDIF


! MEAN WIND (LAM)
! ---------------
IF (YDVAZG%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO jl=1,NFLEVL
      ii=ii+1
      YDVAZG%lamcv(ii) = YDVAZG%lamcv(ii) + SPA1(jl,jf) * YRSCALP%lamcv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZG%lamcv)) &
   & CALL ABOR1('CAINAD: LAM control variable wrong length')  
ENDIF

! Variational bias parameters
! ---------------------------
IF (LVARBC) THEN
  IF (NOBPARAM/=SIZE(YDVAZG%params)) &
   & CALL ABOR1('CAINAD: Parameter section of control variable wrong length')  
  ibeg = 1
  DO jg = 1, NOBGROUP
    iend = ibeg + YVARBC(jg)%NPARAM - 1
    YDVAZG%params(ibeg:iend) = YDVAZG%params(ibeg:iend) + YVARBC(jg)%APARAMS
    ibeg = iend + 1
  ENDDO
ENDIF


IF (LHOOK) CALL DR_HOOK('CAINAD',1,ZHOOK_HANDLE)
END SUBROUTINE CAINAD
