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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM  , ONLY: NSMAX, NSPEC2, NFLEVL, NUMP
USE YOMMP   , ONLY: NPSP
USE YOMCT0  , ONLY: LELAM
USE YOMLAP  , ONLY: MYMS, NASM0
USE YOMSP   , ONLY: SPA3, SPA2, SPA1
USE YOMTVRAD, ONLY: TOVSCVX
USE YOMDIMO , ONLY: NOBTOV
USE YOMCVA  , ONLY: NVA3SP, NVA3GP, NVA2D, NVATOVV, YRSCALP
USE YEMCVA  , ONLY: NVA1D
USE MODEL_ERROR, ONLY: SPMODERR
USE ESTIM_PARAM, ONLY: ESTPARAM
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZG 
INTEGER(KIND=JPIM) :: jl, jm, im, jf, js, I_LEN, ii
REAL(KIND=JPRB) :: zmulm(NSPEC2)
REAL(KIND=JPRB), ALLOCATABLE :: ZTMP(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAINAD',0,ZHOOK_HANDLE)
CALL GSTATS(657,0)

IF (LELAM) THEN
! LAM case - no filtering of coefficients
  zmulm(:) = 1.0_JPRB
ELSE
  zmulm(:) = 2.0_JPRB
  DO jm=1,NUMP
    im=MYMS(jm)
    IF (im==0) THEN
      I_LEN=2*(NSMAX+1)
      js=NASM0(im)
      zmulm(js:js+I_LEN-1) = 1.0_JPRB
    ENDIF
  ENDDO
ENDIF

! 2D fields
! ---------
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
! 3D fields
! ---------
DO jf=1,NVA3SP
  DO js=1,NSPEC2
    DO jl=1,NFLEVL
      ii=ii+1
      YDVAZG%initcv(ii) = YDVAZG%initcv(ii) &
       & + SPA3(jl,js,jf) * zmulm(js) * YRSCALP%initcv(ii)  
    ENDDO
  ENDDO
ENDDO
IF (NVA3GP>0) CALL ABOR1('CAINAD: NVA3GP>0')
IF (ii/=SIZE(YDVAZG%initcv)) &
 & CALL ABOR1('CAINAD: initial condition wrong length')  

! Model error
! -----------
IF (YDVAZG%lmoderr) THEN
  ALLOCATE(ZTMP(SIZE(YDVAZG%moderr)))
  ZTMP(:)=SPMODERR
  YDVAZG%moderr(:)=YDVAZG%moderr(:)+ZTMP(:)
  DEALLOCATE(ZTMP)
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZG%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      YDVAZG%tovscv(ii) = YDVAZG%tovscv(ii) + TOVSCVX(js,jf)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZG%tovscv)) &
   & CALL ABOR1('CAINAD: TOVS control variable wrong length')  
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

! Parameter estimation
! --------------------
DO ii=1,YDVAZG%NPARA
  YDVAZG%PARAMS(ii) = YDVAZG%PARAMS(ii) + ESTPARAM(ii)
ENDDO
CALL GSTATS(657,1)

IF (LHOOK) CALL DR_HOOK('CAINAD',1,ZHOOK_HANDLE)
END SUBROUTINE CAINAD
