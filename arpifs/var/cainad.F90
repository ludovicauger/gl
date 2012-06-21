SUBROUTINE CAINAD(PVAZG)

!     Purpose.
!     --------
!       Adjoint canonical injection.
!
!     Explicit arguments :
!     --------------------
!       PVAZG  : PART OF CONTROL VARIABLE (INPUT)
!
!     Author.
!     -------
!       Y.Tremolet (from CAINAD_SCALE_HELPER)
!
!     Modifications.
!     --------------
!        Original : 02-08-05
!     C.Fischer   03-04-02 Aladin spectral treatment added.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM  , ONLY: NSMAX, NSPEC2, NS3D, NS2D, NFLEVL, NUMP
USE YOMMP   , ONLY: NPSP
USE YOMCT0  , ONLY: LELAM
USE YOMLAP  , ONLY: MYMS, NASM0
USE YOMSP   , ONLY: SPA3, SPA2, SPA1
USE YOMTVRAD, ONLY: TOVSCVX
USE YOMDIMO , ONLY: NOBTOV
USE YOMCVA  , ONLY: NVA3SP, NVA3GP, NVA2D, NVATOVV, RSCALP_DV
USE YEMCVA  , ONLY: NVA1D
USE MODEL_ERROR, ONLY: SPMODERR
USE ESTIM_PARAM, ONLY: ESTPARAM
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(control_vector), INTENT(INOUT) :: PVAZG

INTEGER_M :: jl, jm, im, jf, js, len, ii
REAL_B :: zmulm(NSPEC2)
REAL_B, ALLOCATABLE :: ZTMP(:)

!     ------------------------------------------------------------------
CALL GSTATS(657,0)

IF (LELAM) THEN
! LAM case - no filtering of coefficients
  zmulm(:) = _ONE_
ELSE
  zmulm(:) = _TWO_
  DO jm=1,NUMP
    im=MYMS(jm)
    IF (im==0) THEN
      len=2*(NSMAX+1)
      js=NASM0(im)
      zmulm(js:js+len-1) = _ONE_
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
      PVAZG%initcv(ii) = PVAZG%initcv(ii) &
          & + SPA2(js,jf) * zmulm(js) * RSCALP_DV%initcv(ii)
    ENDDO
  ENDDO
ENDIF
! 3D fields
! ---------
DO jf=1,NVA3SP
  DO js=1,NSPEC2
    DO jl=1,NFLEVL
      ii=ii+1
      PVAZG%initcv(ii) = PVAZG%initcv(ii) &
          & + SPA3(jl,js,jf) * zmulm(js) * RSCALP_DV%initcv(ii)
    ENDDO
  ENDDO
ENDDO
IF (NVA3GP>0) CALL ABOR1('CAINAD: NVA3GP>0')
IF (ii/=SIZE(PVAZG%initcv)) &
  & CALL ABOR1('CAINAD: initial condition wrong length')

! Model error
! -----------
IF (PVAZG%lmoderr) THEN
  ALLOCATE(ZTMP(SIZE(PVAZG%moderr)))
  ZTMP(:)=SPMODERR
  PVAZG%moderr(:)=PVAZG%moderr(:)+ZTMP(:)
  DEALLOCATE(ZTMP)
ENDIF

! TOVS control variable
! ---------------------
IF (PVAZG%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      PVAZG%tovscv(ii) = PVAZG%tovscv(ii) + TOVSCVX(js,jf)
    ENDDO
  ENDDO
  IF (ii/=SIZE(PVAZG%tovscv)) &
  & CALL ABOR1('CAINAD: TOVS control variable wrong length')
ENDIF

! MEAN WIND (LAM)
! ---------------
IF (PVAZG%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO jl=1,NFLEVL
      ii=ii+1
      PVAZG%lamcv(ii) = PVAZG%lamcv(ii) + SPA1(jl,jf) * RSCALP_DV%lamcv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(PVAZG%lamcv)) &
  & CALL ABOR1('CAINAD: LAM control variable wrong length')
ENDIF

! Parameter estimation
! --------------------
DO ii=1,PVAZG%NPARA
  PVAZG%PARAMS(ii) = PVAZG%PARAMS(ii) + ESTPARAM(ii)
ENDDO
CALL GSTATS(657,1)

RETURN
END SUBROUTINE CAINAD
