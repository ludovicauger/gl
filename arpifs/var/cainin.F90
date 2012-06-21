SUBROUTINE CAININ(PVAZX)

!     Purpose.
!     --------
!       Inverse canonical injection.
!
!     Explicit arguments :
!     --------------------
!       PVAZX  : CONTROL VARIABLE (OUTPUT)
!
!     Author.
!     -------
!       Y.Tremolet (from CAININ_SCALE_HELPER)
!
!     Modifications.
!     --------------
!        Original : 02-08-05
!     C.Fischer   03-04-02 Aladin spectral treatment added.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM  , ONLY: NS3D, NS2D, NSPEC2, NFLEVL
USE YOMSP   , ONLY: SPA3, SPA2, SPA1
USE YOMMP   , ONLY: NPSP
USE YOMCT0  , ONLY: LELAM
USE YOMTVRAD, ONLY: TOVSCVX
USE YOMDIMO , ONLY: NOBTOV
USE YOMCVA  , ONLY: NVA3SP, NVA3GP, NVA2D, NVATOVV
USE YEMCVA  , ONLY: NVA1D
USE MODEL_ERROR, ONLY: SPMODERR
USE ESTIM_PARAM, ONLY: ESTPARAM
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS

IMPLICIT NONE
TYPE(control_vector), INTENT(INOUT) :: PVAZX

INTEGER_M :: jl, js, jf, ii

!     ------------------------------------------------------------------
CALL GSTATS(657,0)

! 2D fields
! ---------
ii=0
IF (NPSP==1) THEN
  DO jf=1,NVA2D
    DO js=1,NSPEC2
      ii=ii+1
      PVAZX%initcv(ii)=SPA2(js,jf)
    ENDDO
  ENDDO
ENDIF
! 3D fields
! ---------
DO jf=1,NVA3SP
  DO js=1,NSPEC2
    DO jl=1,NFLEVL
      ii=ii+1
      PVAZX%initcv(ii)=SPA3(jl,js,jf)
    ENDDO
  ENDDO
ENDDO
IF (NVA3GP>0) CALL ABOR1('CAININ: NVA3GP>0')
IF (ii/=SIZE(PVAZX%initcv)) &
  & CALL ABOR1('CAININ: initial condition wrong length')

! Model error
! -----------
IF (PVAZX%lmoderr) THEN
  PVAZX%moderr(:)=SPMODERR
ENDIF

! TOVS control variable
! ---------------------
IF (PVAZX%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      PVAZX%tovscv(ii)=TOVSCVX(js,jf)
    ENDDO
  ENDDO
  IF (ii/=SIZE(PVAZX%tovscv)) &
  & CALL ABOR1('CAININ: TOVS control variable wrong length')
ENDIF

! MEAN WIND (LAM)
! ---------------
IF (PVAZX%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO jl=1,NFLEVL
      ii=ii+1
      PVAZX%lamcv(ii)=SPA1(jl,jf)
    ENDDO
  ENDDO
  IF (ii/=SIZE(PVAZX%lamcv)) &
  & CALL ABOR1('CAININ: LAM control variable wrong length')
ENDIF

! Parameter estimation
! --------------------
DO ii=1,PVAZX%NPARA
  PVAZX%PARAMS(ii) = ESTPARAM(ii)
ENDDO
CALL GSTATS(657,1)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CAININ
