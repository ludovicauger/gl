SUBROUTINE CAINAD_HELPER(PVAZG,KSCALE)

!     Purpose.
!     --------
!       Adjoint canonical injection.
!
!     Explicit arguments :
!     --------------------
!       PVAZG  : PART OF CONTROL VARIABLE (INPUT)
!       KSCALE : wavelet scale if wavelet Jb, zero otherwise (IN)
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
USE YOMSP   , ONLY: SPA3, SPA2
USE YEMSP   , ONLY: SPA1
USE YOMTVRAD, ONLY: TOVSCVX
USE YOMDIMO , ONLY: NOBTOV
USE YOMCVA  , ONLY: NVA3D, NVA2D, NVATOVV, RSCALP_DV
USE YEMCVA  , ONLY: NVA1D
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(control_vector), INTENT(INOUT) :: PVAZG
INTEGER_M, INTENT(IN) :: KSCALE
INTEGER_M :: jl, jm, im, jf, js, len, ii
REAL_B :: zmulm(NSPEC2)

!     ------------------------------------------------------------------

IF (KSCALE/=0) CALL ABOR1('Jb wavelet not implemented yet.')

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
  DO jf=1,NS2D 
    IF (NVA2D(jf)==1) THEN
      DO js=1,NSPEC2
        ii=ii+1
        PVAZG%data(ii)=PVAZG%data(ii)+SPA2(js,jf)*zmulm(js)*RSCALP_DV%data(ii)
      ENDDO
    ENDIF
  ENDDO
ENDIF
! 3D fields
! ---------
DO jf=1,NS3D
  IF (NVA3D(jf)==1) THEN
    DO js=1,NSPEC2
      DO jl=1,NFLEVL
        ii=ii+1
        PVAZG%data(ii) = PVAZG%data(ii) &
            & + SPA3(jl,js,jf) * zmulm(js) * RSCALP_DV%data(ii)
      ENDDO
    ENDDO
  ENDIF
ENDDO
IF (ii/=PVAZG%end_ic) CALL ABOR1('CAINAD: initial condition wrong length')

! TOVS control variable
! ---------------------
! No rscalp_dv for TOVS ??? YT
IF (PVAZG%ltovscv) THEN
  ii=PVAZG%bgn_tv-1
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      PVAZG%data(ii) = PVAZG%data(ii) + TOVSCVX(js,jf)
    ENDDO
  ENDDO
  IF (ii/=PVAZG%end_tv) CALL ABOR1('CAINAD: TOVS control variable wrong length')
ENDIF

! MEAN WIND (LAM)
! ---------------
IF (PVAZG%lam1d) THEN
  ii=PVAZG%bgn_la-1
  DO jf=1,2
    DO jl=1,NFLEVL
      IF (NVA1D(jf,jl)==1) THEN
        ii=ii+1
        PVAZG%data(ii) = PVAZG%data(ii) + SPA1(jl,jf) * RSCALP_DV%data(ii)
      ENDIF
    ENDDO
  ENDDO
  IF (ii/=PVAZG%end_la) CALL ABOR1('CAINAD: LAM control variable wrong length')
ENDIF

RETURN
END SUBROUTINE CAINAD_HELPER
