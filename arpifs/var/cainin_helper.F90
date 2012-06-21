SUBROUTINE CAININ_HELPER(PVAZX,KSCALE)

!     Purpose.
!     --------
!       Inverse canonical injection.
!
!     Explicit arguments :
!     --------------------
!       PVAZX  : CONTROL VARIABLE (OUTPUT)
!       KSCALE : Wavelet scale if wavelet Jb, 0 otherwise (INPUT)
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
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMMP   , ONLY: NPSP
USE YOMCT0  , ONLY: LELAM
USE YEMSP   , ONLY: SPA1
USE YOMTVRAD, ONLY: TOVSCVX
USE YOMDIMO , ONLY: NOBTOV
USE YOMCVA  , ONLY: NVA3D, NVA2D, NVATOVV
USE YEMCVA  , ONLY: NVA1D
USE CONTROL_VECTORS

IMPLICIT NONE
TYPE(control_vector), INTENT(INOUT) :: PVAZX
INTEGER_M, INTENT(IN) :: KSCALE
INTEGER_M :: jl, js, jf, ii

!     ------------------------------------------------------------------

IF (KSCALE/=0) CALL ABOR1('Jb wavelet not implemented yet.')

! 2D fields
! ---------
ii=0
IF (NPSP==1) THEN
  DO jf=1,NS2D
    IF (NVA2D(jf)==1) THEN
      DO js=1,NSPEC2
        ii=ii+1
        PVAZX%data(ii)=SPA2(js,jf)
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
        PVAZX%data(ii)=SPA3(jl,js,jf)
      ENDDO
    ENDDO
  ENDIF
ENDDO
IF (ii/=PVAZX%end_ic) CALL ABOR1('CAININ: initial condition wrong length')

! TOVS control variable
! ---------------------
IF (PVAZX%ltovscv) THEN
  ii=PVAZX%bgn_tv-1
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      PVAZX%data(ii)=TOVSCVX(js,jf)
    ENDDO
  ENDDO
  IF (ii/=PVAZX%end_tv) CALL ABOR1('CAININ: TOVS control variable wrong length')
ENDIF

! MEAN WIND (LAM)
! ---------------
IF (PVAZX%lam1d) THEN
  ii=PVAZX%bgn_la-1
  DO jf=1,2
    DO jl=1,NFLEVL
      IF (NVA1D(jf,jl)==1) THEN
        ii=ii+1
        PVAZX%data(ii)=SPA1(jl,jf)
      ENDIF
    ENDDO
  ENDDO
  IF (ii/=PVAZX%end_la) CALL ABOR1('CAININ: LAM control variable wrong length')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CAININ_HELPER
