SUBROUTINE SQRTQINAD(YDCV)

!     Purpose:
!     --------
!       Apply inverse of SQRT(Q) matrix to control vector.
!
!     Author.
!     -------
!       Y. Tremolet
!
!     Modifications.
!     --------------
!       Original 06-Oct-2003
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMJQ   , ONLY: ERRMODMN, ERRVCORIN
USE MODEL_ERROR, ONLY: SPMODERR, GPMODERR, NSERR, NVE3D, NVE2D, NGRBMERRCV
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS

IMPLICIT NONE
TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDCV

TYPE(SPECTRAL_FIELD) :: YLSPERR
INTEGER(KIND=JPIM) :: jf,js,jl,ii
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "spgp2spec.intfb.h"
#include "spa2cv.intfb.h"
#include "jqvcor.intfb.h"
#include "jqhcorin.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTQINAD',0,ZHOOK_HANDLE)

CALL ALLOCATE_SPEC(YLSPERR,NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)
CALL SPGP2SPEC(SPMODERR,GPMODERR,YLSPERR)

! De-normalisation of model errors (see jgnrsi)
DO jf=1,YLSPERR%ns2d
  DO js=1,YLSPERR%nspec2
    YLSPERR%SP2D(js,jf) = YLSPERR%SP2D(js,jf) * ERRMODMN%V2D(jf)
  ENDDO
ENDDO
DO jf=1,YLSPERR%ns3d
  DO js=1,YLSPERR%nspec2
    DO jl=1,YLSPERR%nflevl
      YLSPERR%SP3D(jl,js,jf) = YLSPERR%SP3D(jl,js,jf) * ERRMODMN%V3D(jl,jf)
    ENDDO
  ENDDO
ENDDO

! Multiply by horizontal correlations
CALL JQHCORIN(YLSPERR)

! Multiply by vertical correlations
CALL JQVCOR(YLSPERR, ERRVCORIN)

! Set div, vor mean value to zero.
IF (YLSPERR%nasm0(0)>0) THEN
  YLSPERR%DIV(:,YLSPERR%nasm0(0))=0.0_JPRB
  YLSPERR%VOR(:,YLSPERR%nasm0(0))=0.0_JPRB
ENDIF

ii=SIZE(YDCV%MODERR)
CALL SPA2CV(YLSPERR%SP3D,YLSPERR%SP2D,ii,YDCV%MODERR,0)
CALL DEALLOCATE_SPEC(YLSPERR)

IF (LHOOK) CALL DR_HOOK('SQRTQINAD',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTQINAD
