SUBROUTINE SQRTQINAD(YDGEOMETRY,YDSPERR)

!     Purpose:
!     --------
!        Apply adjoint of inverse of SQRT(Q) matrix to model error
!        control variable.
!        This subroutine is going from physical space to control space.

!     Author.
!     -------
!        Y. Tremolet

!     Modifications.
!     --------------
!        Original 06-Oct-2003
!        Y.Tremolet    23-Jul-2004 Change interface
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMJQ   , ONLY: LJQHCOR, LJQVCOR, ERRMODMN, ERRVCORIN
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPERR

INTEGER(KIND=JPIM) :: JF,JS,JL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "jqvcor.intfb.h"
#include "jqhcorin.intfb.h"
#include "spec_imzero.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTQINAD',0,ZHOOK_HANDLE)

! De-normalisation of model errors (see jgnrsi)
DO JF=1,YDSPERR%NS2D
  DO JS=1,YDSPERR%NSPEC2
    YDSPERR%SP2D(JS,JF) = YDSPERR%SP2D(JS,JF) * ERRMODMN%V2D(JF)
  ENDDO
ENDDO

DO JF=1,YDSPERR%NS3D
  DO JS=1,YDSPERR%NSPEC2
    DO JL=1,YDSPERR%NFLEVL
      YDSPERR%SP3D(JL,JS,JF) = YDSPERR%SP3D(JL,JS,JF) * ERRMODMN%V3D(JL,JF)
    ENDDO
  ENDDO
ENDDO

! Multiply by horizontal correlations
IF (LJQHCOR) CALL JQHCORIN(YDSPERR)

! Multiply by vertical correlations
IF (LJQVCOR) CALL JQVCOR(YDGEOMETRY,YDSPERR, ERRVCORIN)

! Restrict vertical extent of model error
DO JF=1,YDSPERR%NS2D
  DO JS=1,YDSPERR%NSPEC2
    YDSPERR%SP2D(JS,JF) = ERRMODMN%VSURF * YDSPERR%SP2D(JS,JF)
  ENDDO
ENDDO

DO JF=1,YDSPERR%NS3D
  DO JS=1,YDSPERR%NSPEC2
    DO JL=1,YDSPERR%NFLEVL
      YDSPERR%SP3D(JL,JS,JF) = ERRMODMN%VALPHA(JL) * YDSPERR%SP3D(JL,JS,JF)
    ENDDO
  ENDDO
ENDDO

CALL SPEC_IMZERO(YDSPERR)

IF (LHOOK) CALL DR_HOOK('SQRTQINAD',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTQINAD
