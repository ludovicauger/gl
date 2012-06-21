SUBROUTINE CVARMERR(PMODERR)

!     Purpose.
!     --------
!       Change of variable for model error control variable
!       (from model space to control variable).
!
!     Author.
!     -------
!       Yannick Tremolet *ECMWF*
!
!     Modifications.
!     --------------
!       Original  : 30-01-03
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE MODEL_ERROR, ONLY: ERRMMN2D, ERRMMN3D
USE YOMDIM, ONLY: NFLEVL
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(spectral_field), INTENT(INOUT) :: PMODERR

INTEGER_M :: jf, js, jl
REAL_B :: zf(NFLEVL)

!     ------------------------------------------------------------------

DO jf=1,PMODERR%ns2d
  zf(1)=_ONE_/ERRMMN2D(jf)
  DO js=1,PMODERR%nspec2
    PMODERR%sp2d(js,jf) = zf(1) * PMODERR%sp2d(js,jf)
  ENDDO
ENDDO

DO jf=1,PMODERR%ns3d
  DO jl=1,PMODERR%nflevl
    zf(jl)=_ONE_/ERRMMN3D(jl,jf)
  ENDDO
  DO js=1,PMODERR%nspec2
    DO jl=1,PMODERR%nflevl
      PMODERR%sp3d(jl,js,jf) = zf(jl) * PMODERR%sp3d(jl,js,jf)
    ENDDO
  ENDDO
ENDDO

RETURN
END SUBROUTINE CVARMERR
