SUBROUTINE CVARMERRIN(PMODERR)

!     Purpose.
!     --------
!       Inverse change of variable for model error control variable
!       (from control variable to model space).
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

!     ------------------------------------------------------------------

DO jf=1,PMODERR%ns2d
  DO js=1,PMODERR%nspec2
    PMODERR%sp2d(js,jf) = ERRMMN2D(jf) * PMODERR%sp2d(js,jf)
  ENDDO
ENDDO

DO jf=1,PMODERR%ns3d
  DO js=1,PMODERR%nspec2
    DO jl=1,PMODERR%nflevl
      PMODERR%sp3d(jl,js,jf) = ERRMMN3D(jl,jf) * PMODERR%sp3d(jl,js,jf)
    ENDDO
  ENDDO
ENDDO

RETURN
END SUBROUTINE CVARMERRIN
