SUBROUTINE SUVAPARAM

!     Purpose.
!     --------
!       Initialise estimation of parameters
!
!     Author.
!     -------
!       Yannick Tremolet
!
!     Modifications.
!     --------------
!       Original : 03-02-21
! ---------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMVAR, ONLY: LMODERR
USE YOMCVA, ONLY: NVAPARAM
USE YOMLUN, ONLY: NULOUT
USE MODEL_ERROR, ONLY: LCTLEVOL, ALPHAQ
USE ESTIM_PARAM, ONLY: ESTPARAM, EPARAMMN, MERREVOL

IMPLICIT NONE
REAL_B :: zz

! ---------------------------------------------------------------------

NVAPARAM=0
IF (LMODERR.AND.LCTLEVOL) THEN
  NVAPARAM=NVAPARAM+1
  MERREVOL=NVAPARAM
ELSE
  MERREVOL=-999
ENDIF

WRITE(NULOUT,*)'NVAPARAM=',NVAPARAM

IF (NVAPARAM>0) THEN
  ALLOCATE(ESTPARAM(NVAPARAM))
  ALLOCATE(EPARAMMN(NVAPARAM))

  IF (LMODERR.AND.LCTLEVOL) THEN
    EPARAMMN(MERREVOL)=_ONE_
    zz=_ONE_/SQRT(ALPHAQ)
    EPARAMMN(MERREVOL) = zz * EPARAMMN(MERREVOL)
  ENDIF
ENDIF

RETURN
END SUBROUTINE SUVAPARAM
