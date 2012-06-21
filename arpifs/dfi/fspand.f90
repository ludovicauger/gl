FUNCTION FSPAND(PTAUS,PRIPPLE,LDOUBLE,PTSTEP)

! Computing the minimum length/order for a Dolph-Chebyshev filter
!     PTAUS   : stop-band edge period
!     PRIPPLE : target ripple-ratio
!     LDOUBLE : .T. if the filter is applied twice
!     PTSTEP  : time-step
! (result = time-span / time-step)


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY LOGICAL SCALARS
LOGICAL LDOUBLE

!     DUMMY REAL SCALARS
REAL_B :: PRIPPLE
REAL_B :: PTAUS
REAL_B :: PTSTEP



REAL_B :: FSPAND

!     LOCAL REAL SCALARS
REAL_B :: Z, ZPI, ZRI, ZTS

!     LOCAL REAL FUNCTIONS
REAL_B :: ACOSH



ACOSH(Z)= LOG(Z+SQRT(Z*Z-1))

IF ((PRIPPLE <= _ZERO_).OR.(PTAUS <= _TWO_*PTSTEP).OR.(PTSTEP <= _ZERO_))&
  &CALL ABOR1(' FSPAND : PROBLEMS WITH ARGUMENTS !')

IF (LDOUBLE) THEN
  ZRI = _ONE_/SQRT(PRIPPLE)
ELSE
  ZRI = _ONE_/PRIPPLE
ENDIF

ZPI = _TWO_*ASIN(_ONE_)
ZTS = _ONE_/COS(ZPI*PTSTEP/PTAUS)

FSPAND = ACOSH(ZRI)/ACOSH(ZTS)

RETURN
END FUNCTION FSPAND
