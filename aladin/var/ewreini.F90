SUBROUTINE EWREINI(SIMUL,PX,PG,PDX)

#ifdef DOC
!********  EWREINI

!       Purpose
!       -------
!       Write perturbed inital file

!       Explicit arguments
!       ------------------
!       PX   - state variable
!       PG   - precomputed gradient
!       PDX  - initial perturbation

!       Externals - SIM4D,  STEPO
!       ---------

!       Author
!       ------
!          Cornel Soci *INMH-Romania*

!       Modifications
!       -------------
!          Original : 98-09-30
!          Modified 02-03-13 by C. Fischer: merge ecain* into cain*
!          C. Fischer 03-04-07: implement control_vector type
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMCAIN  , ONLY : CAIN
USE YOMCT3   , ONLY : NSTEP
USE YOMVAR   , ONLY : LTWGRA, LGRASCAL
USE CONTROL_VECTORS

!      IMPLICIT NONE

!       Interface

IMPLICIT NONE
EXTERNAL SIMUL
REAL_B, INTENT(IN) :: PDX
TYPE(control_vector), INTENT(IN) :: PX,PG

!        Main local variables
TYPE(control_vector) :: ZX
TYPE(control_vector) :: ZG

!        1. Initialization

CALL ALLOCATE_CTLVEC(ZX)
CALL ALLOCATE_CTLVEC(ZG)

!        2. Compute f at the new point X=Xini-alpha.Grad(J)

ZG%data(:)=-PG%data(:)
ZX%data(:)=PX%data(:)+PDX*ZG%data(:)

!        3. Write perturbed initial file

LTWGRA=.FALSE.
LGRASCAL=.FALSE.
NSTEP=0

CALL CAIN(ZX)
CALL STEPO('A00000000')

!        4. Deallocate

CALL DEALLOCATE_CTLVEC(ZX)
CALL DEALLOCATE_CTLVEC(ZG)

RETURN
END SUBROUTINE EWREINI
