SUBROUTINE PROSCA (KDUM,PX,PY,PSC)

!***  *PROSCA* - Scalar product for the minimization

!**   Purpose.
!     --------
!            Calculate the scalar product for the minimization

!**   Interface.
!     *CALL* *PROSCA (KDUM,Px,Py,PSC)* (from M1QN3A)

!        Explicit arguments :
!        --------------------
!        KDUM   : (input)  The dimension of the problem (not used in CTONB)
!        PX     : (input)  A vector
!        PY     : (input)  Another vector
!        PSC    : (output) <PX,PY>

!        Implicit arguments :
!        --------------------
!        SCALP  : from YOMCVA

!     Method.
!     -------
!        See documentation : The modules M1QN2,N1QN2,M1QN3,N1QN3
!                            version 1.1.b (February 1989)
!                            J.C Gilbert and C. Lemarechal

!     Externals.
!     ----------
!        CTONB

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 2001-02-27
!        Y.Tremolet   02-08-05  Use control_vectors.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE CONTROL_VECTORS

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M, INTENT(IN)            :: KDUM
TYPE(control_vector), INTENT(IN) :: PX,PY
REAL_B, INTENT(OUT)              :: PSC

TYPE(control_vector) :: PU, PV
INTEGER_M :: IDUM = -999

!     --------------------------------------------------

CALL ALLOCATE_CTLVEC(PU)
CALL ALLOCATE_CTLVEC(PV)

!*    1.  CHANGE BASIS
!         ------------

CALL CTONB (IDUM,PX,PU)
CALL CTONB (IDUM,PY,PV)

PSC = DOT_PRODUCT (PU,PV)

!     --------------------------------------------------

CALL DEALLOCATE_CTLVEC(PU)
CALL DEALLOCATE_CTLVEC(PV)

RETURN
END SUBROUTINE PROSCA
