SUBROUTINE PROSCA (KDPROB,PX,PY,PSC)

!***  *PROSCA* - Scalar product for the minimization

!**   Purpose.
!     --------
!            Calculate the scalar product for the minimization

!**   Interface.
!     *CALL* *PROSCA (KDPROB,Px,Py,PSC)* (from M1QN3A)

!        Explicit arguments :
!        --------------------
!        KDPROB : (input)  The dimension of the problem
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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOM_DISTRIBUTED_VECTORS

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M, INTENT(IN)                 :: KDPROB
TYPE (DISTRIBUTED_VECTOR), INTENT(IN) :: PX,PY
REAL_B, INTENT(OUT)                   :: PSC

TYPE (DISTRIBUTED_VECTOR) :: PU, PV

!     --------------------------------------------------

CALL ALLOCATE_VECTOR (PU,PX%global_length)
CALL ALLOCATE_VECTOR (PV,PY%global_length)

!*    1.  CHANGE BASIS
!         ------------

CALL CTONB (KDPROB,PX,PU)
CALL CTONB (KDPROB,PY,PV)

PSC = DOT_PRODUCT (PU,PV)

!     --------------------------------------------------

CALL DEALLOCATE_VECTOR (PU)
CALL DEALLOCATE_VECTOR (PV)

RETURN
END SUBROUTINE PROSCA
