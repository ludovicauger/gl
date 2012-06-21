SUBROUTINE CTONB(KDPROB,PU,PV)

!***  *CTONB* - change to orthonormal basis

!**   Purpose.
!     --------
!            go from the initial basis to the orthonormal basis
!            (with respect to the inner product).

!**   Interface.
!     *CALL* *CTONB(KDPROB,PU,PV)* (from M1QN3A)

!        Explicit arguments :
!        --------------------
!        KDPROB : dimension of the problem
!        PU     : in initial basis
!        PV     : in final basis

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
!      none

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-09-19
!        E.Andersson : 96-08-01 - Use pre-calculated SQRT of SCALP
!        M.Hamrud    : 98-01-10 - Minimisation parallelized
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA   , ONLY : SCALPSQRT_DV
USE YOMVAR   , ONLY : LMPCGL
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDPROB



TYPE (DISTRIBUTED_VECTOR), INTENT(IN)  :: PU
TYPE (DISTRIBUTED_VECTOR), INTENT(OUT) :: PV

!     --------------------------------------------------

!*    1.  CHANGE BASIS
!         ------------

PV = SCALPSQRT_DV * PU

IF (LMPCGL) CALL PRECOND (KDPROB,PV,2)

!     --------------------------------------------------

RETURN
END SUBROUTINE CTONB


