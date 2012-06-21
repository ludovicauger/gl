SUBROUTINE CTCAB (KDUM,PU,PV)

!***  *CTCAB* change back to initial basis

!**   Purpose.
!     --------
!            go from the orthonormal basis (with respect to the inner product)
!            to the initial basis.

!**   Interface.
!     *CALL* *CTCAB(KDUM,PU,PV)* (from Q3DD2)

!        Explicit arguments :
!        --------------------
!        KDUM   : dimension of the problem (not used)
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
!        E.ANdersson : 96-08-01 - Pre-calculated SQRT(SCALP)
!        M.Hamrud    : 98-01-10 - Minimisation parallelized
!        M.Fisher    : 02-07-15 - Don't call PRECOND if LAVCGL.OR.LCONGRAD
!        Y.Tremolet  : 02-08-05 - Use control_vectors.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA   , ONLY : RSCALPSQRT_DV
USE YOMVAR   , ONLY : LMPCGL, LAVCGL, LCONGRAD
USE CONTROL_VECTORS

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M, INTENT(IN) :: KDUM

TYPE(control_vector), INTENT(IN)    :: PU
TYPE(control_vector), INTENT(INOUT) :: PV

!     --------------------------------------------------

!*    1.  CHANGE BASIS (WITH SPECIAL TREATMENT FOR SCALP=0.)
!     ------------------------------------------------------

PV=PU

IF (LMPCGL .AND. .NOT.(LAVCGL .OR. LCONGRAD)) CALL PRECOND(PV,-2)

PV%data=PV%data*RSCALPSQRT_DV%data

!     --------------------------------------------------

RETURN
END SUBROUTINE CTCAB
