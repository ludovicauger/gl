SUBROUTINE PRSPL2(KN,PA,PB,PS)

!**** *PRSPL2*

!     PURPOSE.
!     --------

!       External of the minimisation routine *M1GC2* : calculates the scalar
!     product.

!**   INTERFACE.
!     ----------

!     *CALL* *PRSPL2(KN,PA,PB,PS)*

!         *KN*     - Size of the vectors (input)
!         *PA*     - Vector 1 (input)
!         *PB*     - Vector 2 (input)
!         *PS*     - Value of the scalar product

!     METHOD.
!     -------

!       Sums the spectral coefficients (when n is not 0, multiplication by 2).

!     EXTERNALS.
!     ----------

!           NONE.

!     AUTHOR.
!     -------

!         Y. BOUTELOUP and M. DEQUE   1 FEB 91.
!         Modified by P. Le Moigne: 98-01-22, scalar product in LAM case.
!         Modified by P. Le Moigne: 98-09-29, minimization parallelized.


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX
USE YOMCT0   , ONLY : LELAM
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KN

TYPE(control_vector), INTENT(IN) :: PA,PB
REAL_B,INTENT(OUT) :: PS
REAL_B :: ZPA(KN),ZPB(KN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJI, JI

!     ------------------------------------------------------------------

!*    1. PROCESSING.
!        -----------

IF (.NOT.LELAM) THEN
  PS = _ZERO_
  CALL ALLGATHER_CTLVEC(PA, ZPA)
  CALL ALLGATHER_CTLVEC(PB, ZPB)
  DO JI=1,KN
    PS = PS + _TWO_*ZPA(JI)*ZPB(JI)
  ENDDO
  DO JI=0,NSMAX
    IJI=1+JI*(JI+1)
    PS=PS-ZPA(IJI)*ZPB(IJI)
  ENDDO
ELSE
  PS=DOT_PRODUCT(PA,PB)
ENDIF

RETURN
END SUBROUTINE PRSPL2
