SUBROUTINE MORTHODM ( V, AV, BV, HES1, MITER, ITS )

!**** *MORTHODM*   - Routine to orthogonalize a vector 


!     Purpose.
!     --------
!        Orthonormalize a vector v(.,its) with respect to the B 
!        inner product and then determine Av(1,its) and Bv(.,its). 
!        The B operator is the symmetric positive operator in Ax=cBx
!**   Interface.
!     ----------
!        *CALL* *MORTHO( V, AV, BV, HES1, MITER, ITS )

!        Explicit arguments :
!        --------------------
!        input  : v,av,bv,hes1,its
!        output : hes1,av,bv

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        See documentation

!     Author.
!     -------
!        Martin van Gijzen *Utrecht University*

!     Modifications.
!     --------------
!        Original : 95-10-5
!        Mike Fisher 97-10-05 : Distributed memory version
!        Y.Tremolet  02-08-08 : Use control_vectors.
!**********************************************************************

#include "tsmbkind.h"

USE CONTROL_VECTORS

IMPLICIT NONE
INTEGER_M ::          ITS, MITER
REAL_B ::             HES1(MITER,MITER)
TYPE (control_vector), DIMENSION(MITER) :: V,AV,BV

!...     BLAS:
REAL_B ::             T
INTEGER_M ::          J

!...     Orthogonalize the new basis vector:

DO J = 1, ITS-1
  T = DOT_PRODUCT(BV(J),V(ITS))
  V(ITS)%data = V(ITS)%data - T*V(J)%data
ENDDO

!...     Normalize in B-norm:
CALL OPM( V(ITS), BV(ITS) )
T = DOT_PRODUCT(BV(ITS),V(ITS))

IF ( T  <=  _ZERO_ ) THEN
  WRITE(0,*) ' DEPENDENT BASIS-VECTORS '
  CALL ABOR1(' DEPENDENT BASIS-VECTORS ')
ELSEIF ( T  <=  1.D-12 ) THEN
  WRITE(0,*) ' NEARLY DEPENDENT BASIS-VECTORS '
  T = _ONE_/SQRT( T )
  V(ITS)%data = T*V(ITS)%data
  DO J = 1, ITS-1
    T = DOT_PRODUCT(BV(J),V(ITS))
    V(ITS)%data = V(ITS)%data - T*V(J)%data
  ENDDO
  CALL OPM( V(ITS), BV(ITS) )
  T = DOT_PRODUCT(BV(ITS),V(ITS))
ENDIF
IF ( T  <=  _ZERO_ ) THEN
  WRITE(0,*) ' DEPENDENT BASIS-VECTORS '
  CALL ABOR1(' DEPENDENT BASIS-VECTORS 2')
ENDIF
T = _ONE_/SQRT( T )
V (ITS)%data = T*V (ITS)%data
BV(ITS)%data = T*BV(ITS)%data

!...     Compute Av

CALL OPK( V(ITS), AV(ITS) )

!...     Compute next row and column of projected matrix
DO J = 1, ITS
  HES1(J,ITS) = DOT_PRODUCT(V(J),AV(ITS))
ENDDO

RETURN
END SUBROUTINE MORTHODM
