SUBROUTINE MORTHODM ( V, AV, BV, HES1, MITER, NEQ, ITS )

!**** *MORTHODM*   - Routine to orthogonalize a vector 


!     Purpose.
!     --------
!        Orthonormalize a vector v(.,its) with respect to the B 
!        inner product and then determine Av(1,its) and Bv(.,its). 
!        The B operator is the symmetric positive operator in Ax=cBx
!**   Interface.
!     ----------
!        *CALL* *MORTHO( V, AV, BV, HES1, MITER, NEQ, ITS )

!        Explicit arguments :
!        --------------------
!        input  : v,av,bv,hes1,neq,its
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

!**********************************************************************

#include "tsmbkind.h"

USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE
INTEGER_M ::          NEQ, ITS, MITER
REAL_B ::             HES1(MITER,MITER),ZWORK1(NEQ),ZWORK2(NEQ)
TYPE (distributed_vector), DIMENSION(MITER) :: V,AV,BV

!...     BLAS:
REAL_B ::             T
INTEGER_M ::          J

!...     Orthogonalize the new basis vector:

DO J = 1, ITS-1
  T = DOT_PRODUCT(BV(J),V(ITS))
  V(ITS)%local(:) = V(ITS)%local(:) - T*V(J)%local(:)
ENDDO

!...     Normalize in B-norm:
CALL OPM( NEQ, V(ITS), BV(ITS) )
T = DOT_PRODUCT(BV(ITS),V(ITS))

IF ( T  <=  _ZERO_ ) THEN
  WRITE(0,*) ' DEPENDENT BASIS-VECTORS '
  CALL ABOR1(' DEPENDENT BASIS-VECTORS ')
ELSEIF ( T  <=  1.D-12 ) THEN
  WRITE(0,*) ' NEARLY DEPENDENT BASIS-VECTORS '
  T = _ONE_/SQRT( T )
  V(ITS)%local(:) = T*V(ITS)%local(:)
  DO J = 1, ITS-1
    T = DOT_PRODUCT(BV(J),V(ITS))
    V(ITS)%local(:) = V(ITS)%local(:) - T*V(J)%local(:)
  ENDDO
  CALL OPM( NEQ, V(ITS), BV(ITS) )
  T = DOT_PRODUCT(BV(ITS),V(ITS))
ENDIF
IF ( T  <=  _ZERO_ ) THEN
  WRITE(0,*) ' DEPENDENT BASIS-VECTORS '
  CALL ABOR1(' DEPENDENT BASIS-VECTORS 2')
ENDIF
T = _ONE_/SQRT( T )
V (ITS)%local(:) = T*V (ITS)%local(:)
BV(ITS)%local(:) = T*BV(ITS)%local(:)

!...     Compute Av

ZWORK1(:) = V(ITS)
CALL OPK( NEQ, ZWORK1, ZWORK2 )
AV(ITS) = ZWORK2(:)

!...     Compute next row and column of projected matrix
DO J = 1, ITS
  HES1(J,ITS) = DOT_PRODUCT(V(J),AV(ITS))
ENDDO

RETURN

END SUBROUTINE MORTHODM
