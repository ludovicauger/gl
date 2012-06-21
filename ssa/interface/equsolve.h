SUBROUTINE equsolve(a,x,b,n,ndim,eps,iret)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: n, ndim
REAL_B, intent(in)     :: eps
REAL_B, intent(inout)  :: a(ndim,n), b(n)
REAL_B, intent(out)    :: x(n)
INTEGER_M, intent(out) :: iret
END SUBROUTINE equsolve
