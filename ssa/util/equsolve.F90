SUBROUTINE equsolve(a,x,b,n,ndim,eps,iret)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: n, ndim
REAL_B, intent(in)     :: eps
REAL_B, intent(inout)  :: a(ndim,n), b(n)
REAL_B, intent(out)    :: x(n)
INTEGER_M, intent(out) :: iret
! === END OF INTERFACE BLOCK ===
REAL_B :: w(n), dinv(n), tmp
INTEGER_M :: i,j,k

iret = 0
if (n <= 0) return

do k=1,n-1
  if (a(k,k) <= eps) then
    iret = -k
    return
  endif
  tmp = 1/a(k,k)
  do j=k+1,n
    w(j) = a(j,k) * tmp
  enddo
  dinv(k) = tmp

  do j=k+1,n
    tmp = w(j)
    do i=j,n
      a(i,j) = a(i,j) - tmp * a(i,k)
    enddo
  enddo

  tmp = b(k)
  do j=k+1,n
    b(j) = b(j) - w(j) * tmp
  enddo
enddo

if (a(n,n) <= eps) then
  iret = -n
  return
endif
dinv(n) = 1/a(n,n)

do k=n,1,-1
  tmp = b(k)
  do j=k+1,n
    tmp = tmp - a(j,k)*x(j)
  enddo
  x(k) = tmp * dinv(k)
enddo

END SUBROUTINE equsolve



