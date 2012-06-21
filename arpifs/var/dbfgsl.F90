subroutine dbfgsl (n,d,m,nys,jmin,jmax,ybar,sbar,rho,size)

#include "tsmbkind.h"
#include "hugekind.h"

use CONTROL_VECTORS

IMPLICIT NONE
INTEGER_M :: n,m,nys,jmin,jmax
REAL_B :: rho(m),size
type(control_vector) :: d
type(control_vector),dimension(m) :: ybar, sbar

!----

!     compute the product H u, where
!     . H is the matrix that could be obtained from the m pairs
!       (ybar,sbar) using the inverse BFGS formula from the diagonal
!       matrix (size) * (Identity matrix),
!     . u is a vector of dimension n.

!     The vector d contains

!       u (on entry), H u (on output).

!     rho(m) is a working zone.

!     Input:

!----

! --- local variables

INTEGER_M :: i,j,jfin,jp
REAL_B :: r
REAL_H :: s

! --- return if there is no pair (y,s) in ybar and sbar

if (nys == 0) return

! --- set jfin

jfin=jmax
if (jfin < jmin) jfin=jmax+m

! --- backward sweep

do j=jfin,jmin,-1
  jp=j
  if (jp > m) jp=jp-m
  call dpseuclid (n,d,sbar(jp),s)
  rho(jp)=s
  d%data = d%data - s*ybar(jp)%data
enddo

! --  preconditioning

r=size
d%data = d%data*r

! --- forward sweep

do j=jmin,jfin
  jp=j
  if (jp > m) jp=jp-m
  call dpseuclid (n,d,ybar(jp),s)
  r=rho(jp)-s
  d%data = d%data + r*sbar(jp)%data
enddo
return
end
