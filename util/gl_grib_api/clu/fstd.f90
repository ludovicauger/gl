!-----------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2009-06-03  Time: 14:38:39

!     Area:        Area Modellistica
!     Group:       Ensemble Prediction System
!     Author:      Fabrizio Nerozzi
!     Last Update: 3.12.2001

!     Compute standard deviation of an array

!-----------------------------------------------------------------------

FUNCTION fstd(n,x)
USE glkind,           ONLY : jpim,jprb
IMPLICIT NONE

INTEGER(KIND=jpim), INTENT(IN)           :: n
REAL(KIND=jprb), INTENT(INOUT)           :: x(n)
REAL(KIND=jprb)    :: fstd

INTEGER(KIND=jpim) :: i
REAL(KIND=jprb)    :: xavg
REAL(KIND=jprb),external :: favg

xavg=favg(n,x)
fstd=(x(1)-xavg)**2
DO i=2,n
  fstd=fstd+(x(i)-xavg)**2
END DO
fstd=SQRT(fstd/REAL(MAX(1,n-1), jprb))
RETURN
END FUNCTION fstd
