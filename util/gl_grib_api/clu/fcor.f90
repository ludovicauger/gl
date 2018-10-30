!-----------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2009-06-03  Time: 14:38:35

!     Area:        Area Modellistica
!     Group:       Ensemble Prediction System
!     Author:      Fabrizio Nerozzi
!     Last Update: 3.12.2001

!     Compute Correlation Coefficient

!-----------------------------------------------------------------------

FUNCTION fcor(n,x,y)
USE glkind,           ONLY : jpim,jprb

implicit none

INTEGER(KIND=jpim), INTENT(IN)           :: n
REAL(KIND=jprb), INTENT(INOUT)           :: x(n)
REAL(KIND=jprb), INTENT(INOUT)           :: y(n)

INTEGER(KIND=jpim) :: i
REAL(KIND=jprb)    :: fcor, xstd, ystd, xavg, yavg
REAL(KIND=jprb),external :: favg, fstd


fcor=0.0_jprb
xstd=fstd(n,x)
IF(xstd > 0.0_jprb)THEN
  ystd=fstd(n,y)
  IF(ystd > 0.0_jprb)THEN
    xavg=favg(n,x)
    yavg=favg(n,y)
    fcor=(x(1)-xavg)*(y(1)-yavg)
    DO i=2,n
      fcor=fcor+(x(i)-xavg)*(y(i)-yavg)
    END DO
    fcor=fcor/(xstd*ystd)/REAL(MAX(1,n-1), jprb)
  END IF
END IF
RETURN
END FUNCTION fcor
