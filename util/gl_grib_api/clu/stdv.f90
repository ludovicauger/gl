!-----------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2009-06-03  Time: 14:38:59

!     Area:        Area Modellistica
!     Group:       Ensemble Prediction System
!     Author:      Fabrizio Nerozzi
!     Last Update: 3.12.2001

!     Standardize variable

!-----------------------------------------------------------------------

SUBROUTINE stdv(n,x,z)
USE glkind,           ONLY : jpim,jprb

implicit none

INTEGER(KIND=jpim), INTENT(IN)           :: n
REAL(KIND=jprb), INTENT(INOUT)           :: x(n)
REAL(KIND=jprb), INTENT(OUT)             :: z(n)

INTEGER(KIND=jpim) :: i
REAL(KIND=jprb)    :: xstd, xavg
REAL(KIND=jprb),external :: fstd, favg

xstd=fstd(n,x)
IF(xstd > 0.0_jprb)THEN
  xavg=favg(n,x)
  DO i=1,n
    z(i)=(x(i)-xavg)/xstd
  END DO
ELSE
  DO i=1,n
    z(i)=0.0_jprb
  END DO
END IF
RETURN
END SUBROUTINE stdv
