!-----------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2009-06-03  Time: 14:38:32

!     Area:        Area Modellistica
!     Group:       Ensemble Prediction System
!     Author:      Fabrizio Nerozzi
!     Last Update: 3.12.2001

!     Compute average of an array

!-----------------------------------------------------------------------

FUNCTION favg(n,x)
USE glkind,           ONLY : jpim,jprb

implicit none

INTEGER(KIND=jpim), INTENT(IN)           :: n
REAL(KIND=jprb), INTENT(IN)              :: x(n)

INTEGER(KIND=jpim) :: i
REAL(KIND=jprb)    :: favg

favg=x(1)
DO i=2,n
  favg=favg+x(i)
END DO
favg=favg/REAL(MAX(1,n), jprb)
RETURN
END FUNCTION favg
