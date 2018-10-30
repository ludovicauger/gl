!omstart cluster-statistics

! Code converted using TO_F90 by Alan Miller
! Date: 2009-06-03  Time: 14:38:15

!vedi    complete-linkage-algorithm   ward-s-algorithm   cluster-representative-member   esempio

SUBROUTINE cstat(n,m,x,w,ixc,nxc,nc,var)
USE glkind,           ONLY : jpim,jprb

! Description:
!     Calculate global and internal variances

! Current Code Owner: Fabrizio Nerozzi

! History:
! Version   Date     Comment
! -------   ----     -------
! 1.00      31.07.01 Original code. F.Nerozzi

! Code Description:
!   Language:           Fortran 77.
!   Software Standards:
!   "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".

! Declarations:

! Array  arguments with intent(in):

implicit none

INTEGER(KIND=jpim), INTENT(IN)           :: n
INTEGER(KIND=jpim), INTENT(IN)           :: m
REAL(KIND=jprb), INTENT(IN)              :: x(n,m)
REAL(KIND=jprb), INTENT(IN)              :: w(m)
INTEGER(KIND=jpim), INTENT(INOUT)        :: ixc(n,n)
INTEGER(KIND=jpim), INTENT(IN)           :: nxc(n)
INTEGER(KIND=jpim), INTENT(IN)           :: nc
REAL(KIND=jprb), INTENT(OUT)             :: var(nc+1)

INTEGER(KIND=jpim) :: i,j,ic
REAL(KIND=jprb)    :: x0


!omend


!----------------------------------------------------------------------
!  [1.0] Calculate global and internal variances:
!----------------------------------------------------------------------

! compute global variance of the ensemble
var(nc+1)=0.0_jprb
DO j=1,m
  x0=x(1,j)
  DO i=2,n
    x0=x0+x(i,j)
  END DO
  x0=x0/REAL(MAX(1,n), jprb)
  DO i=1,n
    var(nc+1)=var(nc+1)+w(j)*(x(i,j)-x0)**2
  END DO
END DO

! compute internal variance of clusters
DO ic=1,nc
  var(ic)=0.0_jprb
  DO j=1,m
    x0=x(ixc(1,ic),j)
    DO i=2,nxc(ic)
      x0=x0+x(ixc(i,ic),j)
    END DO
    x0=x0/REAL(MAX(1,nxc(ic)), jprb)
    DO i=1,nxc(ic)
      var(ic)=var(ic)+w(j)*(x(ixc(i,ic),j)-x0)**2
    END DO
  END DO
END DO

RETURN
END SUBROUTINE cstat
