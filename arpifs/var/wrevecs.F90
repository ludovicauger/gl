subroutine wrevecs (knits,kmaxit,pevals,pbnds,pblim,pmineval,&
                   &pv,plancv,kngood,ptheta)

!-----------------------------------------------------------------------
!   WREVECS - Called from CONGRAD. Computes and saves eigenvectors.

!   Purpose.
!   --------

!   Interface.
!   ----------
!      CALL WREVECS (knits,kmaxit,pevals,pbnds,pblim,pmineval,pv,plancv,&
!                   &kngood,ptheta)

!      Explicit arguments: 

!      Inputs: knits   -- Number of Lanczos vectors.
!              kmaxit  -- First dimension of 'pv'.
!              pevals  -- Approximate eigenvalues (Ritz values).
!              pbnds   -- Error bounds on eigenvectors.
!              pblim   -- Error bound below which eigenvector is 'good'.
!              pmineval-- Lower bound for acceptable eigenvalues
!              pv      -- Eigenvector matrix of tridiagonal problem.
!              plancv  -- Lanczos vectors
!      Outputs: kngood -- Number of eigenvectors writen.
!               ptheta -- Eigenvalues .

!      Implicit output: eigenvalues and eigenvectors are saved in YOMVCGL
!   Externals.   
!   ----------

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original 20/5/94
!       M. Fisher 01-01-96 : Optionally save vectors in memory
!       M. Fisher 26-11-96 : USE YOM_DISTRIBUTED_VECTORS
!       M. Fisher 31-03-99 : Removed the last vestiges of the MIO package
!       Y.Tremolet 02-08-06: Use control_vectors.
!-----------------------------------------------------------------------

#include "tsmbkind.h"
#include "hugekind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMVCGL  , ONLY : VCGLEV   ,RCGLEV   ,NVCGLEV
USE CONTROL_VECTORS

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: kmaxit
INTEGER_M :: kngood
INTEGER_M :: knits

!     DUMMY REAL SCALARS
REAL_B :: pblim, pmineval

type(control_vector) :: plancv(kmaxit+1)

REAL_B :: pv(kmaxit+1,knits),pevals(knits),pbnds(knits),ptheta(kmaxit)

REAL_H :: dla

!     LOCAL INTEGER SCALARS
INTEGER_M :: i, ij, jk, jm


!--- Count and collect converged eigenvalues

kngood = 0
do jk=knits,1,-1
  if (pbnds(jk) <= pblim .AND. pevals(jk) > pmineval) then
    kngood=kngood+1
    ptheta(kngood) = pevals(jk)
  endif
ENDDO

write (NULOUT,'(/)')
write (NULOUT,*)'Calculating eigenvectors for the following eigenvalues:'
write (NULOUT,*) ptheta(1:kngood)
write (NULOUT,'(/)')

if (ALLOCATED(RCGLEV)) DEALLOCATE(RCGLEV)
ALLOCATE (RCGLEV(kngood))
WRITE(NULOUT,9990) 'RCGLEV   ',SIZE(RCGLEV),SHAPE(RCGLEV)

RCGLEV(:) = ptheta(1:kngood)

NVCGLEV = kngood

if (ALLOCATED(VCGLEV)) THEN
  DO i=1,SIZE(VCGLEV)
    CALL deallocate_ctlvec(VCGLEV(i))
  ENDDO
  DEALLOCATE(VCGLEV)
endif

ALLOCATE (VCGLEV(kngood))
DO i=1,kngood
  CALL allocate_ctlvec(VCGLEV(i))
ENDDO

!--- Calculate converged eigenvectors

ij=0
do jm=knits,1,-1

  if (pbnds(jm) <= pblim .AND. pevals(jm) > pmineval) then
    ij = ij+1
    call gstats(1817,0)
    VCGLEV(ij) = _ZERO_
    do jk=1,knits
      VCGLEV(ij)%data = VCGLEV(ij)%data + plancv(jk)%data * pv(jk,jm)
    enddo
    call gstats(1817,1)

    do jk=1,ij-1
      dla=DOT_PRODUCT (VCGLEV(jk),VCGLEV(ij))
      call gstats(1817,0)
      VCGLEV(ij)%data = VCGLEV(ij)%data - dla*VCGLEV(jk)%data
      call gstats(1817,1)
    enddo

    dla=DOT_PRODUCT (VCGLEV(ij),VCGLEV(ij))
    call gstats(1817,0)
    VCGLEV(ij)%data = VCGLEV(ij)%data / sqrt(dla)
    call gstats(1817,1)
  endif
ENDDO

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
return
end
