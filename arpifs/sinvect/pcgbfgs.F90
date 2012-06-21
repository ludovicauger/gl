subroutine pcgbfgs (px,prhs,keq,kmaxiter,pgreduc,psy,kpdim,knp,kip)

!-----------------------------------------------------------------------

!  *PCGBFGS* - Solves OPM(px)=prhs

!  Purpose
!  -------
!      To solve OPM(px)=prhs using preconditioned conjugate gradients.
!      Preconditioning is done using the BFGS method.

!  Interface
!  ---------
!      CALL pcgbfgs (px,prhs,keq,kmaxiter,pgreduc,
!    +               psy,kpdim,knp,kip)

!  Explicit Arguments
!   ------------------
!            px      = first guess at solution
!            prhs    = right hand sides
!            keq     = dimension of the problem
!            kmaxiter = maximum number of iterations to be performed
!            pgreduc = required reduction in residual norm
!            psy     = array to hold BFGS pairs
!            kpdim   = maximum nuber of BFGS pairs
!            knp      = number of BFGS pairs
!                     (set to 0 first call, leave untouched thereafter)
!            kip      = index of last BFGS pair
!                     (set to 0 first call, leave untouched thereafter)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        Generalized conjugate gradients with variable preconditioner.
!        (Algorithm 5(a) on page 549 of "Iteratve Solution Methods",
!         Axelsson (1994) Cambridge University Press.)

!     Externals.
!     ----------
!          YOM_DISTRIBUTED_VECTORS
!          OPM
!          BFGS
!          ABOR1

!     Reference.
!     ----------
!     See documentation

!     Author.
!     -------
!        Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-11-14

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


REAL_B,    INTENT(in)    :: pgreduc
INTEGER_M, INTENT(in)    :: kmaxiter,kpdim,keq
INTEGER_M, INTENT(inout) :: knp,kip

TYPE (distributed_vector),DIMENSION(kpdim,2),INTENT(inout) :: psy
TYPE (distributed_vector), INTENT(inout) :: px
TYPE (distributed_vector), INTENT(in)    :: prhs

INTEGER_M :: j,iter
REAL_B    :: zrok,zdot,zalpha,zps,zbeta
REAL_B    :: zgamma(0:kmaxiter)

TYPE (distributed_vector) zr,zw
TYPE (distributed_vector), DIMENSION(0:kmaxiter) :: zd,zg

call ALLOCATE_VECTOR (zd(0),keq)
call ALLOCATE_VECTOR (zg(0),keq)
call ALLOCATE_VECTOR (zr,keq)
call ALLOCATE_VECTOR (zw,keq)

if (DOT_PRODUCT (px,px)  /=  _ZERO_) then
  call opm (keq,px,zr)
  zr%local(:) = zr%local(:) - prhs%local(:)
else
  zr%local(:) = -prhs%local(:)
endif

zrok = DOT_PRODUCT(zr,zr)
write (NULOUT,*) 'pcgbfgs: initial residual=',zrok
zrok = pgreduc*pgreduc*zrok

zd(0)%local(:) = -zr%local(:)

iter=1
iter_loop: DO
  call opm(keq,zd(iter-1),zg(iter-1))
  zgamma(iter-1) = DOT_PRODUCT(zd(iter-1),zg(iter-1))

  zalpha = -DOT_PRODUCT(zr,zd(iter-1))/zgamma(iter-1)

  knp = min(kpdim,knp+1)
  kip = 1+mod(kip,kpdim)
  psy(kip,1)%local(:) = px%local(:)
  psy(kip,2)%local(:) = zr%local(:)

  px%local(:) = px%local(:) + zalpha*zd(iter-1)%local(:)
  zr%local(:) = zr%local(:) + zalpha*zg(iter-1)%local(:)

  zdot = DOT_PRODUCT(zr,zr)
  write (NULOUT,*) 'pcgbfgs: iteration ',iter,' residual=',zdot

  psy(kip,1)%local(:) = px%local(:) - psy(kip,1)%local(:)
  psy(kip,2)%local(:) = zr%local(:) - psy(kip,2)%local(:)
  zps = DOT_PRODUCT(psy(kip,1),psy(kip,2))
  if (zps <= _ZERO_) then
    write (NULOUT,*) 'pcgbfgs error: zps=',zps
    call ABOR1('pcgbfgs: negative zps')
  endif
  zps = _ONE_/SQRT(zps)
  psy(kip,1)%local(:) = zps*psy(kip,1)%local(:)
  psy(kip,2)%local(:) = zps*psy(kip,2)%local(:)

  if (iter >= kmaxiter .or. DOT_PRODUCT(zr,zr)  <=  zrok) EXIT

  call bfgs (zr,zw,psy,kpdim,knp,kip)

  call ALLOCATE_VECTOR (zd(iter),keq)
  call ALLOCATE_VECTOR (zg(iter),keq)

  zd(iter)%local(:) = -zw%local(:)

  do j=0,iter-1
    zbeta = DOT_PRODUCT(zw,zg(j))/zgamma(j)
    zd(iter)%local(:) = zd(iter)%local(:) + zbeta*zd(j)%local(:)
  enddo

  iter = iter+1
ENDDO iter_loop

do j=iter-1,0,-1
  call DEALLOCATE_VECTOR (zg(j))
  call DEALLOCATE_VECTOR (zd(j))
enddo
call DEALLOCATE_VECTOR (zw)
call DEALLOCATE_VECTOR (zr)

RETURN
END SUBROUTINE pcgbfgs
