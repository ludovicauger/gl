subroutine pcgbfgs (px,prhs,kmaxiter,pgreduc,psy,kpdim,knp,kip)

!-----------------------------------------------------------------------

!  *PCGBFGS* - Solves OPM(px)=prhs

!  Purpose
!  -------
!      To solve OPM(px)=prhs using preconditioned conjugate gradients.
!      Preconditioning is done using the BFGS method.

!  Interface
!  ---------
!      CALL pcgbfgs (px,prhs,kmaxiter,pgreduc,
!    +               psy,kpdim,knp,kip)

!  Explicit Arguments
!   ------------------
!            px      = first guess at solution
!            prhs    = right hand sides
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
!        Y.Tremolet   02-08-08  Use control_vectors.
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE CONTROL_VECTORS

IMPLICIT NONE

REAL_B,    INTENT(in)    :: pgreduc
INTEGER_M, INTENT(in)    :: kmaxiter,kpdim
INTEGER_M, INTENT(inout) :: knp,kip

TYPE(control_vector),DIMENSION(kpdim,2),INTENT(inout) :: psy
TYPE(control_vector), INTENT(inout) :: px
TYPE(control_vector), INTENT(in)    :: prhs

TYPE(control_vector) zr,zw
TYPE(control_vector), DIMENSION(0:kmaxiter) :: zd,zg

INTEGER_M :: j,iter
REAL_B    :: zrok,zdot,zalpha,zps,zbeta
REAL_B    :: zgamma(0:kmaxiter)

call ALLOCATE_CTLVEC(zd(0))
call ALLOCATE_CTLVEC(zg(0))
call ALLOCATE_CTLVEC(zr)
call ALLOCATE_CTLVEC(zw)

if (DOT_PRODUCT (px,px)  /=  _ZERO_) then
  call opm (px,zr)
  zr%data = zr%data - prhs%data
else
  zr%data = -prhs%data
endif

zrok = DOT_PRODUCT(zr,zr)
write (NULOUT,*) 'pcgbfgs: initial residual=',zrok
zrok = pgreduc*pgreduc*zrok

zd(0)%data = -zr%data

iter=1
iter_loop: DO
  call opm(zd(iter-1),zg(iter-1))
  zgamma(iter-1) = DOT_PRODUCT(zd(iter-1),zg(iter-1))

  zalpha = -DOT_PRODUCT(zr,zd(iter-1))/zgamma(iter-1)

  knp = min(kpdim,knp+1)
  kip = 1+mod(kip,kpdim)
  psy(kip,1) = px
  psy(kip,2) = zr

  px%data = px%data + zalpha*zd(iter-1)%data
  zr%data = zr%data + zalpha*zg(iter-1)%data

  zdot = DOT_PRODUCT(zr,zr)
  write (NULOUT,*) 'pcgbfgs: iteration ',iter,' residual=',zdot

  psy(kip,1)%data = px%data - psy(kip,1)%data
  psy(kip,2)%data = zr%data - psy(kip,2)%data
  zps = DOT_PRODUCT(psy(kip,1),psy(kip,2))
  if (zps <= _ZERO_) then
    write (NULOUT,*) 'pcgbfgs error: zps=',zps
    call ABOR1('pcgbfgs: negative zps')
  endif
  zps = _ONE_/SQRT(zps)
  psy(kip,1)%data = zps*psy(kip,1)%data
  psy(kip,2)%data = zps*psy(kip,2)%data

  if (iter >= kmaxiter .or. DOT_PRODUCT(zr,zr)  <=  zrok) EXIT

  call bfgs (zr,zw,psy,kpdim,knp,kip)

  call ALLOCATE_CTLVEC(zd(iter))
  call ALLOCATE_CTLVEC(zg(iter))

  zd(iter)%data = -zw%data

  do j=0,iter-1
    zbeta = DOT_PRODUCT(zw,zg(j))/zgamma(j)
    zd(iter)%data = zd(iter)%data + zbeta*zd(j)%data
  enddo

  iter = iter+1
ENDDO iter_loop

do j=iter-1,0,-1
  call DEALLOCATE_CTLVEC(zg(j))
  call DEALLOCATE_CTLVEC(zd(j))
enddo
call DEALLOCATE_CTLVEC(zw)
call DEALLOCATE_CTLVEC(zr)

RETURN
END SUBROUTINE pcgbfgs
