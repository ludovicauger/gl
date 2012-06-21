subroutine congrad (px,pgrad,planc1,preduc,kmaxit,&
                    &pgolubu,pgolubl,ldevecs,ldanerr,ldsolve)

!-----------------------------------------------------------------------
!   CONGRAD - Lanczos algorithm linear equation and eigenvalue solver

!   Purpose. Simultaneously minimizes the cost function and determines
!   -------- some of the eigenvalues and eigenvectors of its Hessian.

!   Interface.
!   ----------
!      CALL CONGRAD (px,pgrad,planc,preduc,kmaxit,pgolubu,pgolubl)

!      Explicit arguments: 

!      Inputs: px      -- guess at the vector which minimizes the cost.
!              pgrad   -- gradient of then cost function at initial 'px'.
!              planc1  -- Initial Lanczos vector
!              preduc  -- required reduction in gradient norm.
!              kmaxit  -- iteration stops if number of iterations
!                         exceeds this value.
!              ldevecs -- calculate eigenvectors?
!              ldanerr -- calculate analysis error?
!              ldsolve -- minimize the cost function?
!      Outputs: px     -- improved guess at the vector which minimizes
!                         the cost.
!               pgrad  -- estimate of the gradient of the cost function at final 'px'.
!               preduc -- achieved estimated reduction in gradient norm.
!               pgolubu -- upper bound for: (planc1)' (J'')^-1 planc1
!               pgolubl -- lower bound for: (planc1)' (J'')^-1 planc1
!               kmaxit  -- the number of iterations actually performed

!      Implicit input:  SCALP from YOMCVA


!      Implicit output: eigenvalues and eigenvectors are written to
!                       file CEVCGL
!   Externals.   SIM4D
!   ----------   SSTEQR/DSTEQR (LAPACK eigen-decomposition routine)
!                SPTSV/DPTSV   (LAPACK symmetric tri-diagonal solver)
!                PRECOND
!                WREVECS
!                XFORMEV
!                ABOR1

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original      94/04/19
!       M. Fisher:    95/09/20   Reorganized code
!       M. Fisher:    96/05/16   Orthogonalize every iteration
!       M. Fisher:    96/08/01   Optionally keep vectors in memory
!       E. Andersson  96/08/01   Pre-calculated SQRT(SCALP)
!       M. Fisher:    97/08/05   Change orthogonalization and f90ize
!       M. Fisher:    97/11/26   USE YOM_DISTRIBUTED_VECTORS
!       M. Fisher:    99/01/12   Generalized Cross Validation
!       Y.Tremolet:   02-08-05   Use control_vectors.
!-----------------------------------------------------------------------

#include "tsmbkind.h"
#include "hugekind.h"

USE YOMCVA   , ONLY : SCALPSQRT_DV, RSCALPSQRT_DV
USE YOMVAR   , ONLY : NPCVECS  ,EVBCGL   ,LMPCGL
USE YOMLUN   , ONLY : NULOUT
USE YOMVCGL  , ONLY : VCGLEV   ,RCGLEV
USE CONTROL_VECTORS

IMPLICIT NONE

type(control_vector), INTENT(INOUT) :: px,pgrad
type(control_vector), INTENT(IN)    :: planc1
REAL_B,               INTENT(INOUT) :: preduc,pgolubu,pgolubl
INTEGER_M,            INTENT(INOUT) :: kmaxit
logical,              INTENT(IN)    :: ldevecs, ldanerr, ldsolve

REAL_B :: zbeta(2:kmaxit+1),zdelta(kmaxit),zv(kmaxit,kmaxit),&
     &zbnds(kmaxit),zritz(kmaxit),zwork(kmaxit,3),ztheta(kmaxit),&
     &zqg0(kmaxit+1),zdummy,&
     &zsstwrk(2*(kmaxit-1))

REAL_H :: dla

type(control_vector) zx0,zgrad0,zw,zcglwk(kmaxit+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: i, idum, indic, ing, ingood,&
             &intot, iter, itheta1, j, jm

!     LOCAL REAL SCALARS
REAL_B :: zbbarj, zbhatj, zbj, zbjm1, zbndlm, zbuj,&
          &zcj, zcjm1, zdbarj, zdbarjm1, zdhatj, zdhatjm1, &
          &zdj, zdjm1, zeta, zgamuj2, zgnorm, znorm2l1, &
          &zobarj, zohatj, zouj, zreqrd, ztheta1


write (NULOUT,*) '---- Lanczos Solver ----'

if (ldanerr .and. .not.ldevecs) then
  write (NULOUT,*) 'Error: ldevecs must be set if ldanerr is set'
  call ABOR1 ('congrad: ldanerr requires ldevecs')
endif

!--- allocate distributed storage

call allocate_ctlvec(zx0)
call allocate_ctlvec(zgrad0)
call allocate_ctlvec(zw)

!--- assign IO buffers, etc.

DO i=1,kmaxit+1
  CALL allocate_ctlvec(zcglwk(i))
ENDDO

!--- 'zeta' is an upper bound on the relative error of the gradient.

zeta  = 1e-4_JPRB

zreqrd = preduc

!--- change of variable to account for scalar product and preconditioning

px%data = px%data * scalpsqrt_dv%data

if (LMPCGL) call precond(px,+2)

!--- (Note: the factor 0.5 below is because sim4d defines the cost
!---  function to be J = transpose(chi)*(chi) + 2*Jo, which makes
!---  J''b = 2I, whereas CONGRAD defines J to be half of this value,
!---- so that J''b = I.)

pgrad%data = _HALF_ * pgrad%data * scalpsqrt_dv%data
zgnorm  = SQRT( DOT_PRODUCT (pgrad,pgrad))

if (ldsolve) then
  write (NULOUT,'('' GREPMIN: Starting point. Estimated gradient norm='',E22.16,1X,Z17)') &
       & zgnorm, zgnorm
endif

if (LMPCGL) call precond(pgrad,-2)

zcglwk(1)%data = _HALF_ * planc1%data * scalpsqrt_dv%data
if (LMPCGL) call precond(zcglwk(1),-2)
znorm2l1 = DOT_PRODUCT(zcglwk(1),zcglwk(1))
zcglwk(1)%data = zcglwk(1)%data / SQRT(znorm2l1)

!--- save initial control vector and gradient

zgrad0 = pgrad
zx0    = px

zqg0(1) = DOT_PRODUCT (zcglwk(1),zgrad0)

!--- Lanczos iteration starts here

ingood = 0
iter   = 1
Lanczos_loop : DO

!--- evaluate the Hessian applied to the latest Lanczos vector

  zw%data = zx0%data + zcglwk(iter)%data

  if (LMPCGL) call precond(zw,-2)

  zw%data = zw%data * rscalpsqrt_dv%data

  idum = -999
  indic = 4
  call sim4d(indic,idum,zw,zdummy,pgrad,iter)

  pgrad%data = _HALF_ * pgrad%data * scalpsqrt_dv%data

  if (LMPCGL) call precond(pgrad,-2)

  pgrad%data = pgrad%data - zgrad0%data

!--- calculate zdelta

  zdelta(iter) = DOT_PRODUCT (zcglwk(iter),pgrad)

  if (zdelta(iter) <= _ZERO_) then
    iter = iter-1
    write (NULOUT,*) 'congrad stopping: J" not positive definite'
    EXIT Lanczos_loop
  endif

!--- Calculate the new Lanczos vector (This is the Lanczos recurrence)

  pgrad%data = pgrad%data - zdelta(iter) * zcglwk(iter)%data

  if (iter > 1) pgrad%data = pgrad%data -zbeta(iter) * zcglwk(iter-1)%data

!--- orthonormalize gradient against previous gradients

  do jm=iter,1,-1
    dla = DOT_PRODUCT(pgrad,zcglwk(jm))
    pgrad%data = pgrad%data - dla*zcglwk(jm)%data
  enddo

  zbeta(iter+1) = SQRT(DOT_PRODUCT(pgrad,pgrad))

  zcglwk(iter+1)%data = pgrad%data / zbeta(iter+1)

  zqg0(iter+1) = DOT_PRODUCT (zcglwk(iter+1),zgrad0)

!--- calculate the reduction in the gradient norm and cost

  if (ldsolve) then
    zwork(1:iter,1) =  zdelta(1:iter)
    zwork(2:iter,2) =  zbeta (2:iter+1)
    zwork(1:iter,3) = -zqg0  (1:iter)

    call ptsv

    zw%data = zgrad0%data + zbeta(iter+1)*zcglwk(iter+1)%data*zwork(iter,3)
    do j=1,iter
      zw%data = zw%data - zcglwk(j)%data*zqg0(j)
    enddo

    if (LMPCGL) call precond(zw,+2)

    preduc = SQRT(DOT_PRODUCT(zw,zw))
    write (NULOUT,'('' GREPMIN: Iteration '',I4,''. Estimated gradient norm='',E22.16,1X,Z17)') &
         & iter, preduc, preduc

    preduc = preduc/zgnorm
    write (NULOUT,*) 'Estimated reduction in norm of gradient is: ',preduc
  else
    preduc = _ONE_
  endif

!--- determine eigenvalues and eigenvectors of the tri-diagonal problem

  zritz(1:iter)     = zdelta(1:iter)
  zwork(1:iter-1,1) = zbeta(2:iter)

  if (iter /= 1) then
    call steqr
  else
    zv(1,1) = _ONE_
  endif

  write (NULOUT,*) 'congrad: ritz values are: ',zritz(1:iter)

!--- estimate error bounds

  zbndlm = zeta*zritz(iter)

  zbnds(1:iter) = abs(zbeta(iter+1)*zv(iter,1:iter))
  write (NULOUT,*) 'congrad: error bounds are: ',zbnds(1:iter)

!--- Check for exploding or negative Ritz values

  if (ANY(zritz(1:iter) < _ZERO_)) then
    write (NULOUT,*) 'congrad stopping: negative ritz value'
    iter = iter-1
    zritz(1:iter)     = zdelta(1:iter)
    zwork(1:iter-1,1) = zbeta(2:iter)

    if (iter > 1) then
      call steqr
    else
      zv(1,1) = _ONE_
    endif

    zbnds(1:iter) = abs(zbeta(iter+1)*zv(iter,1:iter))
    EXIT Lanczos_loop
  endif

  if (ingood > 0) then
    if (zritz(itheta1) > 1.01_JPRB*ztheta1) then
      write (NULOUT,*) 'congrad stopping: ritz values exploding'
      write (NULOUT,*) 'leading ritz value=',zritz(itheta1)
      write (NULOUT,*) 'leading converged eigenvalue=',ztheta1
    endif
  endif

!--- Count the converged eigenvectors

  ing = 0
  do jm=1,iter
    if (zbnds(jm) <= zbndlm) then
      ing = ing+1
      write (NULOUT,*) 'congrad: converged eigenvalue ',zritz(jm)
    endif
  enddo

!--- Deal with newly converged eigenvector and recompute eigenvectors

  ingood = ing

!--- save leading converged eigenvalue for explosion test

  if (ingood > 0) then
    do jm=iter,1,-1
      if (zbnds(jm) <= zbndlm) then
        ztheta1 = zritz(jm)
        itheta1 = jm
        exit
      endif
    enddo
  endif

  write (NULOUT,*) 'congrad: End of iteration: ',iter
  write (NULOUT,'(/)')

  if (iter >= kmaxit .or. preduc <= zreqrd) EXIT Lanczos_loop

  iter = iter+1
  if (ingood > 0) itheta1 = itheta1+1

ENDDO Lanczos_loop

!--- end of Lanczos iteration

write (NULOUT,*)'Summary of Lanczos iteration:'
write (NULOUT,*) '   Number of iterations performed: ',iter
if (ldsolve) then
  write (NULOUT,*) '   Maximum allowed number of iterations: ',kmaxit
  write (NULOUT,*) '   Required reduction in norm of gradient: ',zreqrd
  write (NULOUT,*) '   Achieved reduction in norm of gradient: ',preduc
  if (preduc > zreqrd) then
    write (NULOUT,*)&
     &'   *** Failed to achieve required reduction in gradient ***'
  endif
endif

!--- Calculate sufficiently converged eigenvectors of the
!--- preconditioned Hessian

if (ldevecs) then
  zbndlm = EVBCGL
  zbnds(1:iter) = zbnds(1:iter)/zritz(1:iter)

  call wrevecs(iter,kmaxit,zritz,zbnds,zbndlm,&
   &zv,zcglwk,ingood,ztheta)

  if (ingood == 0) then
    write (NULOUT,*) 'Warning: congrad found no eigenpairs'
  endif

  write (NULOUT,*)&
   &'number of eigenpairs converged to requested accuracy=',ingood
endif

!--- Determine bounds on the quadratic form: v'*inv(J'')*v
!--- (where v=zgrad0) using theorem 5.3 of Golub and Meurant 1994.

zbjm1  = _ONE_/zdelta(1)
zdjm1  = zdelta(1)
zcjm1  = _ONE_
zdhatjm1 = zdelta(1) - _ONE_
zdbarjm1 = zdelta(1) - ztheta1

do j=2,iter
!--- zbj is the Gauss rule lower bound:

  zbj = zbjm1 + zbeta(j)*zbeta(j)*zcjm1*zcjm1 &
   &/(zdjm1*(zdelta(j)*zdjm1-zbeta(j)*zbeta(j)))

  zdj = zdelta(j) - zbeta(j)*zbeta(j)/zdjm1
  zcj  = zcjm1*zbeta(j)/zdjm1
  zdhatj = zdelta(j) - _ONE_ - zbeta(j)*zbeta(j)/zdhatjm1
  zdbarj = zdelta(j) - ztheta1 - zbeta(j)*zbeta(j)/zdbarjm1
  zohatj = _ONE_ + zbeta(j+1)*zbeta(j+1)/zdhatj
  zobarj = ztheta1 + zbeta(j+1)*zbeta(j+1)/zdbarj

!--- zbhatj is the Gauss-Radau rule upper bound:
!--- zbbarj is the Gauss-Radau rule lower bound:

  zbhatj = zbj + zbeta(j+1)*zbeta(j+1)*zcj*zcj &
   &/(zdj*(zohatj*zdj-zbeta(j+1)*zbeta(j+1)))
  zbbarj = zbj + zbeta(j+1)*zbeta(j+1)*zcj*zcj &
   &/(zdj*(zobarj*zdj-zbeta(j+1)*zbeta(j+1)))

!--- zbuj is the Gauss-Lobatto rule upper bound:

  zouj = zdhatj*zdbarj*(ztheta1/zdhatj - _ONE_/zdbarj)/(zdbarj-zdhatj)
  zgamuj2 = zdhatj*zdbarj*(ztheta1 - _ONE_)/(zdbarj-zdhatj)

  zbuj = zbj + zgamuj2*zcj*zcj/(zdj*(zouj*zdj-zgamuj2))

  zbjm1 = zbj
  zdjm1 = zdj
  zcjm1 = zcj
  zdhatjm1 = zdhatj
  zdbarjm1 = zdbarj
enddo

pgolubl = max(zbbarj,zbj)  * znorm2l1
pgolubu = min(zbhatj,zbuj) * znorm2l1

!--- Calculate the solution vector and gradient

if (ldsolve) then
  zwork(1:iter,1) =  zdelta(1:iter)
  zwork(2:iter,2) =  zbeta (2:iter)
  zwork(1:iter,3) = -zqg0  (1:iter)

  call ptsv

  px = zx0
  pgrad%data = zgrad0%data + zbeta(iter+1)*zcglwk(iter+1)%data*zwork(iter,3)
  
  do j=1,iter
    px%data    = px%data + zcglwk(j)%data * zwork(j,3)
    pgrad%data = pgrad%data - zcglwk(j)%data*zqg0(j)
  enddo
else
  pgrad = zgrad0
  px    = zx0
endif

DO i=1,kmaxit+1
  call deallocate_ctlvec(zcglwk(i))
ENDDO

!--- Determine eigenpairs of the un-preconditioned Hessian in 'chi'
!--- space, transform to model variable space and write out.

if (ldevecs) then
  intot = NPCVECS + ingood
  if (intot > 0) call xformev(intot,ldanerr)
endif

!--- transform control variable and gradient back to space with scalar
!--- product SCAAS

if (LMPCGL) then
  call precond(px,-2)
  call precond(pgrad,+2)
endif

pgrad%data = _TWO_*pgrad%data*rscalpsqrt_dv%data
px%data    =       px   %data*rscalpsqrt_dv%data

!--- close files, etc.

call deallocate_ctlvec(zx0)
call deallocate_ctlvec(zgrad0)
call deallocate_ctlvec(zw)

if (ALLOCATED(VCGLEV)) then
  DO i=1,SIZE(VCGLEV)
    call deallocate_ctlvec(VCGLEV(i))
  ENDDO
  DEALLOCATE (VCGLEV)
endif
if (ALLOCATED(RCGLEV)) DEALLOCATE (RCGLEV)

!--- return the number of iterations actually performed

kmaxit=iter

return

CONTAINS
  subroutine steqr

  !-----------------------------------------------------------------------
  !   STEQR - Simplified interface to LAPACK routines SSTEQR/DSTEQR
  !-----------------------------------------------------------------------

  USE YOMMSC   , ONLY : N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
  INTEGER_M :: info

  if (JPRB == N_DEFAULT_REAL_KIND) then
    call SSTEQR ('I',iter,zritz,zwork,zv,kmaxit,zsstwrk,info)
  else if (JPRB == N_DOUBLE_KIND) then
    call DSTEQR ('I',iter,zritz,zwork,zv,kmaxit,zsstwrk,info)
  else
    call ABOR1 ('REAL_B is neither default real nor double precision')
  endif

  if (info /= 0) then
    write (NULOUT,*) 'Error in congrad: SSTEQR/DSTEQR returned info=',info
    call ABOR1 ('CONGRAD: SSTEQR/DSTEQR returned non-zero info')
  endif

  return
  end subroutine steqr

  subroutine ptsv

  !-----------------------------------------------------------------------
  !   PTSV - Simplified interface to LAPACK routines SPTSV/DPTSV
  !-----------------------------------------------------------------------

  USE YOMMSC   , ONLY : N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
  INTEGER_M :: info

  if (JPRB == N_DEFAULT_REAL_KIND) then
    call SPTSV (iter,1,zwork(1,1),zwork(2,2),zwork(1,3),kmaxit,info)
  else if (JPRB == N_DOUBLE_KIND) then
    call DPTSV (iter,1,zwork(1,1),zwork(2,2),zwork(1,3),kmaxit,info)
  else
    call ABOR1 ('REAL_B is neither default real nor double precision')
  endif

  if (info /= 0) then
    write (NULOUT,*) 'Error in congrad: SPTSV/DPTSV returned ',info
    call ABOR1 ('CONGRAD: SPTSV/DPTSV returned non-zero info')
  endif

  return
  end subroutine ptsv
end subroutine congrad
