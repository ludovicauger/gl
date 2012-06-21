subroutine congrad (kdprob,px,pgrad,preduc,kmaxit)

!-----------------------------------------------------------------------
!   CONGRAD - Combined conjugate gradient solver and Lanczos algorithm.

!   Purpose. Simultaneously minimizes the cost function and determines
!   -------- some of the eigenvalues and eigenvectors of its Hessian.

!   Interface.
!   ----------
!      CALL CONGRAD (kdprob,px,pgrad,preduc,kmaxit)

!      Explicit arguments: 

!      Inputs: kdprob  -- dimension of the problem.
!              px      -- guess at the vector which minimizes the cost.
!              pgrad   -- gradient of cost function at initial 'px'.
!              preduc  -- required reduction in gradient norm.
!              kmaxit  -- iteration stops if number of iterations
!                         exceeds this value.
!      Outputs: px     -- improved guess at the vector which minimizes
!                         the cost.
!               pgrad  -- gradient of cost function at final 'px'.
!               preduc -- achieved reduction in gradient norm.

!      Implicit input:  SCALP from YOMCVA


!      Implicit output: eigenvalues and eigenvectors are written to
!                       file CEVCGL
!   Externals.   SIM4D
!   ----------   F08JEF (NAG name for LAPACK routine SSTEQR)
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

!-----------------------------------------------------------------------


#include "tsmbkind.h"
#include "hugekind.h"

USE YOMCVA   , ONLY : SCALPSQRT_DV
USE YOMIOS   , ONLY : NWKCGL   ,NEVCGL   ,NPCCGL   ,NBLCGL   ,NNBCGL
USE YOMVAR   , ONLY : NPCVECS  ,EVBCGL   ,LMPCGL   ,LIOPCCGL ,&
            &LIOWKCGL ,LIOEVCGL
USE YOMLUN   , ONLY : NULOUT
USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,VCGLWK   ,VCGLEV   ,RCGLEV
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: kdprob
INTEGER_M :: kmaxit

!     DUMMY REAL SCALARS
REAL_B :: preduc



type (distributed_vector)  px,pgrad
REAL_B :: zbeta(kmaxit+1),zdelta(kmaxit),zv(kmaxit,kmaxit),&
     &zbnds(kmaxit),zritz(kmaxit),zwork(kmaxit),ztheta(kmaxit),&
     &zq(NBLCGL,NNBCGL),zy(NBLCGL,NNBCGL),zsstwrk(2*(kmaxit-1))
REAL_H :: dla,dlb

type (distributed_vector) zg,zd,zx0,zgrad0,zw

!     LOCAL INTEGER SCALARS
INTEGER_M :: i, ibuf, iend, indic, info, ing, ingood,&
             &intot, iqbuf, istart, iter, itheta1, jm

!     LOCAL REAL SCALARS
REAL_B :: zalpha, zbndlm, zck, zckp1, zdummy, zeta,&
          &zgamma, zgnorm, zreqrd, ztemp, ztheta1


write (NULOUT,*) 'Conjugate Gradient / Lanczos Solver'

!--- allocate distributed storage

call allocate_vector (zg    ,kdprob)
call allocate_vector (zd    ,kdprob)
call allocate_vector (zx0   ,kdprob)
call allocate_vector (zgrad0,kdprob)
call allocate_vector (zw   ,kdprob)

istart = pgrad%local_start
iend   = pgrad%local_end


!--- assign IO buffers, etc.

ALLOCATE (VCGLWK(kmaxit+1))
DO i=1,kmaxit+1
  CALL ALLOCATE_VECTOR (VCGLWK(i),kdprob)
ENDDO


!--- 'zeta' is an upper bound on the relative error of the gradient.

zeta  = 1e-4_JPRB

zreqrd = preduc

!--- change of variable to account for scalar product and preconditioning

px%local(:) = px%local(:) * scalpsqrt_dv%local(:)

if (LMPCGL) call precond (kdprob,px,+2)

!--- (Note: the factor 0.5 below is because sim4d defines the cost
!---  function to be J = transpose(chi)*(chi) + 2*Jo, which makes
!---  J''b = 2I, whereas CONGRAD defines J to be half of this value,
!---- so that J''b = I.)

pgrad%local(:) = _HALF_ * pgrad%local(:) * scalpsqrt_dv%local(:)

if (LMPCGL) call precond (kdprob,pgrad,-2)

!--- save initial control vector and gradient

zgrad0%local(:) = pgrad%local(:)
zx0%local(:)    = px%local(:)

!--- initial steepest descent and search directions

zg%local(:) = -pgrad%local(:)
zd%local(:) = -pgrad%local(:)

!--- initial gradient norm and normalisation for first Lanczos vector

zgnorm = SQRT( DOT_PRODUCT (pgrad,pgrad))
zck    = _ONE_/zgnorm

!--- save first Lanczos vector

iqbuf = 1

VCGLWK(1)%local(:) = zck * zg%local(:)

!--- conjugate-gradient iteration starts here

ingood = 0
iter   = 1
zalpha = zck
2100 continue

!--- evaluate the Hessian applied to zd

dla = SQRT(DOT_PRODUCT(zd,zd))
zw%local(:) = zx0%local(:) + zd%local(:)/dla

if (LMPCGL) call precond (kdprob,zw,-2)

WHERE (scalpsqrt_dv%local(:) /= _ZERO_)
  zw%local(:) = zw%local(:)/scalpsqrt_dv%local(:)
ELSEWHERE
  zw%local(:) = _ZERO_
ENDWHERE

indic = 4
call sim4d (indic,kdprob,zw,zdummy,pgrad,iter)
pgrad%local(:)= _HALF_ * pgrad%local(:) * scalpsqrt_dv%local(:)

if (LMPCGL) call precond (kdprob,pgrad,-2)

pgrad%local(:) = dla*(pgrad%local(:) - zgrad0%local(:))

!--- calculate zalpha (optimal step length) and zgamma

dlb =  DOT_PRODUCT (zd,pgrad)

if (iter /= 1) then
  ztemp = zgamma/zalpha
else
  ztemp = _ZERO_
endif

zalpha = _ONE_/(dlb*zck*zck)
zdelta(iter) = ztemp + _ONE_/zalpha
write (NULOUT,*) 'congrad: optimal step = ',zalpha

!--- if the step length is not positive then terminate

if (zalpha <= _ZERO_) then
  iter = iter-1
  write (NULOUT,*) 'congrad stopping: non-positive step size'
  goto 2200
endif

!--- update px and the gradient

px%local(:)    =  px%local(:) + zalpha*zd%local(:)
pgrad%local(:) = -zg%local(:) + zalpha*pgrad%local(:)

!--- orthogonalize gradient against previous gradients or against
!--- converged eigenvectors (the former is more efficient if the
!--- vectors are in memory, the latter if they are on an IO device)

do jm=iter,1,-1
  dla = DOT_PRODUCT(pgrad,VCGLWK(jm))
  pgrad%local(:) = pgrad%local(:) - dla*VCGLWK(jm)%local(:)
enddo

!--- calculate reduction on gradient norm

preduc = SQRT( DOT_PRODUCT(pgrad,pgrad))/zgnorm

!--- calculate zgamma, etc. for the next iteration

dla = DOT_PRODUCT (pgrad,pgrad)
dlb = DOT_PRODUCT (zg,zg)

zgamma = dla/dlb
zckp1 = _ONE_/sqrt(dla)
zbeta(iter+1) = -zck/(zckp1*zalpha)

!--- choose new direction

zd%local(:) =  zgamma*zd%local(:) -pgrad%local(:)
zg%local(:) = -pgrad%local(:)

!--- determine eigenvalues and eigenvectors of the tri-diagonal problem

zritz(1:iter) = zdelta(1:iter)
zwork(1:iter) = zbeta(2:iter+1)

if (iter /= 1) then
  call F08JEF ('I',iter,zritz,zwork,zv,kmaxit,zsstwrk,info)
else
  zv(1,1) = _ONE_
endif

if (info /= 0) then
  write (NULOUT,*) 'Error in congrad: F08JEF returned info=',info
  call ABOR1 ('CONGRAD: F08JEF returned non-zero info')
endif

write (NULOUT,*) 'congrad: ritz values are: ',zritz(1:iter)

!--- estimate error bounds

zbndlm = zeta*zritz(iter)

zbnds(1:iter) = abs(zbeta(iter+1)*zv(iter,1:iter))
write (NULOUT,*) 'congrad: error bounds are: ',zbnds(1:iter)

!--- Check for exploding Ritz values

if (ingood > 0) then
  if (zritz(itheta1) > 1.01_JPRB*ztheta1) then
    iter = iter-1
    write (NULOUT,*) 'congrad stopping: ritz values exploding'
    GOTO 2200
  endif
endif

!--- Count the converged eigenvectors

ing = 0
do jm=1,iter
  if (zbnds(jm) <= zbndlm) ing = ing+1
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

!--- Calculate the new Lanczos vector

ibuf = 1


!--- Save the Lanczos vector

VCGLWK(iter+1)%local(:) = zckp1 * zg%local(:)

!--- another iteration?

write (NULOUT,*) 'congrad: End of iteration: ',iter
write (NULOUT,*) 'Reduction in norm of gradient is: ',preduc
write (NULOUT,'(/)')

if (iter < kmaxit .and. preduc > zreqrd) then
  iter = iter+1
  zck   = zckp1
  goto 2100
endif

2200 CONTINUE

!--- end of conjugate gradient / Lanczos iteration

write (NULOUT,*)'Summary of conjugate gradient / Lanczos iteration:'
write (NULOUT,*) '   Number of iterations performed: ',iter
write (NULOUT,*) '   Maximum allowed number of iterations: ',kmaxit
write (NULOUT,*) '   Required reduction in norm of gradient: ',zreqrd
write (NULOUT,*) '   Achieved reduction in norm of gradient: ',preduc
if (preduc > zreqrd) then
  write (NULOUT,*)&
   &'   *** Failed to achieve required reduction in gradient ***'
endif

!--- Calculate sufficiently converged eigenvectors of the
!--- preconditioned Hessian

zbndlm = EVBCGL
zbnds(1:iter) = zbnds(1:iter)/zritz(1:iter)

call wrevecs (kdprob,iter,kmaxit,zritz,zbnds,zbndlm,zv,zy,zq,ingood,ztheta)

if (ingood == 0) then
  write (NULOUT,*) 'Error: congrad failed to find any eigenpairs'
  call ABOR1 ('CONGRAD: failed to find any eigenpairs')
endif

write (NULOUT,*)&
  &'number of eigenpairs converged to requested accuracy=',ingood

!--- Determine eigenpairs of the un-preconditioned Hessian in 'chi'
!--- space, transform to model variable space and write out.

intot = NPCVECS + ingood

if (intot > 0) call xformev (kdprob,intot,zy,zq)

!--- transform control variable and gradient back to space with scalar
!--- product SCAAS

if (LMPCGL) then
  call precond (kdprob,px,-2)
  call precond (kdprob,pgrad,+2)
endif


WHERE (scalpsqrt_dv%local(:) /= _ZERO_)
  pgrad%local(:) = pgrad%local(:)*_TWO_/scalpsqrt_dv%local(:)
  px%local(:)    = px%local(:)      /scalpsqrt_dv%local(:)
ELSEWHERE
  pgrad%local(:) = _ZERO_
  px%local(:)    = _ZERO_
ENDWHERE


!--- close files, etc.

call deallocate_vector (zg)
call deallocate_vector (zd)
call deallocate_vector (zx0)
call deallocate_vector (zgrad0)
call deallocate_vector (zw)

DO i=1,SIZE(VCGLWK)
  call DEALLOCATE_VECTOR (VCGLWK(i))
ENDDO
DEALLOCATE (VCGLWK)

if (LMPCGL) then
  DO i=1,SIZE(VCGLPC)
    call DEALLOCATE_VECTOR (VCGLPC(i))
  ENDDO
  DEALLOCATE (VCGLPC)
  DEALLOCATE (RCGLPC)
endif

if (ALLOCATED(VCGLEV)) then
  DO i=1,SIZE(VCGLEV)
    call DEALLOCATE_VECTOR (VCGLEV(i))
  ENDDO
  DEALLOCATE (VCGLEV)
endif
if (ALLOCATED(RCGLEV)) DEALLOCATE (RCGLEV)

return
end
