subroutine n1cga (simul,n,x,b,q,r,v,rm,epsneg,eps2,iter,imp,io,&
                  &mode,&
                  &bfgsp,&
                    &m0,nys0,jmin0,jmax0,ybar0,sbar0,size0,&
                  &bfgsb,&
                    &m1,nys1,jmin1,jmax1,jol,ybar1,sbar1,size1,ol,&
                    &select,&
                  &rho,aux,f0)

#include "tsmbkind.h"
#include "hugekind.h"

use yomcva , only : scalpsqrt_dv
use yom_distributed_vectors

IMPLICIT NONE
external simul
INTEGER_M :: n,iter,imp,io,mode,bfgsb,select,bfgsp,&
    &m0,nys0,jmin0,jmax0,&
    &m1,nys1,jmin1,jmax1,&
    &jol(m1),indic
REAL_B :: epsneg,eps2,size0,size1,ol(m1),rho(m0),f,f0
type (distributed_vector) :: x,b,q,r,v,rm,aux
type (distributed_vector),dimension(m0) :: ybar0, sbar0
type (distributed_vector),dimension(m1) :: ybar1, sbar1

!----

!     This routine solves the linear system (LS) Ax=b, for x,
!     by the possibly preconditioned Fletcher-Reeves CG algorithm.
!     The preconditioning can come from l-BFGS updates stored in ybar0,
!     sbar0 and rho.

!     The residual is denoted by r = Ax-b and the preconditioning
!     matrix by P (=+- inverse of A).

!     The first iterate is supposed to be in x.

!     Input:

!       n (integer): dimension of the LS to solve.
!       a (double precision vector): name of the vector storing the
!           matrix A, when necessary.
!       epsneg = epsilon for detecting negative curvature directions.
!       iter = max number of iterations
!       imp: printing levels
!         <= 0: nothing is printed,
!          = 1: error, terminal, and stopping messages,
!          = 2: also, one line per iteration.
!       bfgsb:
!         =0: don't build a BFGS preconditioning matrix
!         =1: build a full BFGS preconditioning matrix in pmat1, if
!             pmat1(1,1) <= 0., the matrix is re-initialized
!         =2: build a limited memory BFGS preconditioning matrix
!       bfgsp:
!         =0: no BFGS preconditioning
!         =1: full BFGS preconditioning with pmat0
!         =2: limited memory BFGS preconditioning

!     Output:

!       x (double precision vector of dim n): approximate solution of
!           the (LS).
!       b (double precision vector of dim n): RHS of the (LS).
!       q (double precision vector of dim n): auxiliary vector for
!           storing Av.
!       r (double precision vector of dim n): updated residual.
!       v (double precision vector of dim n): inner CG directions.
!       rm (double precision vector of dim n): auxiliary vector for
!           storing Pr.
!>>>>>>>>>>>> a mon avis inutile, pourrait etre stocke dans q.
!       iter = number of iterations
!       mode:
!         =0: normal terminaison (on eps2),
!         =3: A is probably indefinite (Rayleigh quotient less than
!             epsneg),
!         =4: maximum number of iterations reached,
!         =5: number of iterations exceeds 2n.
!         =6: the initial residual is zero.
!         =7: bad call to dysave.
!         =8: stop on a cost increase

!----

! --- parameter

REAL_B :: pi
parameter (pi=3.1415927e0_JPRB)

! --- local variables
!     restart=.true.:
!           restarts are allowed. A restart of the CG iterations
!           occurs at iterations n, 3n/2, 9n/4, ... or when
!           (Pr_,r)>=0.2|Pr_||r| (Powell's criterion).
!     r2i = |initial residual|^2
!     v2 = |v|^2
!     pprr = previous prr
!     prr = <Pr,r>
!     r2 = |r|^2
!     avv = <Av,v>
!     rr=(|r|/|r0|)**2: relative r
!     cost = (Ax,x)/2 - (b,x)
!     x2 = |x|^2

logical restart
INTEGER_M :: miter,iterr,niter,biter,i,j,ysmode
character sc
REAL_B :: a1,dangle,aux1,cost,mcost,cost0,rr,beta
REAL_H :: r2i,r2,rm2,prr,pprr,v2,avv,x2,btx,rtx,gperp,sp,rayl,alpha,t

! --- initialisation
!     miter = max iterations
!     niter = iteration nbr of the next forced restart
!     iterr = iteration nbr of the previous restart
!     biter = bad iteration nbr (will produce failure)

miter=iter
niter=n
iterr=1
biter=int(sqrt(real(n*n*n,JPRB)))
iter=0
rr=_ONE_
gperp=_ZERO_
if (select == 0) sc='S'

!     --- In my experience, it is better no doing restart

restart=.false.

!     --- force initialize the l-BFGS matrix if appropriate

nys1=0

!     --- initial residual r = Ax-b
!         r2i = |initial residual|^2

!      call simul (indic,n,x,f,r,iter)
!      appel au simul. inutile car deja effectue a l'exterieur !

!     --- change of variable for x, r and b (RHS)

x%local(:) = x%local(:) * scalpsqrt_dv%local(:)
r%local(:) = _HALF_ * r%local(:) * scalpsqrt_dv%local(:)
b%local(:) = _HALF_ * b%local(:) * scalpsqrt_dv%local(:)
rm%local(:) = r%local(:)
call dpseuclid (n,r,r,r2i)
r2=r2i
if (r2i == _ZERO_) then
  mode=6
  if (imp > 0) write (io,900)
  goto 1000
endif
900 format(/4x,"n1cga-WARNING: zero initial residual")

!     --- rm = Pr
!         prr = <Pr,r>

!      rm%local(:) = r%local(:)     ! Inutile a mon avis

if (bfgsp == 2) then
  call dbfgsl (n,rm,m0,nys0,jmin0,jmax0,ybar0,sbar0,rho,size0)
endif
call dpseuclid (n,rm,rm,rm2)
call dpseuclid (n,r,rm,prr)

!     --- initial search direction v
!         v2 = |v|^2

v%local(:) = -rm%local(:)
v2=rm2

! --- cost
!     cost = current cost
!     mcost = min cost encountered

cost=0.e0_JPRB
mcost=0.e0_JPRB

! --- printings

if (imp >= 2) then
  write (io,901) sqrt(r2i)
endif
901 format (/4x,"n1cga: initial residual |r0| =",1pd13.6)

! --- start the CG iterations at 100, end at 1000

100 iter=iter+1

!     --- check iter (force convergence, however)

if (iter > miter) then
  mode=4
  iter=iter-1
  if (imp > 0) write (io,910)
  goto 1000
endif
910 format(/4x,"n1cga: max inner iterations")

!     --- too many iterations ?

!     if (iter > biter) then
!         mode=5
!         if (imp > 0) write (io,911) biter
!         goto 1000
!     endif
! 911 format(/4x,"n1cga-ERROR: number of inner iterations exceeds",i6)

!     --- restart ?

if (restart.and.(gperp > 0.2e0_JPRB.or.iter > niter)) then
  if (iter > niter) niter=niter*3/2
  iterr=iter
  if (imp >= 2) write (io,912)
  912 format(4x,"n1cga: restart")

!         --- recompute the residuals r and rm

!         --- inverse change of variable

  where (scalpsqrt_dv%local(:) /= 0)
    x%local(:) = x%local(:)/scalpsqrt_dv%local(:)
  elsewhere
    x%local(:) = 0
  endwhere

  call simul (indic,n,x,f,r,iter)

!         --- change of variable for x and r

  x%local(:) = x%local(:) * scalpsqrt_dv%local(:)
  r%local(:) = _HALF_ * r%local(:) * scalpsqrt_dv%local(:)
  rm%local(:) = r%local(:)
  call dpseuclid (n,r,r,r2)

  if (bfgsp == 2) then
    call dbfgsl (n,rm,m0,nys0,jmin0,jmax0,ybar0,sbar0,rho,size0)
  endif
  call dpseuclid (n,rm,rm,rm2)
  call dpseuclid (n,r,rm,prr)

!         --- and the search direction v

  v%local(:) = -rm%local(:)
  v2=rm2
endif

!     --- q = Av
!         avv = <v,q> = <Av,v>

!     --- inverse of change of variable for v

where (scalpsqrt_dv%local(:) /= 0)
  v%local(:) = v%local(:)/scalpsqrt_dv%local(:)
elsewhere
  v%local(:) = 0
endwhere
call simul (indic,n,v,f,q,iter)

!     --- change of variable for v and q

v%local(:) = v%local(:) * scalpsqrt_dv%local(:)
q%local(:) = _HALF_ * scalpsqrt_dv%local(:) * q%local(:)
q%local(:) = q%local(:) + b%local(:)

call dpseuclid (n,v,q,avv)

!     --- check positive definiteness

if (imp > 0.and.v2 /= _ZERO_) rayl=avv/v2
if (avv <= epsneg*v2) then
  mode=3
  if (imp > 0.and.v2 /= _ZERO_) write (io,913) rayl
  goto 1000
endif
913 format(/4x,"n1cga-ERROR: non positive definite matrix,",&
           &" <Av,v>/|v|^2 = ",1pe9.2)

!     --- update the preconditioning matrix when appropriate
!         y=q=Av, s=v, ys=avv


if (bfgsb == 2) then

!         --- limited memory inverse BFGS update

  sc='-'
  call dysave (n,q,v,avv,m1,nys1,jmin1,jmax1,ybar1,sbar1,select,&
   &iter,ol,jol,epsneg,size1,ysmode,4,io)
  if (ysmode == 0) sc='S'
  if (ysmode > 0) then
    mode=7
    return
  endif
endif
914 format(4x,"n1cga: initialization of the BFGS matrix with OL",&
       &" factor =",1pe13.6)

!     --- new iterate x and residual r

alpha=prr/avv
x%local(:) = x%local(:) + alpha*v%local(:)
call dpseuclid (n,x,x,x2)
r%local(:) = r%local(:) + alpha*q%local(:)

! --- stop if the cost increases

mcost=min(cost,mcost)
call dpseuclid (n,r,x,rtx)
call dpseuclid (n,b,x,btx)
cost = 0.5e0_JPRB*(rtx - btx)
cost0 = f0 + 2*cost
if (cost > 0.999999e0_JPRB*mcost) then
  mode=8
  if (imp > 0) write (io,915)
  goto 1000
endif
915 format(/4x,"n1cga-ERROR: cost increase (rounding error)")


!     --- r2=|r|^2

call dpseuclid (n,r,r,r2)

!     --- prepare to check conjugacy
!         gperp = (rmo,r)/|rmo|/|r| == 0 ?

call dpseuclid (n,rm,r,gperp)
t=sqrt(r2*rm2)
if (t /= _ZERO_) then
  gperp=gperp/t
else
  gperp=_ZERO_
endif

!     --- new rm
!         rm2 = |rm|^2
!         new pprr=prr
!         prr=<Pr,r>

rm%local(:) = r%local(:)

if (bfgsp == 2) then
  call dbfgsl (n,rm,m0,nys0,jmin0,jmax0,ybar0,sbar0,rho,size0)
endif
call dpseuclid (n,rm,rm,rm2)
pprr=prr
call dpseuclid (n,r,rm,prr)

!     --- some printings

if (imp >= 2) then
  call dpseuclid (n,rm,rm,sp)
  dangle=0.e0_JPRB
  if (sqrt(sp*r2) /= _ZERO_) then
    aux1 = prr/sqrt(sp*r2)
    if (aux1 < -1.e0_JPRB) aux1 = -1.e0_JPRB
    if (aux1 > 1e0_JPRB) aux1 = 1.e0_JPRB
    dangle=acos(aux1)/pi*180.e0_JPRB
  endif
  if (iter == 1) write (io,905)
  write (io,902) iter,cost0,sqrt(r2/r2i),dangle,rayl,gperp,&
   &alpha,sqrt(x2),sc
  call flush (io)
endif
905 format (/4x,"n1cga: iter",6x,"cost",7x,"|r|/|r0|",2x,"<(r,Pr)",&
         &"(Av,v)/|v|^2",4x,"conj",3x,"alpha",4x,"|x|",3x,"S")
902 format (4x,"n1cga:",i5,1x,1pe13.6,1x,e12.6,1x,0pf5.2,1x,1pe12.6,&
        &1x,e9.2,1x,e6.0,1x,e7.1,1x,a1)

!     --- stop on the relative residual (eps2)

rr=r2/r2i
if (rr <= eps2) then
  mode=0
  if (imp > 0) write (io,916) sqrt(rr),sqrt(eps2)
  goto 1000
endif
916 format(/4x,"n1cga: stopping criterion satisfied, |r|/|r0| = ",&
    &1pe8.2," <= ",e8.2)

!     --- FR beta, new v, v2=|v|^2

80 beta=prr/pprr
v%local(:) = -rm%local(:) + beta*v%local(:)
call dpseuclid (n,v,v,v2)

!     --- loop

goto 100

! --- terminaison

1000 continue
eps2=rr
if (imp == 1) write (io,920) iter,sqrt(r2i),sqrt(r2)
920 format(4x,"n1cga: niter=",i5,", |r|:",d13.6," -> ",d13.6)

!     ---- inverse change of var. for x

where (scalpsqrt_dv%local(:) /= 0)
  x%local(:) = x%local(:)/scalpsqrt_dv%local(:)
elsewhere
  x%local(:) = 0
endwhere

return
end


