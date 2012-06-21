subroutine n1cg1 (simul,n,x,epsneg,eps,iter,imp,io,mode,&
               &preco,m0,ilm0,nilm0,ybar0,sbar0,size0,&
               &bfgsb,m1,ilm1,nilm1,ybar1,sbar1,size1,&
               &select,nuptra,f,r)

#include "tsmbkind.h"
#include "hugekind.h"

use yom_distributed_vectors


IMPLICIT NONE
external simul
INTEGER_M :: n,iter,imp,io,mode,indic,&
    &preco,m0,nilm0,ilm0(nilm0),&
    &bfgsb,m1,ilm1(nilm1),nilm1,select,nuptra
REAL_B :: epsneg,eps,size0,size1,ol1(m1),f

type (distributed_vector) :: x, r
type (distributed_vector), dimension(m0) :: ybar0, sbar0
type (distributed_vector), dimension(m1) :: ybar1, sbar1

!----

!     This routine solves for x the linear system (LS)

!         A x = b,

!     by a possibly preconditioned Fletcher-Reeves conjugate gradient
!     (CG) algorithm. The matrix A and the vector b are supposed given
!     The matrix A must be symmetric positive definite. The way A is
!     stored is irrelevant for N1CG1, since the algorithm requires
!     only products Av of A by various vectors v. This operation is
!     supposed to be made in the routine MVPROD.

!     The CG iterations can be preconditioned by a full positive
!     definite matrix stored in PMAT0 in the standard way (when
!     preco=1) or by a limited memory BFGS (l-BFGS) matrix stored in
!     the structure (M0, ILM0, NILM0, WLM0, NWLM0) (when preco=2). This
!     particularly appropriate when the dimension N of the LS is very
!     large. The l-BFGS structure, or even PMAT0, may be filled in by a
!     previous call to N1CG1. This routine has indeed the feature
!     (when BFGSB is nonzero) to build a preconditioning matrix using
!     pairs (Av,v). This preconditioning matrix can then be used to
!     speed-up another CG run for a system having a matrix not too
!     different from A.


!     Input
!     ^^^^^

!       mvprod, external: routine making the matrix A times vector v
!         product; it must be defined as follows:
!           subroutine mvprod (n,a,v,av,izs,rzs,dzs)
!         where, n (I), a (I), and izs (I), rzs (I), dzs (I) have the
!         same meanings as below, v(n) (I) is a double precision vector
!         and av(n) (O) is a double precision vector containing the
!         product of the matrix A times the vector V.
!       n, integer: dimension of the LS to solve
!       x(n), double precision: initial guess for x
!       b(n), double precision: RHS of the LS
!       a(), double precision: address of the matrix A, it is passed
!         to MVPROD
!       epsneg, double precision: if during CG iterations, a Rayleigh
!         quotient v'Av/v'v less than epsneg is encountered, the
!         algorithm stops, since the matrix A is not considered to be
!         positive definite
!       eps, double precision: if during CG iterations, the relative
!         norm of the residual |Ax-b|/|Ax_0-b| is less than eps, the
!         algorithm stops, since the LS is considered to be solved by
!         the current x
!       iter, integer: max number of iterations accepted
!       imp, integer: printing level
!       io, integer: output channel for printings
!       w(nw), double precision: working area
!       nw, integer: dimension of w, must be >= 5*n+m0
!       preco, integer: specifies the type of preconditioning matrix
!         made available to precondition the current CG run
!         =0: no preconditioning
!         =1: a full symmetric positive definite preconditioning matrix
!             of order n is available in the structure (pmat0,npmat0)
!         =2: a limited memory BFGS preconditioning matrix is available
!             in the l-BFGS structure (m0,ilm0,nilm0,wlm0,nwlm0), built
!             up by a previous called to n1cg1
!       (pmat0,npmat0): if preco=1, this structure must contain
!         preconditioning information (not used otherwise)
!         . pmat0(npmat0), double precision: must contain an order n
!           symmetric positive definite matrix approximating the
!           inverse of A
!         . npmat0, integer: dimension of pmat0, must be >= n**2
!       (m0,ilm0,nilm0,wlm0,nwlm0): if preco=2, must contain an l-BFGS
!         preconditioning structure (not used otherwise)
!         . m0, integer: number of (y,s) pairs stored in the structure,
!         . ilm0(nilm0), integer
!         . nilm0, integer: dimension of ilm0
!         . wlm0(nwlm0), double precision: contains the (y,s) pairs
!         . nwlm0, integer: dimension of wlm0, must be >= m0*(2*n+1)+1
!       bfgsb, integer: specifies the type of BFGS preconditioning
!         matrix to build during the CG iterations,
!         =0: don't build any preconditioning matrix
!         =1: build a full BFGS preconditioning matrix in the BFGS
!             structure (pmat1,npmat1); if pmat1(1)=0 the updates start
!             from scratch, otherwise pmat1 is updated
!         =2: build a limited memory BFGS preconditioning matrix in the
!             l-BFGS structure (m1,nys1,jmin1,jmax1,ybar1,sbar1,size1)
!>>>>>>       (FOR THE WHILE, THE UPDATES START FROM SCRATCH AT EACH NEW
!>>>>>>       CG RUN)
!       select, in the case when bfgsb=2, it monitors the selection of
!         the pairs (Av,v) to build the l-BFGS preconditioning matrix,
!         with the following meanings:
!         =0: no particular selection, FIFO policy
!>>>>>>       (TO DATE, THIS SEEMS TO BE THE BEST CHOICE)
!         =1: mexican selection (the pairs are distributed uniformely
!             according to the iteration counter for a particular CG
!             run)
!         =2: by the Rayleigh quotient (it is tried that the Rayleigh
!             quotient of the pairs be distributed as uniformely as
!             possible on the logarithmic scale)


!     Output
!     ^^^^^^

!       iter = number of iterations
!       mode:
!         =0: normal terminaison,
!         =1: bad dimensions
!         =2: A is probably indefinite,
!         =3: maximum number of iterations reached.
!       (pmat1,npmat1): if bfgsb=1, will contain the plain BFGS
!         preconditioning structure (not used otherwise)
!         . pmat1(npmat1), double precision: will contain the matrix
!         . npmat1, integer: dimension of pmat1, must be >= n**2
!       (m1,ilm1,nilm1,wlm1,nwlm1): if bfgsb=2, will contain the l-BFGS
!         preconditioning structure (not used otherwise)
!         . m1, integer: number of (y,s) pairs to store,
!         . ilm1(nilm1), integer
!         . nilm1, integer: dimension of ilm1
!         . wlm1(nwlm1), double precision: contains the (y,s) pairs
!         . nwlm1, integer: dimension of wlm1, must be >= m1*(2*n+1)+1


!     Other arguments
!     ^^^^^^^^^^^^^^^

!       izs() [integer], rzs() [real], and dzs() [double precision]:
!         these variables are not used by N1CG1, they are just passed
!         to the user-supplied routine mvprod


!     Author
!     ^^^^^^

!       Version 1.0: J.Ch. Gilbert, Inria, July 1998


!----

INTEGER_M :: i
REAL_B :: eps2,f0,rho(m0)
REAL_H :: g
type (distributed_vector) :: b, q, v, rm, aux, nul

call allocate_vector (b,n)
call allocate_vector (q,n)
call allocate_vector (v,n)
call allocate_vector (rm,n)
call allocate_vector (aux,n)

!---- initial printings and check the arguments

if (imp >= 1) then
  write (io,900) n,epsneg,eps,iter,imp
  if (preco == 0) then
    write (io,901)
  elseif (preco == 1) then
    write (io,902)
  elseif (preco == 2) then
    write (io,903) m0
  endif
  if (bfgsb == 0) then
    write (io,904)
  elseif (bfgsb == 1) then
    write (io,905)
  elseif (bfgsb == 2) then
    write (io,906) m1
  endif
  if (imp >= 2) write (io,910)
endif
900 format (/" n1cg1 (Version _ONE_, July 1998): entry point"/&
    &4x,"dimension of the problem (n):",i14/&
    &4x,"Rayleigh quotient threshold (epsneg):",4x,1pe9.2/&
    &4x,"relative precision on g (eps):",11x,e9.2/&
    &4x,"maximal number of iterations (iter):",i7/&
    &4x,"printing level (imp):",i22)
901 format (/4x,"Plain CG iterations")
902 format (/4x,"Preconditionned CG iterations")
903 format (/4x,"l-BFGS preconditioned CG iterations, with",i3," pairs")
904 format (4x,"No preconditioning matrix is built")
905 format (4x,"A full BFGS preconditioning matrix is built")
906 format (4x,"An l-BFGS preconditioning matrix is built, with",i3," pairs")
910 format (/1x,79("-"))

if (n <= 0.or. iter <= 0.or.eps <= 0.e+0_JPRB .or. eps > 1.e+0_JPRB) then
  mode=1
  if (imp >= 1) write (io,920)
  return
endif
920 format (/" >>> n1cg1: inconsistent call")

!      nq=1
!      nr=nq+n
!      nv=nr+n
!      nrm=nv+n
!      naux=nrm+n
!      nrho=naux+n
!      nybar0=1
!      nsbar0=nybar0+n*m0
!      nsize0=nsbar0+n*m0
!      nybar1=1
!      nsbar1=nybar1+n*m1
!      nsize1=nsbar1+n*m1
!      nol1=nsize1+1
eps2=eps*eps

!------- computation of b (RHS)

if (nuptra == 0) then
  f0 = f
  b%local(:) = -r%local(:)
else
  call allocate_vector (nul,n)
  nul%local(:) = 0.e0_JPRB
  call simul (indic,n,nul,f0,b,0)
  b%local(:) = - b%local(:)
  call deallocate_vector (nul)
endif

call n1cga (simul,n,x,b,q,r,v,rm,epsneg,eps2,&
            &iter,imp,io,mode,&
            &preco,&
              &m0,ilm0(1),ilm0(2),ilm0(3),ybar0,&
                &sbar0,size0,&
            &bfgsb,&
              &m1,ilm1(1),ilm1(2),ilm1(3),ilm1(4),ybar1,&
                &sbar1,size1,ol1,select,&
              &rho,aux,f0)

!---- final printings

!      if (imp.ge.1) then
!          call simul (indic,n,x,f,aux,iter)
!          call dpseuclid (n,aux,aux,g)
!          g=dsqrt(g)
!          if (imp.ge.2) write (io,910)
!          write (io,930) mode,iter,f,sqrt(eps2),g
!      endif
!  930 format (/" n1cg1: output mode is ",i8
!     &        /4x,"number of iterations = ",i4
!     &        /4x,"cost function f =",8x,1pe22.15
!     &        /4x,"relative |g| = ",10x,e22.15
!     &        /4x,"|g| = ",19x,d22.15)

call deallocate_vector (b)
call deallocate_vector (q)
call deallocate_vector (v)
call deallocate_vector (rm)
call deallocate_vector (aux)

return
end
