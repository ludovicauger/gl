subroutine precond (kdprob,px,kmat)

!**** precond -- preconditioner for conjugate-gradient minimization

!     PURPOSE.
!     --------
!        Applies the preconditioner or its inverse or its symmetric
!        square root or the inverse of its symmetric square root.

!**   INTERFACE.
!     ----------

!        *CALL* *PRECOND (KDPROB,PX,KMAT)

!        INPUT:
!        EXPLICIT:-
!              KDPROB : dimension of control variable
!              PX     : vector to which preconditioner is to be applied
!              KMAT   : 1 => apply preconditioner (i.e. approx Hessian)
!                      -1 => apply inverse of preconditioner
!                       2 => apply square root of preconditioner
!                      -2 => apply inverse of square root


!        OUTPUT:
!              PX       - result of applying preconditioner to PX

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!                               MIO package


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        M. Fisher     *ECMWF*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL 94-04-28.
!        97-11-26 Mike Fisher - USE YOM_DISTRIBUTED_VECTORS
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,NVCGLPC
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MIODONE



!     DUMMY INTEGER SCALARS
INTEGER_M :: kdprob
INTEGER_M :: kmat


REAL_B, ALLOCATABLE, DIMENSION(:) :: zevals
REAL_B :: dlps

TYPE (distributed_vector) :: px,zwork

!     LOCAL INTEGER SCALARS
INTEGER_M :: ibuf, icount, iend, ilenb, invecs, istart, jk


call ALLOCATE_VECTOR (zwork,kdprob)
istart = px%local_start
iend   = px%local_end

!--- read number of eigenvectors

invecs = NVCGLPC

ALLOCATE (zevals(invecs))

!--- read eigenvalues

zevals(:) = RCGLPC(:)

!--- don't try to reduce eigenvalues of the Hessian too much

zevals(:) = MIN(zevals(:),10._JPRB)

if (kmat == -1) then
  do jk=1,invecs
    zevals(jk) = _ONE_/zevals(jk)
  ENDDO
else if (kmat == 2) then
  do jk=1,invecs
    zevals(jk) = sqrt(zevals(jk))
  ENDDO
else if (kmat == -2) then
  do jk=1,invecs
    zevals(jk) = _ONE_/sqrt(zevals(jk))
  ENDDO
else if (kmat /= 1) then
  write (NULOUT,*) 'Error: invalid value for kmat in precond: ',kmat
  call ABOR1('PRECOND: invalid value for kmat' )
endif


!--- apply preconditioner

zwork%local(:) = px%local(:)

do jk=1,invecs
  dlps = DOT_PRODUCT (zwork,VCGLPC(jk))
  px%local(:) = px%local(:)+VCGLPC(jk)%local(:)*dlps*(zevals(jk)-_ONE_)
ENDDO

DEALLOCATE (zevals)
call DEALLOCATE_VECTOR (zwork)
return
end
