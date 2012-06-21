subroutine precond (px,kmat)

!**** precond -- preconditioner for minimization

!     PURPOSE.
!     --------
!        Applies the preconditioner or its inverse or its symmetric
!        square root or the inverse of its symmetric square root.

!**   INTERFACE.
!     ----------

!        *CALL* *PRECOND (PX,KMAT)

!        INPUT:
!        EXPLICIT:-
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
!        02-08-05 Y.Tremolet  - Use control_vectors.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : LMPCGL
USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,NVCGLPC
USE CONTROL_VECTORS

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: kmat

REAL_B :: zevals(NVCGLPC),zdp(NVCGLPC)

TYPE(control_vector) :: px

!     LOCAL INTEGER SCALARS
INTEGER_M :: jk

IF (LMPCGL) THEN
  CALL GSTATS(1883,0)
  if (kmat ==  1) then
    zevals(:) = RCGLPC(:)
  else if (kmat == -1) then
    zevals(:) = 1.0_JPRB/RCGLPC(:)
  else if (kmat == 2) then
    zevals(1:NVCGLPC) = sqrt(RCGLPC(:))
  else if (kmat == -2) then
    zevals(1:NVCGLPC) = 1.0_JPRB/sqrt(RCGLPC(:))
  else
    write (NULOUT,*) 'Error: invalid value for kmat in precond: ',kmat
    call ABOR1('PRECOND: invalid value for kmat' )
  endif
  CALL GSTATS(1883,1)

  do jk=1,NVCGLPC
    zdp(jk) = DOT_PRODUCT(px,VCGLPC(jk))
  enddo

  CALL GSTATS(1883,0)
  do jk=1,NVCGLPC
    px%data = px%data + VCGLPC(jk)%data * ((zevals(jk)-1.0_JPRB)*zdp(jk))
  ENDDO
  CALL GSTATS(1883,1)

ENDIF
return
end
