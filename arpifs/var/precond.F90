subroutine precond (YD_PX,kmat)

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!        ORIGINAL 94-04-28.
!        97-11-26 Mike Fisher - USE YOM_DISTRIBUTED_VECTORS
!        02-08-05 Y.Tremolet  - Use control_vectors.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : LMPCGL
USE YOMVCGL  , ONLY : YVCGLPC   ,RCGLPC   ,NVCGLPC
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMAT 
REAL(KIND=JPRB) :: zevals(NVCGLPC),zdp(NVCGLPC)

INTEGER(KIND=JPIM) :: jk
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('PRECOND',0,ZHOOK_HANDLE)
IF (LMPCGL) THEN
  CALL GSTATS(1883,0)
  if (kmat ==  1) then
    zevals(:) = RCGLPC(:)
  ELSEIF (kmat == -1) then
    zevals(:) = 1.0_JPRB/RCGLPC(:)
  ELSEIF (kmat == 2) then
    zevals(1:NVCGLPC) = sqrt(RCGLPC(:))
  ELSEIF (kmat == -2) then
    zevals(1:NVCGLPC) = 1.0_JPRB/sqrt(RCGLPC(:))
  else
    write (NULOUT,*) 'Error: invalid value for kmat in precond: ',kmat
    call ABOR1('PRECOND: invalid value for kmat' )
  endif
  CALL GSTATS(1883,1)

  do jk=1,NVCGLPC
    zdp(jk) = DOT_PRODUCT(YD_PX,YVCGLPC(jk))
  enddo

  CALL GSTATS(1883,0)
  do jk=1,NVCGLPC
    YD_PX%data = YD_PX%data + YVCGLPC(jk)%data * ((zevals(jk)-1.0_JPRB)*zdp(jk))
  ENDDO
  CALL GSTATS(1883,1)

ENDIF
IF (LHOOK) CALL DR_HOOK('PRECOND',1,ZHOOK_HANDLE)
end
