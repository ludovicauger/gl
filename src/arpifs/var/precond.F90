SUBROUTINE PRECOND (YD_PX,KMAT)

!**** precond -- preconditioner for minimization

!     PURPOSE.
!     --------
!        Applies the preconditioner or its inverse or its symmetric
!        square root or the inverse of its symmetric square root.

!**   INTERFACE.
!     ----------

!        *CALL* *PRECOND (...)

!        INPUT:
!        EXPLICIT:-
!              YD_PX  : vector to which preconditioner is to be applied
!              KMAT   : 1 => apply preconditioner (i.e. approx Hessian)
!                      -1 => apply inverse of preconditioner
!                       2 => apply square root of preconditioner
!                      -2 => apply inverse of square root

!        OUTPUT:
!              YD_PX    - result of applying preconditioner to PX

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      M. Fisher     *ECMWF*   94-04-28.

!     MODIFICATIONS.
!     --------------
!      02-08-05 Y.Tremolet  - Use control_vectors.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      M.Fisher      17-Mar-2004 OpenMP
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : LMPCGL
USE YOMVCGL  , ONLY : YVCGLPC   ,RCGLPC   ,NVCGLPC
USE CONTROL_VECTORS_MOD, ONLY : CONTROL_VECTOR, DOT_PRODUCT

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMAT 
REAL(KIND=JPRB) :: ZEVALS(NVCGLPC),ZDP(NVCGLPC)

INTEGER(KIND=JPIM) :: JK, JI, ISTART
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PRECOND',0,ZHOOK_HANDLE)
IF (LMPCGL) THEN
  IF (KMAT ==  1) THEN
    ZEVALS(:) = RCGLPC(:)
  ELSEIF (KMAT == -1) THEN
    ZEVALS(:) = 1.0_JPRB/RCGLPC(:)
  ELSEIF (KMAT == 2) THEN
    ZEVALS(1:NVCGLPC) = SQRT(RCGLPC(:))
  ELSEIF (KMAT == -2) THEN
    ZEVALS(1:NVCGLPC) = 1.0_JPRB/SQRT(RCGLPC(:))
  ELSE
    WRITE (NULOUT,*) 'Error: invalid value for kmat in precond: ',KMAT
    CALL ABOR1('PRECOND: invalid value for kmat' )
  ENDIF

  ZDP(:)=DOT_PRODUCT(YVCGLPC(1:NVCGLPC),YD_PX)
  DO JK=1,NVCGLPC
    ZDP(JK) = (ZEVALS(JK)-1.0_JPRB)*ZDP(JK)
  ENDDO
  IF (MOD(NVCGLPC,2)==0) THEN
    ISTART=1
  ELSE
    ISTART=2
  ENDIF

  CALL GSTATS(1230,0)
!$OMP PARALLEL PRIVATE(JI,JK)

  IF (ISTART==2) THEN
!$OMP DO SCHEDULE(STATIC)
    DO JI=1,YD_PX%NSIZEL
      YD_PX%DATA(JI) = YD_PX%DATA(JI) + YVCGLPC(1)%DATA(JI) * ZDP(1)
    ENDDO
!$OMP END DO NOWAIT
!     Warning: NOWAIT is correct here for STATIC scheduling only.
  ENDIF

  DO JK=ISTART,NVCGLPC-1,2
!$OMP DO SCHEDULE(STATIC)
    DO JI=1,YD_PX%NSIZEL
      YD_PX%DATA(JI) = YD_PX%DATA(JI) + YVCGLPC(JK  )%DATA(JI) * ZDP(JK  ) &
                      &               + YVCGLPC(JK+1)%DATA(JI) * ZDP(JK+1)
    ENDDO
!$OMP END DO NOWAIT
!     Warning: NOWAIT is correct here for STATIC scheduling only.
  ENDDO

!$OMP END PARALLEL
  CALL GSTATS(1230,1)

ENDIF
IF (LHOOK) CALL DR_HOOK('PRECOND',1,ZHOOK_HANDLE)
END SUBROUTINE PRECOND
