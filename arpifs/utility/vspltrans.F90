SUBROUTINE VSPLTRANS(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,PX)

#ifdef DOC
!**** *VSPLTRANS* Transforms a field to B-spline space in the vertical

!     Purpose.
!     --------
!        * Transforms a field to B-spline space in the vertical for
!          easy vertical interpolation with cubic splines


!**   Interface.
!     ----------
!        *CALL* *VSPLTRANS(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.

!        INPUT/OUTPUT:

!          PX    - on input: field to be transformed
!                  on output: result of transform

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           TRIDIAVSPL
!
!           Called by LATTEX.

!             

!     Author.
!     -------
!        A. UNTCH 

!     Modifications.
!     --------------
!        Original : AUGUST 2001.
!     ------------------------------------------------------------------
#endif
#include "tsmbkind.h"

USE YOMGEM   , ONLY : VETAF
USE YOMCVER  , ONLY : RVSPTRI   ,RVSPC

IMPLICIT NONE


!     INPUT:
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
REAL_B :: PX(KPROMA,KFLSA:KFLEN)

!     LOCAL REAL ARRAYS:
REAL_B :: ZSOL(KSTART:KPROF,KFLEV)
REAL_B :: ZRHS(KSTART:KPROF,KFLEV)
REAL_B :: ZDERI_T(KSTART:KPROF)
REAL_B :: ZDERI_B(KSTART:KPROF)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, IDIM

!     ------------------------------------------------------------------


IDIM=KPROF-KSTART+1

! estimate first derivatives of PX at top and bottom
!!ZDERI_T(KSTART:KPROF)=(PX(KSTART:KPROF,2)-PX(KSTART:KPROF,1))&
!!                     &*RVSPC(9)
ZDERI_T(KSTART:KPROF)=_ZERO_
!!ZDERI_B(KSTART:KPROF)=(PX(KSTART:KPROF,KFLEV)-PX(KSTART:KPROF,KFLEV-1))&
!!                     &*RVSPC(10)
ZDERI_B(KSTART:KPROF)=_ZERO_


ZRHS(KSTART:KPROF,1)=PX(KSTART:KPROF,1)+RVSPC(4)*ZDERI_T(KSTART:KPROF)
DO JLEV=2,KFLEV-1
  ZRHS(KSTART:KPROF,JLEV)=PX(KSTART:KPROF,JLEV)
ENDDO
ZRHS(KSTART:KPROF,KFLEV)=PX(KSTART:KPROF,KFLEV)+RVSPC(8)*ZDERI_B(KSTART:KPROF)

CALL TRIDIAVSPL(RVSPTRI,ZRHS,ZSOL,KFLEV,IDIM,KSTART,KPROF)

DO JLEV=1,KFLEV
  PX(KSTART:KPROF,JLEV)=ZSOL(KSTART:KPROF,JLEV)
ENDDO
PX(KSTART:KPROF,      0)=RVSPC(1)*ZDERI_T(KSTART:KPROF)&
  &+RVSPC(2)*PX(KSTART:KPROF,1)+RVSPC(3)*PX(KSTART:KPROF,2)
PX(KSTART:KPROF,KFLEV+1)=RVSPC(5)*ZDERI_B(KSTART:KPROF)&
  &+RVSPC(6)*PX(KSTART:KPROF,KFLEV-1)+RVSPC(7)*PX(KSTART:KPROF,KFLEV)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE VSPLTRANS
