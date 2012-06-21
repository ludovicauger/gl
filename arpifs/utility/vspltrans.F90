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

!           Called by LATTEX.

!     Author.
!     -------
!        A. UNTCH 

!     Modifications.
!     --------------
!        Original : AUGUST 2001.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCVER  , ONLY : RVSPTRI   ,RVSPC

IMPLICIT NONE

!     INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PX(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB) :: ZSOL(KSTART:KPROF,KFLEV)
REAL(KIND=JPRB) :: ZRHS(KSTART:KPROF,KFLEV)
REAL(KIND=JPRB) :: ZDERI_T(KSTART:KPROF)
REAL(KIND=JPRB) :: ZDERI_B(KSTART:KPROF)

INTEGER(KIND=JPIM) :: JLEV, IDIM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "tridiavspl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VSPLTRANS',0,ZHOOK_HANDLE)
IDIM=KPROF-KSTART+1

! estimate first derivatives of PX at top and bottom
!!ZDERI_T(KSTART:KPROF)=(PX(KSTART:KPROF,2)-PX(KSTART:KPROF,1))&
!!                     &*RVSPC(9)
ZDERI_T(KSTART:KPROF)=0.0_JPRB
!!ZDERI_B(KSTART:KPROF)=(PX(KSTART:KPROF,KFLEV)-PX(KSTART:KPROF,KFLEV-1))&
!!                     &*RVSPC(10)
ZDERI_B(KSTART:KPROF)=0.0_JPRB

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
 & +RVSPC(2)*PX(KSTART:KPROF,1)+RVSPC(3)*PX(KSTART:KPROF,2)  
PX(KSTART:KPROF,KFLEV+1)=RVSPC(5)*ZDERI_B(KSTART:KPROF)&
 & +RVSPC(6)*PX(KSTART:KPROF,KFLEV-1)+RVSPC(7)*PX(KSTART:KPROF,KFLEV)  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VSPLTRANS',1,ZHOOK_HANDLE)
END SUBROUTINE VSPLTRANS
