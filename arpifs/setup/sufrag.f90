SUBROUTINE SUFRAG(KNMAX,KNCMAX,PSTRET,KFACTD,KFACTR)

#include "tsmbkind.h"

#ifdef DOC
!**** *SUFRAG - Computation of granularity factors for:
!               - dilatation matrices.
!               - rotation matrices.

!     Purpose.
!     --------

!     Computation of granularity factors for:
!       - dilatation matrices.
!       - rotation matrices.
!     Algorithm assumes that these factors are proportional to the size
!     of the matrices.

!**   Interface.
!     ----------
!        *CALL* *SUFRAG(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KNMAX     - lower truncation.
!          KNCMAX    - upper truncation.
!          PSTRET    - stretching coefficient.

!        OUTPUT:
!          KFACTD    - granularity factor for dilatation matrices.
!          KFACTR    - granularity factor for rotation matrices.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation about conf 911 and 912.

!     Externals.
!     ----------
!       None

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP). 

!     Modifications.
!     --------------
!        Original : APRIL 1999
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(IN)  :: KNMAX
INTEGER_M,INTENT(IN)  :: KNCMAX
REAL_B,INTENT(IN)     :: PSTRET
INTEGER_M,INTENT(OUT) :: KFACTD
INTEGER_M,INTENT(OUT) :: KFACTR

! * LOCAL REAL:
REAL_B :: ZFACTD,ZFACTDREF,ZFACTR,ZFACTRREF,ZSIZE,ZSIZEREF

! ------------------------------------------------------------------

!*  1. CASE NO STRETCHING.
!   ----------------------

IF (PSTRET == _ONE_) THEN
  KFACTD=1
  KFACTR=1
ENDIF

! ------------------------------------------------------------------

!*  2. CASE OF STRETCHING.
!   ----------------------

IF (PSTRET > _ONE_) THEN

  ZSIZEREF=6232525._JPRB

  ZFACTDREF=10._JPRB
  ZSIZE=_HALF_*REAL(KNMAX+1,JPRB)*REAL(KNMAX+2,JPRB)*REAL(KNCMAX+1,JPRB)&
   &-(_ONE_/6._JPRB)*REAL(KNMAX,JPRB)*REAL(KNMAX+1,JPRB)*REAL(KNMAX+2,JPRB)
  ZFACTD=ZFACTDREF*ZSIZE/ZSIZEREF
  KFACTD=MAX(1,NINT(ZFACTD))

  ZFACTRREF=10._JPRB
  ZSIZE=(_ONE_/6._JPRB)*REAL(KNCMAX+1,JPRB)*REAL(KNCMAX+2,JPRB)*&
   &REAL(2*KNCMAX+3,JPRB)&
   &-(_ONE_/6._JPRB)*REAL(KNCMAX-KNMAX,JPRB)*REAL(KNCMAX-KNMAX+1,JPRB)*&
   &REAL(2*KNCMAX-2*KNMAX+1,JPRB)&
   &-_HALF_*REAL(KNCMAX-KNMAX,JPRB)*REAL(KNCMAX-KNMAX+1,JPRB)
  ZFACTR=ZFACTRREF*ZSIZE/ZSIZEREF
  KFACTR=MAX(1,NINT(ZFACTR))

ENDIF

! ------------------------------------------------------------------

RETURN
END SUBROUTINE SUFRAG
