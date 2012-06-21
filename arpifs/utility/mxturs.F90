SUBROUTINE MXTURS(KLX,KVX,KVXS,KIX,PA,PB,PC,PY,PX)

#ifdef DOC

!**** *MXTURS*   - Resolution of a set of pentadiagonal symmetric systems.

!     Purpose.    Resolution of a set of pentadiagonal symmetric systems,
!     --------    once known the LU decomposition of these symmetric matrixes.


!    Example, for KLX=4:

!    PY is known, PX is unknown. We want to find PX, solution of the
!    following system, for l=1 to KVX, i=1 to KIX.
!                            S(l)*PX(l,i)=PY(l,i)
!    where S(l) are symmetric pentadiagonal matrixes, the LU decomposition
!    of which yields:

!           I PA(l,1)    0       0       0    I
!    L(l) = I PB(l,1) PA(l,2)    0       0    I
!           I PC(l,1) PB(l,2) PA(l,3)    0    I
!           I    0    PC(l,2) PB(l,3) PA(l,4) I

!           I    1    ZB(l,1) ZC(l,1)    0    I
!    U(l) = I    0       1    ZB(l,2) ZC(l,2) I
!           I    0       0       1    ZB(l,3) I
!           I    0       0       0       1    I

!    where ZB(l,j)=PB(l,j)/PA(l,j); ZC(l,j)=PC(l,j)/PA(l,j) .

!    S(l)=L(l)*U(l)

!    We call routine MXTURE to inverse L, then U.


!**   Interface.
!     ----------
!        *CALL* *MXTURS(KLX,KVX,KVXS,KIX,PA,PB,PC,PY,PX)

!        Explicit arguments :
!        --------------------
!         KLX:        - Dimension of the system.                    (input)
!         KVX:        - Number of variables (second                 (input)
!                       dimension of PX and PY).
!         KVXS:       - Surdimension corresponding to KVX.          (input)
!         KIX:        - Number of variables multiplied by the same
!                       matrix.                                     (input)
!         PA,PB,PC:   - non-zero diagonals of the triangular        (input)
!                       matrixes L (see figures above).
!                       Caution! All PA coefficients must be non 0.
!         PY:         - known vector.                               (input)
!         PX:         - unknown vector.                             (output)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls MXTURE.
!        Called by SPC,SPCAD,SPC2,SPC2AD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD: MARCH 1994.

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KIX
INTEGER_M :: KLX
INTEGER_M :: KVX
INTEGER_M :: KVXS



!     INPUT:
REAL_B :: PA(KVX,KLX)
REAL_B :: PB(KVX,KLX)
REAL_B :: PC(KVX,KLX)
REAL_B :: PY(KVXS,KLX,KIX)
!     OUTPUT:
REAL_B :: PX(KVXS,KLX,KIX)
!      ----------------------------------------------------------------

!*       1.    INVERSION OF THE TWO TRIANGULAR TRIDIAGONAL MATRIXES.
!              -----------------------------------------------------


CALL MXTURE(KLX,KVX,KVXS,KIX,-2,.TRUE. ,PA,PB,PC,PY,PX)
CALL MXTURE(KLX,KVX,KVXS,KIX, 1,.FALSE.,PA,PB,PC,PY,PX)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE MXTURS



