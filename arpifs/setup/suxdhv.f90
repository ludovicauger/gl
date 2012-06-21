SUBROUTINE SUXDHV(PNEXPDH,PFRANDH,KULOUT,PNEXPDHV)

#ifdef DOC

!**** *SUXDHV*   - Unified horizontal diffusion scheme.
!                  Computation of virtual horizontal diffusion order.

!     Purpose.    Computation of virtual horizontal diffusion order r'.
!     --------
!                 If r is the real horizontal diffusion order and x0 a
!                 fraction between 0 and 1,
!                 r' is the order that satisfies to the following condition:

!                 euclidian distance between the two following functions:

!                 max ( 0 , min( 1, (n(n+1)/N(N+1))**(r'/2) ))

!                 and:

!                 max ( 0 , min( 1, ((n(n+1)/N(N+1)-x0)/(1-x0))**(r/2) ))

!                 for n/N between 0 and 1, is minimal.

!                 The following formula yields a satisfactory value of r':

!                 r' = 1/(1-x0) r + 0.8 x0/(1-x0) .

!**   Interface.
!     ----------
!        *CALL* *SUXDHV(PNEXPDH,PFRANDH,KULOUT,PNEXPDHV)

!        Explicit arguments :
!        --------------------
!         PNEXPDH:     - real horizontal diffusion order "r".       (input)
!         PFRANDH:     - fraction "x0" between 0 and 1.             (input)
!         KULOUT:      - Output logical unit.                       (input)

!         PNEXPDHV:    - virtual horizontal diffusion order "r'".   (output)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation about horizontal diffusion.

!     Externals.
!     ----------
!        None.
!        Called by SUDYN.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD: APRIL 1994.

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT

!     DUMMY REAL SCALARS
REAL_B :: PFRANDH
REAL_B :: PNEXPDH
REAL_B :: PNEXPDHV



!      ----------------------------------------------------------------

!*       1.    COMPUTATION OF VIRTUAL HORIZONTAL DIFFUSION ORDER.
!              --------------------------------------------------


PNEXPDHV=PNEXPDH/(_ONE_-PFRANDH)+0.8_JPRB*PFRANDH/(_ONE_-PFRANDH)

WRITE(KULOUT,'(A,F10.5)')&
 &' ROUTINE SUXDHV: VIRTUAL HORIZONTAL DIFFUSION ORDER RNEXPDHV='&
 &,PNEXPDHV

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUXDHV



