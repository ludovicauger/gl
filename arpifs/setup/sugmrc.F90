SUBROUTINE SUGMRC(PSTRET,PSTRETE,PNEXPDH,KDGL,PMU,PW,PT1,PT2)

#ifdef DOC

!**** *SUGMRC*   - Unified horizontal diffusion scheme.
!                  Approximation of (map factor)**r by a second order
!                  polynomial.

!     Purpose.    Approximation of (map factor)**r by a second order
!     --------    polynomial.
!                 Subroutine used for unified horizontal diffusion scheme
!                 if variable NOPGMR of namelist NAMCT0 is 2.

!                 c is the stretching coefficient.
!                 mu(lat) is the sinus of gaussian latitude.
!                 w(lat) is the gaussian weight.
!                 We compute the following sums:

!                 T1 = Sum (lat = 1 to KDGL) w(lat) * (1 - mu(lat)**2) *
!                  ( ((a2 mu(lat)**2 +a1 mu(lat) + a0) - (a+b mu(lat))**r )

!                 T2 = Sum (lat = 1 to KDGL) w(lat) * (1 - mu(lat)**2)**2

!                 where a=0.5[c+(1/c)]; b=0.5[c-(1/c)].

!                 a0, a1, a2 satisfy to:
!                 a2 + a1 + a0 = ce**r
!                 a2 - a1 + a0 = (1/c)**r
!                 -2*a2 + a1   = 0

!**   Interface.
!     ----------
!        *CALL* *SUGMRC(PSTRET,PSTRETE,PNEXPDH,KDGL,PMU,PW,PT1,PT2)

!        Explicit arguments :
!        --------------------
!         PSTRET:      - stretching coefficient c.                  (input)
!         PSTRETE:     - ce = (a2 + a1 + a0)**(1/r)                 (input)
!         PNEXPDH:     - exponent r (> or equal 2 and not           (input)
!                        necessary integer).
!         KDGL:        - number of latitudes.                       (input)
!         PMU:         - array containing sinus of gaussian         (input)
!                        latitudes.
!         PW:          - array containing gaussian weights.         (input)

!         PT1:         - previously defined quantity T1.            (output)
!         PT2:         - previously defined quantity T2.            (output)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation about horizontal diffusion.

!     Externals.
!     ----------
!        None.
!        Called by SUGMRA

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
INTEGER_M :: KDGL

!     DUMMY REAL SCALARS
REAL_B :: PNEXPDH
REAL_B :: PSTRET
REAL_B :: PSTRETE
REAL_B :: PT1
REAL_B :: PT2



!     INPUT:
REAL_B :: PMU(KDGL)
REAL_B :: PW (KDGL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JGL

!     LOCAL REAL SCALARS
REAL_B :: ZA, ZA0C, ZA0U, ZA1C, ZA1U, ZA2C, ZA2U, ZB, ZGMR, ZGMRAP, ZMU


!      ----------------------------------------------------------------

!*       1.    COMPUTATION OF PT1 AND PT2.
!              ---------------------------


ZA=_HALF_*(PSTRET+_ONE_/PSTRET)
ZB=_HALF_*(PSTRET-_ONE_/PSTRET)
ZA0C=0.25_JPRB*PSTRETE**PNEXPDH
ZA0U=0.75_JPRB*(_ONE_/PSTRET)**PNEXPDH
ZA1C=_HALF_*PSTRETE**PNEXPDH
ZA1U=-_HALF_*(_ONE_/PSTRET)**PNEXPDH
ZA2C=0.25_JPRB*PSTRETE**PNEXPDH
ZA2U=-0.25_JPRB*(_ONE_/PSTRET)**PNEXPDH

PT1=0._JPRB
PT2=0._JPRB
DO JGL=1,KDGL
  ZMU=PMU(JGL)
  ZGMR   =(ZA+ZB*ZMU)**PNEXPDH
  ZGMRAP =(ZA2C*ZMU*ZMU+ZA1C*ZMU+ZA0C)+(ZA2U*ZMU*ZMU+ZA1U*ZMU+ZA0U)
  PT1=PT1+(_ONE_-ZMU*ZMU)*(ZGMRAP-ZGMR)*PW(JGL)
  PT2=PT2+(_ONE_-ZMU*ZMU)*(_ONE_-ZMU*ZMU)*PW(JGL)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUGMRC



