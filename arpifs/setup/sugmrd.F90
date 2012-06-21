SUBROUTINE SUGMRD(LDNEWHDU,PSTRET,PSTRETE,PDGMRPC,PNEXPDH,KDGL,PMU &
                 &,KULOUT,PGMRA0,PGMRA1,PGMRA2)

#ifdef DOC

!**** *SUGMRD*   - Unified horizontal diffusion scheme.
!                  Approximation of (map factor)**r by a second order
!                  polynomial.

!     Purpose.    Approximation of (map factor)**r by a second order
!     --------    polynomial.
!                 Computes coefficients a0, a1 and a2 of this polynomial.
!                 Prints these coefficients.
!                 Prints values of this polynomial and of the (map factor)**r.
!                 Prints values of this polynomial**(1/r) and of the map factor.
!                 Subroutine used for unified horizontal diffusion scheme
!                 if variable NOPGMR of namelist NAMCT0 is 2.

!                 c is the stretching coefficient.

!                 a0, a1, a2 satisfy to:
!                 a2 + a1 + a0 = ce**r
!                 a2 - a1 + a0 = (1/c)**r
!                 -2*a2 + a1   = d
!                 "ce" and "d" are previously computed in subroutine SUGMRA.

!**   Interface.
!     ----------
!        *CALL* *SUGMRD(LDNEWHDU,PSTRET,PSTRETE,PDGMRPC,PNEXPDH,KDGL,PMU
!                      ,KULOUT,PGMRA0,PGMRA1,PGMRA2)

!        Explicit arguments :
!        --------------------
!         LDNEWHDU     - ideal (T) / approx (F) stretched diffusion (input)
!         PSTRET:      - stretching coefficient c.                  (input)
!         PSTRETE:     - value of polynomial**(1/r) at stretching   (input)
!                        pole.
!         PDGMRPC      - derivative of polynomial at contraction    (input)
!                        pole.
!         PNEXPDH:     - exponent r (> or equal 2 and not           (input)
!                        necessary integer).
!         KDGL:        - number of latitudes.                       (input)
!         PMU:         - array containing sinus of gaussian         (input)
!                        latitudes.
!         KULOUT:      - Output logical unit.                       (input)

!         PGMRA0:      - researched coefficient a0                  (output)
!         PGMRA1:      - researched coefficient a1                  (output)
!         PGMRA2:      - researched coefficient a2                  (output)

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


!     DUMMY LOGICAL SCALARS
LOGICAL :: LDNEWHDU

!     DUMMY INTEGER SCALARS
INTEGER_M :: KDGL
INTEGER_M :: KULOUT

!     DUMMY REAL SCALARS
REAL_B :: PDGMRPC
REAL_B :: PGMRA0
REAL_B :: PGMRA1
REAL_B :: PGMRA2
REAL_B :: PNEXPDH
REAL_B :: PSTRET
REAL_B :: PSTRETE



!     INPUT:
REAL_B :: PMU(KDGL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JGL

!     LOCAL REAL SCALARS
REAL_B :: ZA, ZA0C, ZA0D, ZA0U, ZA1C, ZA1U, ZA2C, ZA2D,&
          &ZA2U, ZB, ZGM, ZGMAP, ZGMR, ZGMRAP, ZMU


!      ----------------------------------------------------------------

!*       1.    COMPUTATION OF VALUES OF PGMRA0, PGMRA1, PGMRA2.
!              ------------------------------------------------


ZA0C=0.25_JPRB*PSTRETE**PNEXPDH
ZA0U=0.75_JPRB*(_ONE_/PSTRET)**PNEXPDH
ZA0D=_HALF_*PDGMRPC
ZA1C=_HALF_*PSTRETE**PNEXPDH
ZA1U=-_HALF_*(_ONE_/PSTRET)**PNEXPDH
ZA2C=0.25_JPRB*PSTRETE**PNEXPDH
ZA2U=-0.25_JPRB*(_ONE_/PSTRET)**PNEXPDH
ZA2D=-_HALF_*PDGMRPC

IF(LDNEWHDU) THEN
  PGMRA0=_HALF_*(PSTRET + _ONE_/PSTRET)
  PGMRA1=_HALF_*(PSTRET - _ONE_/PSTRET)
  PGMRA2=_ZERO_
ELSE
  PGMRA0=ZA0C+ZA0U+ZA0D
  PGMRA1=ZA1C+ZA1U
  PGMRA2=ZA2C+ZA2U+ZA2D
ENDIF

WRITE (KULOUT,*)
WRITE (KULOUT,'(A)') ' SUBROUTINE SUGMRD:'
WRITE (KULOUT,'(A,E20.14)') '  GMRA0=',PGMRA0
WRITE (KULOUT,'(A,E20.14)') '  GMRA1=',PGMRA1
WRITE (KULOUT,'(A,E20.14)') '  GMRA2=',PGMRA2

!      ----------------------------------------------------------------

!*       2.    COMPUTATION OF VALUES OF POLYNOMIAL FOR EACH LATITUDE.
!              COMPARISON WITH (map factor)**r
!              ------------------------------------------------------


IF (.NOT.LDNEWHDU) THEN
 WRITE (KULOUT,*)
 ZA=_HALF_*(PSTRET+_ONE_/PSTRET)
 ZB=_HALF_*(PSTRET-_ONE_/PSTRET)
 DO JGL=1,KDGL
  ZMU=PMU(JGL)
  ZGM    =ZA+ZB*ZMU
  ZGMR   =ZGM**PNEXPDH
  ZGMRAP =(ZA2C*ZMU*ZMU+ZA1C*ZMU+ZA0C)&
   &+(ZA2U*ZMU*ZMU+ZA1U*ZMU+ZA0U)&
   &+(ZA2D*ZMU*ZMU         +ZA0D)
  ZGMAP  =ZGMRAP**(_ONE_/PNEXPDH)
  WRITE (KULOUT,'(A,I3,A,F8.5,A,F5.2,A,F8.4,A,F8.4,A,F5.2,A,&
   &F12.6)')&
   &'  JGL=',JGL,'; mu=',ZMU,&
   &'; (a2 mu**2 + a1 mu + a0)**(1/',PNEXPDH,')=',ZGMAP,&
   &'; GM=',ZGM,&
   &'; RATIO**',PNEXPDH,' =',ZGMRAP/ZGMR
 ENDDO
 WRITE (KULOUT,*)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUGMRD



