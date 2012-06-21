SUBROUTINE SUGMRE(KULOUT,KNSMAX,PGMRA0,PGMRA1,PGMRA2,KSE0,PD,PE,PF)

#ifdef DOC

!**** *SUGMRE*   - Unified horizontal diffusion scheme and
!                  semi-implicit scheme.
!                  Approximation of (map factor)**r by a second order
!                  polynomial.
!                  Initialisation of coefficients allowing spectral
!                  multiplication by this polynom.

!     Purpose.    Initialisation of coefficients PD,PE,PF allowing spectral
!     --------    multiplication by a second order polynomial "pgmr" which is
!                 an approximation to (map factor)**r .
!                 Subroutine used for unified horizontal diffusion scheme
!                 if variable NOPGMR of namelist NAMCT0 is 2, and also
!                 for semi-implicit scheme if LSIDG=.T. .

!    ((pgmr )*SPX)(m,n)= PF(m,n-2)*SPX(m,n-2)
!                       +PE(m,n-1)*SPX(m,n-1)
!                       +PD(m,n  )*SPX(m,n  )
!                       +PE(m,n  )*SPX(m,n+1)
!                       +PF(m,n  )*SPX(m,n+2)
!    where:
!         pgmr = a2 mu**2 + a1 mu + a0
!         (mu = sinus of latitude)

!**   Interface.
!     ----------
!        *CALL* *SUGMRE( ... )

!        Explicit arguments :
!        --------------------
!        INPUT:
!         KULOUT:    - Output logical unit.
!         KNSMAX:    - Troncature.
!         PGMRA0:    - Coefficient a0 of second order polynomial.
!         PGMRA1:    - Coefficient a1 of second order polynomial.
!         PGMRA2:    - Coefficient a2 of second order polynomial.
!         KSE0:      - Index array (see NSE0 in YOMLAP, SULAP) for
!                      storing output coefficients.

!        OUTPUT:
!         PD,PE,PF:  - Coefficients to be computed (see above).

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation about horizontal diffusion.

!     Externals.
!     ----------
!        None.
!        Called by SUDYN and SUSMAP.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD: APRIL 1994.

!     Modifications.
!     --------------
!        K. YESSAD (MARCH 1995):
!              - Use array KSE0.
!              - Set to 0 useless coefficients.
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNSMAX
INTEGER_M :: KULOUT

!     DUMMY REAL SCALARS
REAL_B :: PGMRA0
REAL_B :: PGMRA1
REAL_B :: PGMRA2



!     INPUT:
INTEGER_M :: KSE0(0:KNSMAX)
!     OUTPUT:
REAL_B :: PD((KNSMAX+1)*(KNSMAX+2)/2)
REAL_B :: PE((KNSMAX+1)*(KNSMAX+2)/2)
REAL_B :: PF((KNSMAX+1)*(KNSMAX+2)/2)
!     LOCAL:
REAL_B :: ZEE(0:KNSMAX+2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISE, ISE0, JM, JN

!     LOCAL REAL SCALARS
REAL_B :: ZM2, ZN2

!      ----------------------------------------------------------------

!*       1.    COMPUTATION OF PD,PE,PF.
!              ------------------------


WRITE (KULOUT,*)
WRITE (KULOUT,'(A)') ' ROUTINE SUGMRE:'

DO JM=0,KNSMAX
  ZM2=REAL(JM*JM,JPRB)
  DO JN=JM,KNSMAX+2
    ZN2=REAL(JN*JN,JPRB)
    ZEE(JN)=SQRT(MAX(_ZERO_,(ZN2-ZM2)/(4._JPRB*ZN2-_ONE_)))
  ENDDO
  ISE0=KSE0(JM)
  DO JN=JM,KNSMAX
    ISE=ISE0+JN+1-JM
    PD(ISE)=PGMRA0+PGMRA2*(ZEE(JN)**2+ZEE(JN+1)**2)
  ENDDO
  DO JN=JM,KNSMAX-1
    ISE=ISE0+JN+1-JM
    PE(ISE)=PGMRA1*ZEE(JN+1)
  ENDDO
  ISE=ISE0+KNSMAX+1-JM
  PE(ISE)=_ZERO_
  DO JN=JM,KNSMAX-2
    ISE=ISE0+JN+1-JM
    PF(ISE)=PGMRA2*ZEE(JN+1)*ZEE(JN+2)
  ENDDO
  DO JN=KNSMAX-1,KNSMAX
    ISE=ISE0+JN+1-JM
    PF(ISE)=_ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUGMRE



