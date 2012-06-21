SUBROUTINE DOLFIL(PTAU,PDT,KSTEP,LDWIND,PHW)

#ifdef DOC

!**** *OPTFIL* -  Computing DFI weights for Dolph-Chebyshev filter

!     Purpose :  Computes filtering weights used during
!     -------    digital filter initialization : Dolph-Chebyshev filter


!** Interface :
!   ----------
!              *CALL* *DOLFIL(..)*

!              Explicit arguments :
!              -------------------
!  Input :
! PTAU    :  Period (seconds) of 
!   stop-band edge of the filter itself or
!   cut-off period of the main filter for a use as a window
! PDT     :  Time-step (seconds)
! KSTEP   :  Half-length of the filter
! LDWIND  :  Use of the filter as a window
!  Output :
! PHW :  Impulse Response / Weights : PHW(i)= weight of x(i-1) i=1,2*KSTEP+1

!              Implicit arguments :  None
!              -------------------

!     Method : see reference
!     ------

!     Externals : FCHEBY
!     ---------

!     Reference :     Documentation of ARPEGE/ALADIN
!     ---------       Peter Lynch (1996)

!     Author :        D. Giard  *CNRM/GMAP/MOD*
!     ------

!     Modifications :
!     -------------
!        Original : 96-01-18
!        P. Gauthier : 99-10-07 Option LDWIND
!        D. Giard    : 99-10-22 LDPRINT removed, corrections
!----------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSTEP

!     DUMMY LOGICAL SCALARS
LOGICAL LDWIND

!     DUMMY REAL SCALARS
REAL_B :: PDT
REAL_B :: PTAU


REAL_B, EXTERNAL :: FCHEBY
REAL_B :: ZX(0:90),ZP(0:90)
REAL_B :: PHW(181)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J, JN

!     LOCAL REAL SCALARS
REAL_B :: ZD, ZH, ZL, ZN, ZPI, ZR, ZS, ZTETAS, ZTETAC

! Everything reset to 0.
DO J=1,181
  PHW(J)= _ZERO_
ENDDO
DO J=0,90
  ZX(J)= _ZERO_
  ZP(J)= _ZERO_
ENDDO
! Constants
ZPI= _TWO_*ASIN(_ONE_)
ZL= REAL(2*KSTEP+1,JPRB)
! Stop-band edge (half span if window, taus else)
IF (LDWIND) THEN
  ZTETAS= ZPI/REAL(KSTEP,JPRB)
ELSE
  ZTETAS= ZPI*PDT/PTAU
ENDIF
! Discretization of [0,pi/2]; computation of Chebyshev polynomials
ZD= ZPI/ZL
ZS= _ONE_/COS(ZTETAS)
DO J=0,KSTEP
  ZX(J)= REAL(J,JPRB)*ZD
  ZP(J)= FCHEBY(ZS*COS(ZX(J)),2*KSTEP)
ENDDO
ZR= _TWO_/ZP(0)
! Computing weights : forward then backward time-steps
DO JN=0,KSTEP
  ZH= _ONE_
  DO J=1,KSTEP
    ZH= ZH + ZR*ZP(J)*COS(REAL(2*J,JPRB)*ZX(JN))
  ENDDO
  PHW(KSTEP+1+JN)= ZH/ZL
ENDDO
DO JN=1,KSTEP
  PHW(KSTEP+1-JN)= PHW(KSTEP+1+JN)
ENDDO
! Combining with simple filter
IF (LDWIND) THEN
  ZTETAC = _TWO_*ZPI*PDT/PTAU
  ZS =_ZERO_
  DO JN=-KSTEP,KSTEP
    ZN = REAL(JN,JPRB)
    IF (JN == 0) THEN
      ZH = ZTETAC/ZPI
    ELSE
      ZH = SIN(ZN*ZTETAC)/(ZN*ZPI)
    ENDIF
    PHW(KSTEP+1-JN)= PHW(KSTEP+1-JN)*ZH
    ZS= ZS + PHW(KSTEP+1-JN)
  ENDDO
  DO JN=-KSTEP,KSTEP
    PHW(KSTEP+1-JN)= PHW(KSTEP+1-JN)/ZS
  ENDDO
ENDIF

RETURN
END SUBROUTINE DOLFIL



