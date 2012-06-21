SUBROUTINE SIMFIL(KSTEP,LDWIND,PHW)

#ifdef DOC

!**** *SIMFIL* -  Computing simple non-recursive DFI weights

!     Purpose :  Computes filtering weights used during
!     -------    digital filter initialization : ideal low-pass filters


!** Interface :
!   ----------
!              *CALL* *SIMFIL(KSTEP,LDWIND,PHW)*

!              Explicit arguments : KSTEP: number of time-steps in one directono
!              -------------------  LDWIND: using Lanczos window
!                                   PHW: weights

!              Implicit arguments :  None
!              -------------------

!     Method : the cut-off period is equal to the length of integration
!     ------      ( 2*KSTEP*time-step)

!     Externals : None.
!     ---------

!     Reference :     Documentation of ARPEGE/ALADIN
!     ---------

!     Author :        D. Giard    *CNRM/GMAP*
!     ------

!     Modifications :
!     -------------
!        Original : 93-08-26 , from SUEFW
!----------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSTEP

!     DUMMY LOGICAL SCALARS
LOGICAL LDWIND


REAL_B :: PHW(181)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, J

!     LOCAL REAL SCALARS
REAL_B :: ZH, ZH0, ZH1, ZH2, ZHSUM, ZKSTEP, ZPI, ZSTEP, ZTETAC, ZWI

! Everything reset.
DO J=1,181
  PHW(J)= _ZERO_
ENDDO
ZPI=_TWO_*ASIN(_ONE_)
ZHSUM = _ZERO_
I=0
ZKSTEP= REAL(KSTEP,JPRB)
ZTETAC= ZPI/ZKSTEP
! Main loop : J=time-step, I=index in PHW, I=KSTEP+1+J
DO J=-KSTEP,KSTEP
  I= I+1
  ZSTEP= REAL(J,JPRB)
  IF (J == 0) THEN
    ZH= ZTETAC/ZPI
  ELSE
! Lanczos window
    IF (LDWIND) THEN
      ZH1= ZSTEP*ZPI/(ZKSTEP+_ONE_)
      ZWI= SIN(ZH1)/ZH1
    ELSE
      ZWI= _ONE_
    ENDIF
! Weight
    ZH1= ZSTEP*ZPI
    ZH2= SIN(ZSTEP*ZTETAC)
    ZH0= ZH2/ZH1
    ZH= ZWI*ZH0
  ENDIF
  ZHSUM= ZHSUM+ZH
  PHW(I)= ZH
ENDDO
! Normalization : sum of weights= 1
DO J=1,2*KSTEP+1
  PHW(J)= PHW(J)/ZHSUM
ENDDO

RETURN
END SUBROUTINE SIMFIL



