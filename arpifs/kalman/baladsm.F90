SUBROUTINE BALADSM(PNOR,KM,KSMAX,PVOR,PZ)

!**** *BALADSM*  - Selfadjoint linear balance equation

!     Purpose.
!     --------
!           vorticity to equivalent perturbation height conversion

!**   Interface.
!        *CALL* *BALADSM(PNOR,KM,KSMAX,PVOR,PZ)

!     Explicit arguments :
!     --------------------
!      Input:
!        PNOR normalization factor of PZ (1 for Phi, 1/RG for height)
!        KM zonal wave number
!        KSMAX truncation n of spectral arrays
!        PVOR(2,KM:KSMAX) input vorticity fields
!        PZ(2,KM:KSMAX)  output geopotential


!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!       Solve linear balance equation in spectral space
!       to convert vorticity into geopotential.
!       WARNING: the mean height is set to zero 
!          One should set it e.g. to 5560m for z500 field.
!          (In the adjoint, the mean vorticity gradient is always zero.)
!       Method. See Rochas,la Meteorologie, V-17-1971,p.32
!       solve lapin.div(f.grad.lapin.dzeta)=phi
!       using normalized spectral functions, expressions for
!       lapin,muYmn,dYmn/dmu,f in spectral coordinates,
!       spheric div-> 2romega.mu.dzeta+2romega(1-mu2)dpsi/dmu=lapphi
!       Nota Bene : the discretisation is such that the operator is
!        self adjoint and invertible (though it is ill-conditioned)

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        Rochas,la Meteorologie, V-17-1971,p.32 (in French).
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Philippe Courtier *ECMWF* Adaptation from F.Bouttier BALAD
!           in order to allow call from SPC2 and distributed memory

!     Modifications.
!     --------------
!        Original : 96-03-07 Philippe Courtier
!        Modified : 96-04-04 L. Isaksen  Initialise PZ to zero
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : ROMEGA   ,RA


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KM
INTEGER_M :: KSMAX


REAL_B :: PNOR
REAL_B :: PVOR(2,KM:KSMAX),PZ(2,KM:KSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, IN1, IN2, JN

!     LOCAL REAL SCALARS
REAL_B :: ZA, ZB, ZCC


!     special case of km=ksmax: do nothing

PZ(:,:)=_ZERO_
IF(KM == KSMAX) RETURN

IN1=MAX(1,ABS(KM))
ZCC=-_TWO_*ROMEGA*RA**2*PNOR

!     special case of m=0, imaginary part and mean set to 0         

IF(KM == 0)THEN
  DO JN=0,KSMAX
    PZ(2,JN)=_ZERO_
  ENDDO
  PZ(1,0)=_ZERO_
ENDIF

!        Last coefficient is not always computed (to ensure bijectivity)

IF(MOD(KSMAX-IN1+1,2) == 1)THEN
  IN2=KSMAX-1
  PZ(1,KSMAX)=_ZERO_
  PZ(1,KSMAX)=_ZERO_
ELSE
  IN2=KSMAX
ENDIF

!         first line of matrix

IN=IN1
ZB=SQRT(REAL((IN+1+KM)*(IN+1-KM),JPRB)/REAL((2*IN+3)*(2*IN+1),JPRB))*&
   &(_ONE_-_ONE_/REAL(IN+1,JPRB))
PZ(1,IN)=ZCC/REAL(IN*(IN+1),JPRB)*ZB*PVOR(1,IN+1)
IF(KM /= 0)THEN
  PZ(2,IN)=ZCC/REAL(IN*(IN+1),JPRB)*ZB*PVOR(2,IN+1)
ENDIF

!         central lines of tridiagonal matrix

DO JN=IN1+1,IN2-1
  IN=JN
  ZA=SQRT(REAL((IN+KM)*(IN-KM),JPRB)/REAL((2*IN+1)*(2*IN-1),JPRB))*&
   &(_ONE_+_ONE_/REAL(IN,JPRB))
  ZB=SQRT(REAL((IN+1+KM)*(IN+1-KM),JPRB)&
   &/REAL((2*IN+3)*(2*IN+1),JPRB))*(_ONE_-_ONE_/REAL(IN+1,JPRB))
  PZ(1,IN)=ZCC/(IN*(IN+1))*(ZA*PVOR(1,IN-1)+ZB*PVOR(1,IN+1))
  IF(KM /= 0)THEN
    PZ(2,IN)=ZCC/(IN*(IN+1))*(ZA*PVOR(2,IN-1)+ZB*PVOR(2,IN+1))
  ENDIF
ENDDO

!         last line of matrix (drop high order term)

IN=IN2
ZA=SQRT(REAL((IN+KM)*(IN-KM),JPRB)/REAL((2*IN+1)*(2*IN-1),JPRB))*&
   &(_ONE_+_ONE_/REAL(IN,JPRB))
PZ(1,IN)=ZCC/(IN*(IN+1))*ZA*PVOR(1,IN-1)
IF(KM == 0)THEN
  PZ(2,IN)=ZCC/(IN*(IN+1))*ZA*PVOR(2,IN-1)
ENDIF
RETURN
END SUBROUTINE BALADSM
